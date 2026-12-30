"""MAKE CATALOGUE.

This module contains a class to create a shear catalogue.

:Authors: Axel Guinot, Martin Kilbinger

"""

import json
import os
import sqlite3
from collections import Counter
from concurrent.futures import ThreadPoolExecutor

import h5py
import numpy as np
from astropy.io import fits
from sqlitedict import decode as _sqlite_decode

from shapepipe.modules.ngmix_package.batches import HSC_BANDS
from shapepipe.modules.ngmix_package.exposures import doubles
from shapepipe.modules.ngmix_package.ngmix import (
    PER_IMAGE_COLUMNS,
    get_mcal_flags,
    hsc_columns,
    get_mcal_types_fail,
    get_type_flags,
)
from shapepipe.pipeline import file_io
from shapepipe.utilities import cfis, mask_query, threads


def get_output_name(output_dir, file_number_string):
    """Get Output Name.

    Return output file name.

    Parameters
    ----------
    output_dir : str
        directory name
    file_number_string : str
        ShapePipe pipeline number string

    Returns
    -------
    str
        output path name

    """
    return f"{output_dir}/final_cat{file_number_string}.hdf5"


def code_provenance(snapshot_path=None):
    """Code provenance attributes from ``snapshot.json`` (``SP_SNAPSHOT_JSON``)."""
    path = snapshot_path or os.environ.get("SP_SNAPSHOT_JSON")
    if not path or not os.path.isfile(path):
        return {}
    with open(path) as f:
        code = json.load(f)
    attrs = {
        attr: "unknown" if code.get(key) is None else code[key]
        for key, attr in (
            ("head", "code_head"),
            ("branch", "code_branch"),
            ("dirty", "code_dirty"),
            ("taken_at", "code_snapshot_at"),
        )
    }
    if code.get("dirty"):
        attrs["code_dirty_files"] = "\n".join(code.get("dirty_files") or ())
    return attrs


def write_final_cat(output_path, columns, attrs=None):
    """Write Final Catalogue.

    Write the assembled catalogue to HDF5 in one pass: one dataset per
    column, in ``columns`` order, each lzf-compressed. A vector column is a
    2-D dataset with one row per object.

    Parameters
    ----------
    output_path : str
        Output file path; an existing file is replaced
    columns : dict
        Column name to array, every array with one entry per object
    attrs : dict, optional
        The catalogue's metadata, written as the file's attributes

    """
    with h5py.File(output_path, "w", track_order=True) as cat:
        cat.attrs.update({**code_provenance(), **(attrs or {})})
        for name, values in columns.items():
            values = np.asarray(values)
            cat.create_dataset(
                name,
                data=values.astype(values.dtype.newbyteorder("=")),
                compression="lzf",
            )


def read_sextractor_data(sexcat_path, remove_vignet=True):
    """Read SExtractor Data.

    Read the SExtractor catalogue as the final catalogue's first columns,
    adding the tile as ``TILE_ID`` (float ``RRR.DDD``) and the survey-wide
    object ID ``TILE_UNIQUE_ID``
    (:func:`shapepipe.utilities.cfis.get_tile_unique_id` of the tile and
    ``NUMBER``). The tile is read from the catalogue's file name, e.g.
    ``sexcat-301-279.fits``.

    The SExtractor catalogue's ``N_EPOCH`` counts the exposure CCDs whose
    footprint holds the object, before any PSF model exists; it is used
    internally for slot sizing and overwritten before output. The final catalogue's ``N_EPOCH`` counts only the
    epochs with a validated PSF and is written by
    :meth:`SaveCatalogue.process` in ``psf`` mode.

    Parameters
    ----------
    sexcat_path : str
        Path to SExtractor catalogue
    remove_vignet : bool
        If ``True``, omit ``VIGNET``, ``SEG_VIGNET`` and the registration
        bookkeeping field ``SEG_LABEL``.

    Returns
    -------
    dict
        Column name to array, in the SExtractor catalogue's column order

    @sc [decision:catalogue_assembly.tile_overlap_handling]
    """
    sexcat_file = file_io.FITSCatalogue(sexcat_path, SEx_catalogue=True)
    sexcat_file.open()
    raw = sexcat_file.get_data()
    skip = ("VIGNET", "SEG_VIGNET", "SEG_LABEL") if remove_vignet else ()
    columns = {
        name: raw[name].astype(raw[name].dtype.newbyteorder("="))
        for name in raw.dtype.names
        if name not in skip
    }
    n_rows = len(raw)
    sexcat_file.close()

    tile_name = os.path.basename(sexcat_path)
    nix, niy = cfis.get_tile_number(tile_name)
    columns["TILE_ID"] = np.full(n_rows, float(f"{nix}.{niy}"))
    columns["TILE_UNIQUE_ID"] = cfis.get_tile_unique_id(
        cfis.get_tile_id(tile_name), columns["NUMBER"]
    )

    return columns


def slots(numbers):
    """How many earlier entries of ``numbers`` equal each one: the slot of
    every ngmix row among those of its tile object."""
    seen = Counter()
    out = np.empty(len(numbers), dtype=np.int16)
    for i, number in enumerate(numbers):
        out[i] = seen[number]
        seen[number] += 1
    return out


def chunk_path(first, n):
    """Path of chunk ``n``'s catalogue, from that of chunk 1.

    The number changes in the run directory's name alone
    (``run_sp_tile_ngmix_Ng1u``), as the directories above hold digits too.
    """
    parts = str(first).split(os.sep)
    for idx in reversed(range(len(parts))):
        if parts[idx].startswith("run_") and "1" in parts[idx]:
            parts[idx] = parts[idx].replace("1", str(n), 1)
            return os.sep.join(parts)
    raise ValueError(f"no run directory in {first} has the number of chunk 1")


def read_chunks(first, n_chunks=1):
    """The shape catalogue that ``n_chunks`` files hold in parts.

    Parameters
    ----------
    first : str
        Chunk 1's catalogue; :func:`chunk_path` finds the others
    n_chunks : int
        Number of chunks

    Returns
    -------
    dict
        For each table of the files (ngmix: ``1M``, ``1P``, ``2M``, ``2P``
        and ``NOSHEAR``), column name to array
    """
    chunks = []
    for path in [first] + [chunk_path(first, n) for n in range(2, n_chunks + 1)]:
        with fits.open(path, memmap=False) as hdus:
            chunks.append({hdu.name: hdu.data for hdu in hdus[1:]})

    def column(table, name):
        parts = [np.asarray(chunk[table][name]) for chunk in chunks]
        # A chunk without galaxies has float columns, whatever the others' type.
        parts = [part for part in parts if len(part)] or parts[:1]
        return np.concatenate(parts, dtype=parts[0].dtype.newbyteorder("="))

    return {
        table: {name: column(table, name) for name in data.dtype.names}
        for table, data in chunks[0].items()
    }


def expand_slots(final_cat, tables):
    """Give every row of per-image detection its row of the final catalogue.

    With ``PER_IMAGE_DETECTION`` an ngmix row names the tile object nearest
    to it, which can have none, one or several. Each tile row is repeated once
    per ngmix row, so its photometry stands beside every shape measured
    nearest to it; a tile row without any keeps one row, which no image
    detected. The photometry is the galaxy's own only where ``RA``, ``DEC``
    fall on the tile object. Adds

    - ``NGMIX_SLOT`` (:func:`slots`); the rows with slot 0 are the tile
      catalogue in its own order;
    - ``RA``, ``DEC`` [deg]: the centre of the stamp the row's five images are
      fitted on, within 0.4 arcsec of each image's own ``NGMIX_RA_<TYPE>``,
      ``NGMIX_DEC_<TYPE>``; the tile object's where nothing was fitted. Sky
      masks and tile overlaps are decided there;
    - ``TILE_OBJECT_DIST`` [arcsec]: distance from ``(RA, DEC)`` to the tile
      object whose ``NUMBER`` the row carries. Beyond 1 arcsec the repeated
      tile-object columns (``Z_PHOT``, ``FLUX_*``, ``MAG_AUTO``, ``B_LN``,
      ``V_DCR``) belong to another galaxy, ``PSF_COLOUR_OWN`` is 0, and the
      PSF uses the sample mean colour. A diagnostic, not a cut: the rows far
      from a tile object are the galaxies the tile's one detection missed, and
      dropping them selects on that detection, which does not respond to shear.
      They keep the photo-z they have, and the n(z) describes them with it.

    A catalogue made from the tile's own detections has no ``detected``
    column, and ``final_cat`` is left as it is.

    Parameters
    ----------
    final_cat : dict
        Final catalogue columns, updated in place; must hold ``NUMBER``
    tables : dict
        The ngmix catalogue, from :func:`read_chunks`

    @sc [decision:detection.per_image_detection]
    """
    data = tables["NOSHEAR"]
    if "detected" not in data:
        return
    numbers = data["id"].tolist()
    counts = Counter(numbers)
    stamps = dict(zip(
        zip(numbers, slots(numbers).tolist()),
        zip(data["ra_stamp"].tolist(), data["dec_stamp"].tolist()),
    ))

    repeats = [max(counts[number], 1) for number in final_cat["NUMBER"].tolist()]
    for name, values in final_cat.items():
        final_cat[name] = np.repeat(values, repeats, axis=0)
    final_cat["NGMIX_SLOT"] = slots(final_cat["NUMBER"].tolist())
    rows = zip(final_cat["NUMBER"].tolist(), final_cat["NGMIX_SLOT"].tolist())
    tile = zip(final_cat["XWIN_WORLD"].tolist(), final_cat["YWIN_WORLD"].tolist())
    final_cat["RA"], final_cat["DEC"] = np.array(
        [stamps.get(row, sky) for row, sky in zip(rows, tile)], dtype=float
    ).reshape(-1, 2).T
    ddec = final_cat["DEC"] - final_cat["YWIN_WORLD"]
    dra = (final_cat["RA"] - final_cat["XWIN_WORLD"] + 180) % 360 - 180
    final_cat["TILE_OBJECT_DIST"] = 3600 * np.hypot(
        dra * np.cos(np.radians(final_cat["DEC"])), ddec
    )


def drop_doubles(final_cat):
    """Keep one of the rows that two patches of per-image detection give one galaxy.

    On each metacalibrated image on its own, a detection that repeats an
    earlier row's (:func:`.exposures.doubles`) becomes one the image does not
    hold: ``NGMIX_DETECTED_<TYPE>`` 0, and ``NGMIX_FLAGS_<TYPE>`` as for a
    row never fitted. ``NGMIX_MCAL_FLAGS`` and ``NGMIX_MCAL_TYPES_FAIL`` are
    recomputed from the updated per-image flags so they stay consistent.

    @sc [decision:detection.per_image_detection]
    """
    shears = ("1M", "1P", "2M", "2P", "NOSHEAR")
    for shear in shears:
        detected = final_cat[f"NGMIX_DETECTED_{shear}"]
        rows = np.flatnonzero(detected == 1)
        repeated = rows[doubles(
            final_cat[f"NGMIX_RA_{shear}"][rows],
            final_cat[f"NGMIX_DEC_{shear}"][rows],
        )]
        detected[repeated] = 0
        final_cat[f"NGMIX_FLAGS_{shear}"][repeated] = get_type_flags({})
    flags = [final_cat[f"NGMIX_FLAGS_{s}"].astype(np.int64) for s in shears]
    if "NGMIX_MCAL_FLAGS" in final_cat:
        final_cat["NGMIX_MCAL_FLAGS"] = np.bitwise_or.reduce(flags).astype(
            final_cat["NGMIX_MCAL_FLAGS"].dtype
        )
    if "NGMIX_MCAL_TYPES_FAIL" in final_cat:
        final_cat["NGMIX_MCAL_TYPES_FAIL"] = sum(
            (f != 0).astype(np.int64) for f in flags
        ).astype(final_cat["NGMIX_MCAL_TYPES_FAIL"].dtype)


def save_tile_table(final_cat, path, tile_token, w_log):
    """Carry a per-tile Parquet table into the final catalogue.

    Tractor's photometry (``tractor_phot``) and frostz's photo-z
    (``frostz_sed``) hold one row per tile detection, in the tile catalogue's
    order, keyed by ``OBJECT_ID``. Every other column is added under its own
    name; with per-image detection each row is repeated for the tile row's
    slots (:func:`expand_slots`), like the other tile-level columns.

    Parameters
    ----------
    final_cat : dict
        Final catalogue columns, updated in place; must hold ``NUMBER``
    path : str
        Path to the Parquet table
    tile_token : str
        ShapePipe number string of the tile, e.g. ``-301-279``
    w_log : logging.Logger
        Logging instance

    Returns
    -------
    dict
        The catalogue's metadata from Tractor's table: ``PHOTOMETRY_BANDS``,
        the comma-separated bands it measured, and ``PHOTOMETRY_PSF_STARS``,
        the stars its PSFs were made from; 0 leaves the tile unmeasured

    Raises
    ------
    ValueError
        If the table does not hold the tile catalogue's objects in order
    """
    import pyarrow.parquet as pq

    from shapepipe.modules.frostz_package import object_ids

    slot = final_cat.get("NGMIX_SLOT", np.zeros(len(final_cat["NUMBER"])))
    first = slot == 0
    tile_row = np.cumsum(first) - 1
    tile_rows = {
        name: final_cat[name][first]
        for name in ("OBJECT_ID", "NUMBER") if name in final_cat
    }
    table = pq.read_table(path)
    if not np.array_equal(
        table["OBJECT_ID"].to_numpy(), object_ids(tile_rows, tile_token)
    ):
        raise ValueError(f"{path} does not hold the objects of {tile_token}")
    names = [name for name in table.column_names if name != "OBJECT_ID"]
    for name in names:
        final_cat[name] = table[name].to_numpy()[tile_row]
    w_log.info(f"{len(names)} columns from {path}")
    meta = json.loads((table.schema.metadata or {}).get(b"shapepipe_tractor", "{}"))
    return {
        "PHOTOMETRY_BANDS": ",".join(meta["bands_present"]),
        "PHOTOMETRY_PSF_STARS": meta["n_psf_stars_sel"],
    } if meta else {}


def parse_mask_ext_paths(paths_str):
    """Parse Mask Ext Paths.

    Parse the ``MASK_EXT_PATHS`` config value into a ``band -> path`` mapping.

    Parameters
    ----------
    paths_str : str
        Comma-separated ``band:path`` pairs, e.g.
        ``u:/path/mask_u.hsp, g:/path/mask_g.hsp``

    Returns
    -------
    dict
        Mapping from band name to healsparse map path

    """
    band_paths = {}
    for pair in paths_str.split(","):
        band, path = pair.split(":", 1)
        band_paths[band.strip()] = path.strip()

    return band_paths


def _object_positions(final_cat):
    """Return each row's ``(ra, dec)`` [deg]: per-image RA/DEC if present,
    else SExtractor windowed coordinates."""
    return (
        (final_cat["RA"], final_cat["DEC"]) if "RA" in final_cat
        else (final_cat["XWIN_WORLD"], final_cat["YWIN_WORLD"])
    )


def save_mask_ext_data(final_cat, band_paths, w_log):
    """Save External Mask Data.

    Query per-band external healsparse masks at each object's world position
    and write one ``MASK_<BAND>`` column per band into the final catalogue.
    Positions are the rows' own ``RA``, ``DEC`` in a catalogue of per-image
    detection (:func:`expand_slots`), else the SExtractor windowed world
    coordinates ``XWIN_WORLD``, ``YWIN_WORLD`` [deg]. Objects
    falling outside a map's coverage receive that map's sentinel value
    (``healsparse.HealSparseMap.get_values_pos`` returns the map's sentinel —
    ``-1`` for integer maps — verbatim), which is the documented off-map
    flag.

    The lookup itself is ``shapepipe.utilities.mask_query.query_map``,
    shared with the ``mask_query`` module: one primitive, two consumers.

    @sc [decision:masking.sky_mask_application,label:scope] mask-columns-verbatim
    Query the positions in catalogue order and pass the ``query_map`` result
    to ``MASK_<BAND>`` unchanged.

    @sc [decision:masking.sky_mask_application,label:convention] mask-ext-ladder-columns
    The labels in ``MASK_EXT_PATHS`` are ``<flag value>_<name>`` for each map
    of the UNIONS mask ladder (``1_Faint_star_halos`` ... ``2048_z2``), and
    this function writes ``MASK_<label>`` verbatim. The eleven ``MASK_*``
    lines in ``workflow/config/cfis/final_cat.param`` must match those labels
    line for line: the post-processing merge fails every tile on a name this
    function did not write. Nothing here cuts on any column.

    Parameters
    ----------
    final_cat : dict
        Final catalogue columns, updated in place
    band_paths : dict
        Mapping from band name to healsparse map path
    w_log : logging.Logger
        Logging instance

    """
    ra, dec = _object_positions(final_cat)
    items = list(band_paths.items())
    for band, path in items:
        w_log.info(f"Query external mask for band {band}: {path}")
    n_workers = min(8, threads.claimed(), len(items))
    if n_workers > 1 and len(items) > 1:
        with ThreadPoolExecutor(max_workers=n_workers) as pool:
            vals = list(pool.map(lambda it: mask_query.query_map(it[1], ra, dec), items))
        for (band, _), arr in zip(items, vals):
            final_cat[f"MASK_{band}"] = arr
    else:
        for band, path in items:
            final_cat[f"MASK_{band}"] = mask_query.query_map(path, ra, dec)


def save_npoint_data(final_cat, exp_map_paths, w_log):
    """Count covering exposure pointings at each object into ``N_POINT``.

    Queries each per-exposure HealSparse fragment written by
    ``workflow/scripts/exp_maps.py`` (uint16 map whose bit 0 marks the
    main-array pointing hull of CCDs 0–35 with gaps filled) at the same
    sky positions as :func:`save_mask_ext_data` and writes the sum as
    ``N_POINT`` (int32).

    @sc [decision:masking.pointing_square]
    """
    ra, dec = _object_positions(final_cat)
    counts = np.zeros(len(ra), dtype=np.int32)
    if len(ra) == 0 or not exp_map_paths:
        final_cat["N_POINT"] = counts
        return
    w_log.info(
        f"Query pointing coverage from {len(exp_map_paths)} exposure map(s)"
    )

    def _covered(path):
        values, in_coverage, sentinel = mask_query._query_map_with_sentinel(
            path, ra, dec
        )
        return (
            in_coverage & (values != sentinel) & ((values & 1) != 0)
        ).astype(np.int32)

    n_workers = min(8, threads.claimed(), len(exp_map_paths))
    if n_workers > 1:
        with ThreadPoolExecutor(max_workers=n_workers) as pool:
            for hit in pool.map(_covered, exp_map_paths):
                counts += hit
    else:
        for path in exp_map_paths:
            counts += _covered(path)
    final_cat["N_POINT"] = counts


class SaveCatalogue:
    """Save Catalogue.

    Add shape-measurement and PSF columns to the final catalogue.

    Parameters
    ----------
    final_cat : dict
        Final catalogue columns, updated in place; must hold ``NUMBER``
    cat_size_target : int
        target catalogue size
    w_log : logging.Logger
        Logging instance

    """

    def __init__(self, final_cat, cat_size_target, w_log):

        self._final_cat = final_cat
        self._cat_size_target = cat_size_target
        self._w_log = w_log

    def process(
        self,
        mode="",
        cat=None,
        moments=False,
        n_epoch_slots=None,
        epoch_slots=True,
    ):
        """Process Catalogue.

        Parameters
        ----------
        mode : str
            Run mode, options are ``ngmix`` or ``psf``
        cat : dict or str
            The shape catalogue (:func:`read_chunks`), or in ``psf`` mode the
            path of the PSF catalogue
        moments : bool
            Option to run ``ngmix`` mode with moments
        n_epoch_slots : int, optional
            Number of per-epoch slots in ``psf`` mode; if ``None``, the
            sexcat's geometric ``max(N_EPOCH) + 1``
        epoch_slots : bool, optional
            In ``psf`` mode, write the per-epoch column families as well as
            ``N_EPOCH``; default ``True``

        Returns
        --------
        str
            error message if failure; `None` if success

        """
        self._output_dict = {}
        self._obj_id = self._final_cat["NUMBER"]

        err_msg = None
        if mode == "ngmix":
            err_msg = self._save_ngmix_data(cat, moments)
        elif mode == "psf":
            self._save_psf_data(cat, n_epoch_slots, epoch_slots)
        else:
            err_msg = (
                f"Invalid process mode ({mode}) for "
                + '``make_cat.Savecatalogue``. Options are "ngmix" or "psf".'
            )

        if err_msg is None:
            self._final_cat.update(self._output_dict)

        return err_msg

    def _update_dict(self, key_string, value):
        """Update Dictionary.

        Update dictionary with value for all keys matching key string.

        Parameters
        ----------
        key_string : str
            Key string
        value : numpy.ndarray
            Value to be assigned to the keys

        """
        self._output_dict = {
            **self._output_dict,
            **{
                f"{key_string}{key_end}": np.copy(value)
                for key_end in self._key_ends
            },
        }

    def _add2dict(self, key, value, index=None):
        """Add to Dictionary.

        Add key, value pair to output dictionary.

        Parameters
        ----------
        key : str
            Dictionary key
        value : any
            Dictionary value
        index : int
            Dictionary element index

        """
        if not isinstance(index, type(None)):
            self._output_dict[key][index] = value
        else:
            self._output_dict[key] = value

    def _save_ngmix_data(self, tables, moments=False):
        """Save NGMIX Data.

        Save the NGMIX catalogue into the final one.

        Column grammar: ``NGMIX[m]_<COMPONENT>[_ERR][_<OBJECT>]_<SHEAR>``,
        plus OBJECT/SHEAR-less per-object metadata columns
        (``NGMIX[m]_MCAL_FLAGS``, ``NGMIX_N_EPOCH``,
        ``NGMIX_N_EPOCH_FAILED`` — epochs dropped because building their
        observation raised, see ``ngmix.do_ngmix_metacal`` —
        ``NGMIX_MCAL_TYPES_FAIL``, and the stamp diagnostics ``NGMIX_N_EPOCH_INTERP``,
        ``NGMIX_MIN_DIST_INTERP``, ``NGMIX_MIN_DIST_NOISEFILL``, described
        by ``Postage_stamp.record_defects``; -1 is their absent distance,
        and a never-fit row carries 0 counts and -1 distances).
        The galaxy is the implicit default object and carries no
        ``OBJECT`` token (``NGMIX_G1_NOSHEAR``). The explicit PSF
        objects are ``PSF_ORIG``
        (the original image PSF, fit by
        :func:`ngmix.average_original_psf`) and ``PSF_RECONV`` (the metacal
        reconvolution kernel, fit by :func:`ngmix.average_multiepoch_psf`);
        see those functions for the definitions of each PSF family. The two
        families contain independent fits of different PSFs.

        Parameters
        ----------
        tables : dict
            The ngmix catalogue, from :func:`read_chunks`
        moments : bool, optional
            If True, write the parallel ``NGMIXm_*`` (moments-branch) columns.

        @sc [decision:catalogue_assembly.failure_sentinels,label:coupling] failure-sentinel-cut-semantics
        An object absent from the ngmix catalogue was never fit (no usable
        epoch, or its fit raised). Its flag columns take what
        :func:`ngmix.get_type_flags` derives for an empty metacal result:
        ``LM_FUNC_NOTFINITE`` in ``FLAGS_<SHEAR>`` and ``MCAL_FLAGS``, and
        ``MCAL_TYPES_FAIL`` 5, never 0, so sp_validation's ``MCAL_FLAGS == 0``
        and ``MCAL_TYPES_FAIL == 0`` cut rejects it. Its ``T``, ``SNR``, flux,
        magnitude and PSF-size values initialize to 0, which is in range and
        cannot identify failure; ``NGMIX_N_EPOCH == 0`` identifies a
        never-fit row, and the -10 ellipticity, -1 flux/magnitude-error and
        1e30 size-error sentinels are out of range.

        @sc [decision:detection.per_image_detection,label:schema] per-image-detection-columns
        A catalogue with ``NGMIX_SLOT`` (:func:`expand_slots`) matches ngmix
        rows on object and slot, and gains ``NGMIX_<COLUMN>_<SHEAR>`` for
        ``PER_IMAGE_COLUMNS``: each metacalibrated image's own detection,
        with ``NGMIX_DETECTED_<SHEAR>`` 0 where that image has no object in
        the slot. The five images of one row need not be the same galaxy.

        """
        self._key_ends = ["1M", "1P", "2M", "2P", "NOSHEAR"]

        first = tables[self._key_ends[0]]

        ngmix_n_epoch = first["n_epoch_model"]
        # A low match fraction can be valid (e.g. missing PSFs). Warn but
        # continue; unmatched detections retain their pre-filled sentinels.
        # Completeness gates reject premature or incomplete merges.
        if self._cat_size_target and len(ngmix_n_epoch) / self._cat_size_target < 0.1:
            warning = (
                "The shape catalogue contains only "
                f"{len(ngmix_n_epoch)} of {self._cat_size_target} target "
                "objects (<10%); continuing with sentinels for unmatched "
                "detections."
            )
            self._w_log.warning(warning)

        ngmix_mcal_types_fail = first["mcal_types_fail"]
        # Failed-epoch count (ngmix.do_ngmix_metacal) and defect diagnostics
        # (ngmix Postage_stamp.record_defects).
        defect_columns = {
            "NGMIX_N_EPOCH_FAILED": "n_epoch_failed",
            "NGMIX_N_EPOCH_INTERP": "n_epoch_interp",
            "NGMIX_MIN_DIST_INTERP": "min_dist_interp",
            "NGMIX_MIN_DIST_NOISEFILL": "min_dist_noisefill",
        }
        ngmix_defects = {
            out: first[col] for out, col in defect_columns.items()
        }
        # Needed in both moments and non-moments modes (used unconditionally
        # below), so read them outside the branch.
        ngmix_mcal_flags = first["mcal_flags"]
        ngmix_id = first["id"]

        n_obj = len(self._obj_id)
        self._w_log.info(f"writing ngmix info for {n_obj} objects")

        # An object ngmix never fit has no metacal result at all.
        never_fit = {}

        if moments:
            m = "m"
        else:
            m = ""

            self._add2dict("NGMIX_N_EPOCH", np.zeros(n_obj))
            self._add2dict(
                "NGMIX_MCAL_TYPES_FAIL",
                np.full(n_obj, get_mcal_types_fail(never_fit), dtype=float),
            )
            self._add2dict("NGMIX_N_EPOCH_FAILED", np.zeros(n_obj))
            self._add2dict("NGMIX_N_EPOCH_INTERP", np.zeros(n_obj))
            self._add2dict("NGMIX_MIN_DIST_INTERP", np.full(n_obj, -1.0))
            self._add2dict("NGMIX_MIN_DIST_NOISEFILL", np.full(n_obj, -1.0))
            self._add2dict("NGMIX_IVAR_R", np.zeros(n_obj, dtype=np.float32))

        prefix = f"NGMIX{m}"

        # Galaxy (no object token), original image PSF (PSF_ORIG) and metacal
        # reconvolution kernel (PSF_RECONV); see ngmix.average_original_psf /
        # average_multiepoch_psf for what each PSF family is. G1/G2 are scalar
        # reduced-shear components, not a 2-vector. Sentinels:
        # sizes/fluxes/mags 0, *_ERR fluxes/mags -1, ellipticities -10,
        # *_ERR sizes 1e30; flags as ngmix derives for an empty metacal result
        # (never_fit).
        for key_str in (
            f"{prefix}_T_",
            f"{prefix}_SNR_",
            f"{prefix}_FLUX_",
            f"{prefix}_MAG_",
            f"{prefix}_T_PSF_ORIG_",
            f"{prefix}_T_PSF_RECONV_",
        ):
            self._update_dict(key_str, np.zeros(n_obj))
        self._update_dict(
            f"{prefix}_FLAGS_",
            np.full(n_obj, get_type_flags(never_fit), dtype=float),
        )
        has_nfev = "nfev_fit" in tables[self._key_ends[0]]
        if has_nfev:
            self._update_dict(
                f"{prefix}_NFEV_FIT_",
                np.full(n_obj, -1, dtype=np.int64),
            )
        for key_str in (
            f"{prefix}_FLUX_ERR_",
            f"{prefix}_MAG_ERR_",
        ):
            self._update_dict(key_str, np.ones(n_obj) * -1)
        for key_str in (
            f"{prefix}_G1_",
            f"{prefix}_G2_",
            f"{prefix}_G1_ERR_",
            f"{prefix}_G2_ERR_",
            f"{prefix}_G1_PSF_ORIG_",
            f"{prefix}_G2_PSF_ORIG_",
            f"{prefix}_G1_ERR_PSF_ORIG_",
            f"{prefix}_G2_ERR_PSF_ORIG_",
            f"{prefix}_G1_PSF_RECONV_",
            f"{prefix}_G2_PSF_RECONV_",
            f"{prefix}_G1_ERR_PSF_RECONV_",
            f"{prefix}_G2_ERR_PSF_RECONV_",
        ):
            self._update_dict(key_str, np.ones(n_obj) * -10.0)
        for key_str in (
            f"{prefix}_T_ERR_",
            f"{prefix}_T_ERR_PSF_ORIG_",
            f"{prefix}_T_ERR_PSF_RECONV_",
        ):
            self._update_dict(key_str, np.ones(n_obj) * 1e30)
        self._add2dict(
            f"{prefix}_MCAL_FLAGS",
            np.full(n_obj, get_mcal_flags(never_fit), dtype=float),
        )

        # O(N) vectorized alignment of ngmix rows to catalogue order (first match
        # wins, matching np.where(id_tmp == ngmix_id)[0][0]).
        per_image = "NGMIX_SLOT" in self._final_cat
        ngmix_key, obj_key = ngmix_id.tolist(), self._obj_id.tolist()
        if per_image:
            ngmix_key = list(zip(ngmix_key, slots(ngmix_key).tolist()))
            obj_key = list(zip(obj_key, self._final_cat["NGMIX_SLOT"].tolist()))
        row_by_id = {}
        for row_i, nid in enumerate(ngmix_key):
            if nid not in row_by_id:
                row_by_id[nid] = row_i
        match = np.fromiter(
            (row_by_id.get(i, -1) for i in obj_key),
            dtype=np.int64,
            count=n_obj,
        )
        found = match >= 0
        src_idx = match[found]

        if found.any():
            for key in self._key_ends:
                ncf_data = tables[key]
                col_map = [
                    (f"{prefix}_G1_{key}", "g1"),
                    (f"{prefix}_G2_{key}", "g2"),
                    (f"{prefix}_G1_ERR_{key}", "g1_err"),
                    (f"{prefix}_G2_ERR_{key}", "g2_err"),
                    (f"{prefix}_T_{key}", "T"),
                    (f"{prefix}_T_ERR_{key}", "T_err"),
                    (f"{prefix}_SNR_{key}", "s2n"),
                    (f"{prefix}_FLUX_{key}", "flux"),
                    (f"{prefix}_FLUX_ERR_{key}", "flux_err"),
                    (f"{prefix}_MAG_{key}", "mag"),
                    (f"{prefix}_MAG_ERR_{key}", "mag_err"),
                    (f"{prefix}_FLAGS_{key}", "flags"),
                ]
                if has_nfev:
                    col_map.append((f"{prefix}_NFEV_FIT_{key}", "nfev_fit"))
                for family, obj in (
                    ("orig", "PSF_ORIG"),
                    ("reconv", "PSF_RECONV"),
                ):
                    col_map.extend(
                        [
                            (f"{prefix}_G1_{obj}_{key}", f"g1_psf_{family}"),
                            (f"{prefix}_G2_{obj}_{key}", f"g2_psf_{family}"),
                            (
                                f"{prefix}_G1_ERR_{obj}_{key}",
                                f"g1_err_psf_{family}",
                            ),
                            (
                                f"{prefix}_G2_ERR_{obj}_{key}",
                                f"g2_err_psf_{family}",
                            ),
                            (f"{prefix}_T_{obj}_{key}", f"T_psf_{family}"),
                            (
                                f"{prefix}_T_ERR_{obj}_{key}",
                                f"T_err_psf_{family}",
                            ),
                        ]
                    )
                for dst_col, src_col in col_map:
                    self._output_dict[dst_col][found] = ncf_data[src_col][src_idx]

            self._output_dict[f"{prefix}_MCAL_FLAGS"][found] = (
                ngmix_mcal_flags[src_idx]
            )
            if not moments:
                self._output_dict[f"NGMIX{m}_N_EPOCH"][found] = (
                    ngmix_n_epoch[src_idx]
                )
                self._output_dict[f"NGMIX{m}_MCAL_TYPES_FAIL"][found] = (
                    ngmix_mcal_types_fail[src_idx]
                )
                for out, values in ngmix_defects.items():
                    self._output_dict[out][found] = values[src_idx]
                if "ivar_r" in first:
                    self._output_dict["NGMIX_IVAR_R"][found] = (
                        first["ivar_r"][src_idx].astype(np.float32)
                    )

        if not moments:
            n_ivar_slots = 0
            while f"exp_id_{n_ivar_slots + 1}" in first:
                n_ivar_slots += 1
            if n_ivar_slots:
                self._ngmix_exp_id = np.full(
                    (n_obj, n_ivar_slots), -1, dtype=np.int32
                )
                self._ngmix_exp_ccd = np.full(
                    (n_obj, n_ivar_slots), -1, dtype=np.int32
                )
                self._ngmix_exp_ivar = np.zeros(
                    (n_obj, n_ivar_slots), dtype=np.float32
                )
                if found.any():
                    for k in range(n_ivar_slots):
                        self._ngmix_exp_id[found, k] = (
                            first[f"exp_id_{k + 1}"][src_idx].astype(np.int32)
                        )
                        self._ngmix_exp_ccd[found, k] = (
                            first[f"exp_ccd_{k + 1}"][src_idx].astype(np.int32)
                        )
                        self._ngmix_exp_ivar[found, k] = (
                            first[f"exp_ivar_{k + 1}"][src_idx].astype(np.float32)
                        )
            else:
                self._ngmix_exp_id = None
                self._ngmix_exp_ccd = None
                self._ngmix_exp_ivar = None

        if per_image and not moments:
            for key in self._key_ends:
                data = tables[key]
                for col, (fill, dtype) in PER_IMAGE_COLUMNS.items():
                    values = np.full(n_obj, fill, dtype=dtype)
                    values[found] = data[col][src_idx]
                    self._add2dict(f"NGMIX_{col.upper()}_{key}", values)

        # Columns of a fit joint with Subaru's coadds (ngmix HSC_Z_DIR and
        # HSC_G_DIR): NGMIX_SNR_R, and for each band NGMIX_HSC_<B>,
        # NGMIX_SNR_<B> and NGMIX_FLUX[_ERR]_<B> per metacal type, plus per-stamp
        # PSF, calibrated sky inverse variance (NGMIX_IVAR_<B>, float32, 0 where
        # absent), and contributing visit count (NGMIX_N_VISITS_<B>, int16, 0
        # where absent), which every table holds alike. A fit that did not take
        # the band has HSC_<B> 0 and NaN S/N and flux; the PSF is NaN only where
        # the stamp has none in the band.
        bands = [band for band in HSC_BANDS if f"hsc_{band}" in first]
        for key in self._key_ends if bands else ():
            data = tables[key]
            for col in ["s2n_r", *(c for b in bands for c in hsc_columns(b))]:
                per_stamp = (
                    "psf" in col
                    or col.startswith("ivar_")
                    or col.startswith("n_visits_")
                )
                if not per_stamp:
                    out = f"{col.upper().replace('S2N', 'SNR')}_{key}"
                elif key == "NOSHEAR":
                    out = col.upper()
                else:
                    continue
                if col.startswith("ivar_"):
                    values = np.zeros(n_obj, dtype=np.float32)
                    if col in data:
                        values[found] = data[col][src_idx].astype(np.float32)
                elif col.startswith("n_visits_"):
                    values = np.zeros(n_obj, dtype=np.int16)
                    if col in data:
                        values[found] = data[col][src_idx].astype(np.int16)
                else:
                    values = np.full(n_obj, 0 if col.startswith("hsc") else np.nan)
                    values[found] = data[col][src_idx]
                self._add2dict(f"NGMIX_{out}", values)

        return None

    def _save_psf_data(
        self, galaxy_psf_path, n_epoch_slots=None, epoch_slots=True
    ):
        """Save PSF data.

        Save the PSF catalogue into the final one: the per-object epoch
        count ``N_EPOCH`` and, if ``epoch_slots``, the per-epoch column
        families ``HSM_*_PSF_n`` (``psf_shape_cols``), ``EXP_ID_n`` and
        ``CCD_n``. Slot ``n`` of every family refers to the same epoch;
        slots no epoch fills keep the family's sentinel.

        ``N_EPOCH`` counts the object's entries in the PSF catalogue, i.e.
        the epochs whose CCD passed PSF-model validation and so have an
        interpolated PSF; ngmix fits no other epoch. It is at most
        the sexcat's geometric ``N_EPOCH``, the count of CCDs whose footprint holds
        the object, and 0 for an object the PSF catalogue marks
        ``"empty"``. An epoch whose PSF shape fit failed
        (``HSM_FLAG_PSF != 0``) still counts: its PSF exists.

        @sc [label:schema] psf-epoch-slot-columns
        The per-epoch families are ``psf_shape_cols`` plus ``EXP_ID``/``CCD``,
        all slot-aligned by the producer's epoch enumeration; the names must
        be a subset of what ``PSFExInterpolator._interpolate_me`` writes into
        ``SHAPES`` (``test_hsm_column_seams``).

        Parameters
        ----------
        galaxy_psf_path : str
            Path to the PSF catalogue to save
        n_epoch_slots : int, optional
            Number of slots written per family; if ``None``, the tile's
            geometric ``max(N_EPOCH) + 1`` from the sexcat, which bounds every object's PSF
            epoch count
        epoch_slots : bool, optional
            Write the per-epoch column families; default ``True``

        Raises
        ------
        ValueError
            If an object has more epochs than ``n_epoch_slots``

        """
        n_obj = len(self._obj_id)
        n_epoch = np.zeros(n_obj, dtype="int32")

        if not epoch_slots:
            n_slots = 0
        elif n_epoch_slots is None:
            n_slots = int(np.max(self._final_cat["N_EPOCH"], initial=0)) + 1
        else:
            n_slots = n_epoch_slots

        # Per-epoch PSF shape columns copied from the producer's SHAPES dict:
        # (column, empty-slot fill, dtype). Fills are out of physical range
        # so an unmeasured slot cannot pass for a measurement. HSM_T_PSF
        # already holds T (sigma_to_T applied at the producer's
        # _interpolate_me).
        psf_shape_cols = [
            ("HSM_G1_PSF", -10.0, float),
            ("HSM_G2_PSF", -10.0, float),
            ("HSM_T_PSF", 0.0, float),
            ("HSM_FLAG_PSF", 1, "int16"),
            ("HSM_M4_1_PSF", -10.0, float),
            ("HSM_M4_2_PSF", -10.0, float),
            ("HSM_RHO4_PSF", -1.0, float),
        ]
        # Per-epoch exposure ID, CCD number, and calibrated sky inverse
        # variance, slot-aligned with HSM_*_PSF_n; -1 marks an empty ID/CCD
        # slot and 0.0 (float32, matching HSM_T_PSF_n) marks an empty or
        # dropped-epoch EXP_IVAR slot.
        epoch_id_cols = [
            ("EXP_ID", -1, "int32"),
            ("CCD", -1, "int32"),
            ("EXP_IVAR", 0.0, np.float32),
        ]

        self._output_dict = {
            f"{name}_{idx + 1}": np.full(n_obj, fill, dtype=dtype)
            for name, fill, dtype in psf_shape_cols + epoch_id_cols
            for idx in range(n_slots)
        }

        # Stream the SQLite store sequentially in one lock-free read so we
        # avoid N random B-tree lookups and never hold all stamps in memory.
        key_to_idx = {}
        for idx, id_tmp in enumerate(self._obj_id.tolist()):
            key_to_idx.setdefault(str(id_tmp), []).append(idx)
        seen = np.zeros(n_obj, dtype=bool)
        conn = sqlite3.connect(
            f"file:{galaxy_psf_path}?immutable=1", uri=True
        )
        try:
            cur = conn.execute("SELECT key, value FROM unnamed")
            for k_str, raw_val in cur:
                idxs = key_to_idx.get(k_str)
                if idxs is None:
                    continue
                obj_epochs = _sqlite_decode(raw_val)
                for idx in idxs:
                    seen[idx] = True
                if obj_epochs == "empty":
                    continue
                n_ep = len(obj_epochs)
                for idx in idxs:
                    n_epoch[idx] = n_ep
                if not epoch_slots:
                    continue
                if n_ep > n_slots:
                    raise ValueError(
                        f"Object {self._obj_id[idxs[0]]} has N_EPOCH={n_ep}"
                        + f" PSF epochs, more than the {n_slots}"
                        + f" per-epoch slots (N_EPOCH_SLOTS={n_epoch_slots})"
                    )
                for epoch, (key, gpc_data) in enumerate(obj_epochs.items()):
                    shapes = gpc_data["SHAPES"]
                    exp_name, ccd_n = key.split("-", 1)
                    exp_i, ccd_i = int(exp_name), int(ccd_n)
                    ep1 = epoch + 1
                    for idx in idxs:
                        self._output_dict[f"EXP_ID_{ep1}"][idx] = exp_i
                        self._output_dict[f"CCD_{ep1}"][idx] = ccd_i
                    if shapes["HSM_FLAG_PSF"] != 0:
                        continue
                    for name, fill, _ in psf_shape_cols:
                        val = shapes.get(name, fill)
                        arr = self._output_dict[f"{name}_{ep1}"]
                        for idx in idxs:
                            arr[idx] = val
        finally:
            conn.close()

        ngmix_exp_id = getattr(self, "_ngmix_exp_id", None)
        if epoch_slots and n_slots > 0 and ngmix_exp_id is not None:
            ngmix_exp_ccd = self._ngmix_exp_ccd
            ngmix_exp_ivar = self._ngmix_exp_ivar
            for ep1 in range(1, n_slots + 1):
                exp_id = self._output_dict[f"EXP_ID_{ep1}"][:, None]
                ccd = self._output_dict[f"CCD_{ep1}"][:, None]
                match = (
                    (ngmix_exp_id == exp_id)
                    & (ngmix_exp_ccd == ccd)
                    & (exp_id >= 0)
                )
                self._output_dict[f"EXP_IVAR_{ep1}"] = np.where(
                    match, ngmix_exp_ivar, np.float32(0.0)
                ).sum(axis=1, dtype=np.float32)

        if not seen.all():
            miss_idx = int(np.flatnonzero(~seen)[0])
            raise KeyError(
                f"Object {self._obj_id[miss_idx]} is missing from "
                f"{galaxy_psf_path}; the galaxy PSF catalogue and the "
                "SExtractor catalogue do not match"
            )

        self._output_dict = {"N_EPOCH": n_epoch, **self._output_dict}
