"""WEIGHTMASK.

Generate per-CCD inverse-variance weight maps and defect flag masks for
single-exposure images using ``astroai/weightmask``.

"""

from __future__ import annotations

import contextlib
import io
import os
import re
from pathlib import Path

import numpy as np
import sep
import yaml
from astropy.io import fits
from scipy.ndimage import label
from weightmask import QUALITY_BITS
from weightmask import __version__ as WM_VERSION
from weightmask.bad import compute_flat_bad_mask_cached
from weightmask.config import clean_config_dict, resolve_config
from weightmask.contract import DEFAULT_ZERO_WEIGHT_BITS
from weightmask.process import process_image

from shapepipe.pipeline import file_io

# @sc [decision:masking.pixel_mask_source]
# Defect bits written to ShapePipe's per-CCD flag FITS image: every weightmask
# quality bit that zeroes weight (BAD=1, SAT=2, CR=4, STREAK=16,
# INVALID_VARIANCE=32, NO_DATA=64), excluding DETECTED=8 so stars and galaxies
# are never flagged as defects in SExtractor IMAFLAGS_ISO or ngmix.
DEFECT_BITS = int(DEFAULT_ZERO_WEIGHT_BITS)

# Cosmic-ray candidate value of the delivered CFIS flag maps (WeightWatcher).
# In sharp seeing it covers the cores of most faint stars, so compact islands
# of it are left out of the preserved survey mask and weightmask's own
# cosmic-ray detection, which spares stars, replaces them. Islands larger than
# SURVEY_CR_MAX_AREA pixels (8-connected) are CCD edges and bleed trails, and
# stay masked; star cores flagged with it span at most ~30 pixels.
SURVEY_CR_FLAG = 8
SURVEY_CR_MAX_AREA = 50

# Pixels above threshold that one weightmask detection pass may hold. sep's
# default of 300,000 is 3% of a CCD, which one wide aircraft trail exceeds, and
# sep then raises instead of returning sources. The limit changes no result
# below it.
sep.set_extract_pixstack(3_000_000)

_CCD_SUFFIX_RE = re.compile(r"-(\d+)$")


def parse_ccd_index(file_number_string: str) -> int:
    """Extract the 0-based CCD index from a ShapePipe file number string.

    Parameters
    ----------
    file_number_string : str
        ShapePipe numbering suffix such as ``"-2514827-23"``.

    Returns
    -------
    int
        Zero-based CCD index.

    Raises
    ------
    ValueError
        If no trailing ``-<int>`` CCD index is present.

    """
    match = _CCD_SUFFIX_RE.search(file_number_string)
    if match is None:
        raise ValueError(
            "Cannot parse CCD index from "
            f"file_number_string={file_number_string!r}; "
            "expected a trailing '-<ccd>' integer."
        )
    return int(match.group(1))


# ShapePipe's departures from weightmask's packaged defaults, each kept unless
# the YAML sets it. Streak masking is off: it doubles the run time and flags
# bright-star diffraction spikes on CFIS. L.A.Cosmic's object limit is
# astroscrappy's 5, without the boost by masked fraction: the packaged 15
# lets compact cosmic rays through into the PSF-star sample, and 5 still
# leaves the cores of faint Gaia stars unmasked in 0.42 arcsec seeing.
SHAPEPIPE_DEFAULTS = {
    "streak_masking": {"enable": False},
    "cosmic_ray": {"objlim": 5.0, "dynamic_objlim": False},
}


def load_weightmask_config(
    config_path: str | Path | None = None,
    streak_masking: bool | None = None,
) -> dict:
    """Resolve a ``weightmask`` configuration dictionary.

    Parameters
    ----------
    config_path : str or pathlib.Path, optional
        Optional YAML file containing overrides merged over
        ``SHAPEPIPE_DEFAULTS`` and ``weightmask``'s packaged defaults.
    streak_masking : bool, optional
        If provided, overrides ``streak_masking.enable`` after loading
        ``config_path``.

    Returns
    -------
    dict
        Validated ``weightmask`` configuration dictionary.

    """
    overrides: dict = {}
    if config_path:
        path = Path(config_path)
        if not path.is_file():
            raise FileNotFoundError(f"weightmask config not found: {path}")
        raw = yaml.safe_load(path.read_text(encoding="utf-8"))
        if raw is not None:
            if not isinstance(raw, dict):
                raise ValueError(
                    f"weightmask config {path} must be a YAML mapping."
                )
            overrides = clean_config_dict(raw)

    for section, defaults in SHAPEPIPE_DEFAULTS.items():
        overrides[section] = defaults | dict(overrides.get(section) or {})
    if streak_masking is not None:
        overrides["streak_masking"]["enable"] = bool(streak_masking)

    return resolve_config(overrides)


def resolve_flat_hdu(
    flat_dir: str | Path,
    sci_header: fits.Header,
    ccd_index: int,
    flat_cfg: dict,
) -> tuple[np.ndarray, np.ndarray, Path]:
    """Load the matching flatfield HDU and compute its cached bad-pixel mask.

    Parameters
    ----------
    flat_dir : str or pathlib.Path
        Directory holding master flat MEF files named by the header ``FLAT``
        keyword (with or without a ``.fz`` suffix).
    sci_header : astropy.io.fits.Header
        Science CCD header carrying the ``FLAT`` keyword.
    ccd_index : int
        Zero-based CCD index (HDU index ``ccd_index + 1`` in the flat MEF).
    flat_cfg : dict
        Resolved ``flat_masking`` configuration section.

    Returns
    -------
    flat_data : numpy.ndarray
        Two-dimensional float32 flatfield array for this CCD.
    flat_bad_mask : numpy.ndarray
        Boolean bad-pixel/bad-column mask derived from the flatfield.
    flat_path : pathlib.Path
        Resolved path to the flatfield MEF file.

    Raises
    ------
    KeyError
        If ``FLAT`` is absent from ``sci_header``.
    FileNotFoundError
        If the referenced flatfield file does not exist in ``flat_dir``.
    ValueError
        If the flat MEF does not contain HDU ``ccd_index + 1``.

    """
    flat_name = sci_header.get("FLAT")
    if not flat_name:
        raise KeyError(
            "FLAT_DIR was specified, but the science header has no "
            "'FLAT' keyword."
        )
    flat_root = Path(flat_dir)
    candidates = [flat_root / str(flat_name)]
    if not str(flat_name).endswith(".fz"):
        candidates.append(flat_root / f"{flat_name}.fz")
    flat_path = next((p for p in candidates if p.is_file()), None)
    if flat_path is None:
        raise FileNotFoundError(
            f"Master flat '{flat_name}' not found in {flat_root}"
        )

    hdu_index = ccd_index + 1
    with fits.open(flat_path) as hdul:
        if hdu_index >= len(hdul):
            raise ValueError(
                f"Flat {flat_path} has {len(hdul)} HDUs; "
                f"cannot read HDU {hdu_index}."
            )
        flat_data = np.ascontiguousarray(
            hdul[hdu_index].data, dtype=np.float32
        )

    flat_bad_mask = compute_flat_bad_mask_cached(
        flat_data,
        flat_cfg,
        flat_path=str(flat_path),
        hdu_index=hdu_index,
    )
    return flat_data, flat_bad_mask, flat_path


def build_survey_badpix_mask(
    flag_path: str | Path | None = None,
    weight_path: str | Path | None = None,
    shape: tuple[int, int] | None = None,
) -> np.ndarray | None:
    """Build a boolean defect mask from delivered survey flag/weight splits.

    When running without master flatfields, CFIS delivered survey flags and
    zero-weight pixels carry Elixir's static bad pixels, bad columns, and hot
    pixels. Passing their union into ``weightmask`` as ``badpix_mask`` keeps
    those defects while letting ``weightmask`` add histogram saturation,
    bleed trails, and cosmic-ray masking on top. Compact islands of the
    delivered cosmic-ray value ``SURVEY_CR_FLAG``, and the zero weight they
    alone set, are left out: ``weightmask`` re-detects the cosmic rays among
    them without masking star cores.

    Parameters
    ----------
    flag_path : str or pathlib.Path, optional
        Path to the delivered per-CCD flag FITS file.
    weight_path : str or pathlib.Path, optional
        Path to the delivered per-CCD weight FITS file.
    shape : tuple of int, optional
        Expected ``(ny, nx)`` array shape.

    Returns
    -------
    numpy.ndarray of bool or None
        Boolean mask where ``True`` marks a delivered survey defect pixel, or
        ``None`` if neither path is supplied.

    """
    if flag_path is None and weight_path is None:
        return None

    bad = None
    compact_cr = False
    if flag_path is not None:
        flag_arr = np.asarray(fits.getdata(flag_path))
        if not np.issubdtype(flag_arr.dtype, np.signedinteger):
            flag_arr = flag_arr.astype(np.int32)
        if shape is not None and flag_arr.shape != shape:
            raise ValueError(
                f"Survey flag shape {flag_arr.shape} does not match "
                f"science shape {shape}."
            )
        cr = (flag_arr & SURVEY_CR_FLAG) != 0
        islands, _ = label(cr, structure=np.ones((3, 3)))
        area = np.bincount(islands.ravel())[islands]
        compact_cr = cr & (area <= SURVEY_CR_MAX_AREA)
        bad = ((flag_arr & ~SURVEY_CR_FLAG) != 0) | (cr & ~compact_cr)
    if weight_path is not None:
        weight_arr = fits.getdata(weight_path)
        if shape is not None and weight_arr.shape != shape:
            raise ValueError(
                f"Survey weight shape {weight_arr.shape} does not match "
                f"science shape {shape}."
            )
        zero_w = ((~np.isfinite(weight_arr)) | (weight_arr <= 0)) & ~compact_cr
        bad = zero_w if bad is None else (bad | zero_w)
    return bad


class WeightMaskProcessor:
    """Run ``weightmask`` on one per-CCD image and write weight and flag FITS.

    @sc [decision:masking.pixel_mask_source]
    Produces a rescaled masked inverse-variance weight map (``float32``) and an
    ``int16`` defect bitmask with ``QUALITY_BITS['DETECTED']`` stripped so
    ``flag != 0`` coincides with ``weight == 0`` for SExtractor,
    ``vignetmaker``, ``ngmix``, and ``exp_maps``.

    Parameters
    ----------
    image_path : str
        Path to the single-CCD science image FITS file.
    output_dir : str
        Directory where output weight and flag FITS files are written.
    file_number_string : str
        ShapePipe numbering string (e.g. ``"-2514827-0"``).
    weight_path : str, optional
        Path to the delivered per-CCD weight FITS file (used when
        ``preserve_survey_mask`` is ``True``).
    flag_path : str, optional
        Path to the delivered per-CCD flag FITS file (used when
        ``preserve_survey_mask`` is ``True``).
    config_path : str, optional
        Optional YAML file with ``weightmask`` config overrides.
    streak_masking : bool, optional
        Override ``streak_masking.enable``. Default is ``False``.
    preserve_survey_mask : bool, optional
        If ``True`` (default), pass delivered survey defects
        ``(flag != 0) | (weight <= 0)``, less compact cosmic-ray islands (see
        :func:`build_survey_badpix_mask`), into ``weightmask`` as
        ``badpix_mask``.
    flat_dir : str, optional
        Optional directory containing master flat MEF files matching header
        ``FLAT``. When unset, ``weightmask`` assumes unit flat ``F = 1``.
    output_suffix : sequence of str, optional
        Two-element sequence ``(weight_prefix, flag_prefix)``; defaults to
        ``("weight", "flag")``.
    w_log : logging.Logger, optional
        Pipeline worker logger.

    """

    def __init__(
        self,
        image_path,
        output_dir,
        file_number_string,
        weight_path=None,
        flag_path=None,
        config_path=None,
        streak_masking=False,
        preserve_survey_mask=True,
        flat_dir=None,
        output_suffix=("weight", "flag"),
        w_log=None,
    ):
        if len(output_suffix) != 2:
            raise ValueError(
                "OUTPUT_SUFFIX must have 2 entries (weight, flag); "
                f"got {output_suffix!r}."
            )
        self._image_path = image_path
        self._output_dir = output_dir
        self._file_number_string = file_number_string
        self._weight_path = weight_path
        self._flag_path = flag_path
        self._config_path = config_path or None
        self._streak_masking = streak_masking
        self._preserve_survey_mask = bool(preserve_survey_mask)
        self._flat_dir = flat_dir or None
        self._weight_prefix, self._flag_prefix = output_suffix
        self._w_log = w_log

    def process(self) -> dict:
        """Run ``weightmask`` on the CCD image and write weight and flag FITS.

        Returns
        -------
        dict
            Summary metadata (saturation level/method, per-bit pixel counts,
            output paths).

        """
        with fits.open(self._image_path) as hdul:
            # Keep native integer dtype (e.g. int16 on CFIS) so weightmask's
            # saturation detector sees the true integer ceiling rather than an
            # inflated header SATURATE keyword.
            sci_data = hdul[0].data
            sci_header = hdul[0].header.copy()

        config = load_weightmask_config(
            config_path=self._config_path,
            streak_masking=self._streak_masking,
        )

        flat_data = None
        flat_bad_mask = None
        flat_used = False
        if self._flat_dir:
            ccd_index = parse_ccd_index(self._file_number_string)
            flat_data, flat_bad_mask, _ = resolve_flat_hdu(
                self._flat_dir, sci_header, ccd_index, config["flat_masking"]
            )
            flat_used = True

        badpix_mask = None
        if self._preserve_survey_mask:
            badpix_mask = build_survey_badpix_mask(
                flag_path=self._flag_path,
                weight_path=self._weight_path,
                shape=sci_data.shape,
            )

        stdout_buf = io.StringIO()
        with contextlib.redirect_stdout(stdout_buf):
            quality_mask, _ivar, weight_map, _conf, _sky, info = process_image(
                sci_data,
                dict(sci_header),
                flat_data,
                config,
                bad_mask=flat_bad_mask,
                badpix_mask=badpix_mask,
            )

        if self._w_log is not None:
            captured = stdout_buf.getvalue().strip()
            if captured:
                self._w_log.debug(captured)

        # Strip DETECTED (bit 3 = 8) so nonzero flag means defect everywhere
        # in ShapePipe, matching weight == 0.
        defect_flag = (quality_mask & DEFECT_BITS).astype(np.int16)
        weight_out = np.asarray(weight_map, dtype=np.float32)

        out_header = sci_header.copy()
        out_header["WM_VER"] = (str(WM_VERSION), "weightmask version")
        out_header["WM_SATLV"] = (
            float(info["SAT_LVL"]),
            "weightmask saturation threshold (ADU)",
        )
        out_header["WM_SATMT"] = (
            str(info["SAT_METH"])[:68],
            "weightmask saturation method",
        )
        out_header["WM_STRK"] = (
            bool(config["streak_masking"]["enable"]),
            "weightmask streak masking enabled",
        )
        out_header["WM_SRVM"] = (
            bool(badpix_mask is not None),
            "delivered survey mask preserved in BAD",
        )
        out_header["WM_FLAT"] = (
            bool(flat_used),
            "master flatfield supplied to weightmask",
        )

        os.makedirs(self._output_dir, exist_ok=True)
        weight_out_path = os.path.join(
            self._output_dir,
            f"{self._weight_prefix}{self._file_number_string}.fits",
        )
        flag_out_path = os.path.join(
            self._output_dir,
            f"{self._flag_prefix}{self._file_number_string}.fits",
        )

        for path, array in (
            (weight_out_path, weight_out),
            (flag_out_path, defect_flag),
        ):
            out_file = file_io.FITSCatalogue(
                path, open_mode=file_io.BaseCatalogue.OpenMode.ReadWrite
            )
            out_file.save_as_fits(
                data=array, image=True, image_header=out_header
            )

        counts = {
            name.lower(): int(np.count_nonzero((defect_flag & bit) != 0))
            for name, bit in QUALITY_BITS.items()
            if bit & DEFECT_BITS
        }
        elapsed = float(info.get("timings", {}).get("hdu_total", 0.0))
        if self._w_log is not None:
            self._w_log.info(
                f"weightmask{self._file_number_string}: "
                f"SAT={info['SAT_LVL']:.1f} ({info['SAT_METH']}), "
                f"BAD={counts['bad']}, SAT_px={counts['sat']}, "
                f"CR={counts['cr']}, STREAK={counts['streak']}, "
                f"NO_DATA={counts['no_data']} ({elapsed:.1f}s)"
            )

        return {
            "weight_path": weight_out_path,
            "flag_path": flag_out_path,
            "sat_level": float(info["SAT_LVL"]),
            "sat_method": str(info["SAT_METH"]),
            "counts": counts,
            "elapsed_s": elapsed,
        }
