"""SEXTRACTOR SCRIPT.

This module builds the SExtractor command line.

:Author: Axel Guinot, Martin Kilbinger

"""

import re

import numpy as np
from astropy.io import fits
from astropy.wcs.wcs import InvalidCoordinateError

from shapepipe.pipeline import file_io
from shapepipe.pipeline.sqlite_store import read_sqlitedict


def cut_stamps(array, col, row, stamp_size, fill):
    """Cut one square stamp per object from a 2-D array.

    Each stamp is ``stamp_size`` pixels on a side with the 0-based pixel
    (``row``, ``col``) at index ``stamp_size // 2`` on both axes; pixels off
    the array take ``fill``. This is the window SExtractor cuts ``VIGNET``
    with, so stamps cut at the same centres from arrays on one pixel grid are
    registered pixel for pixel.

    Parameters
    ----------
    array : numpy.ndarray
        2-D array, shape ``(ny, nx)``
    col, row : array_like of int
        0-based column and row of each stamp's centre pixel
    stamp_size : int
        Side length of the stamps
    fill : scalar
        Value of the stamp pixels off the array

    Returns
    -------
    numpy.ndarray
        Stamps, shape ``(n_obj, stamp_size, stamp_size)``, dtype of ``array``

    """
    ny, nx = array.shape
    half = stamp_size // 2
    stamps = np.full((len(col), stamp_size, stamp_size), fill, array.dtype)
    for i, (xi, yi) in enumerate(zip(col, row)):
        x0, y0 = xi - half, yi - half
        xc0, xc1 = max(0, x0), min(nx, x0 + stamp_size)
        yc0, yc1 = max(0, y0), min(ny, y0 + stamp_size)
        if xc0 >= xc1 or yc0 >= yc1:
            continue
        stamps[i, yc0 - y0:yc1 - y0, xc0 - x0:xc1 - x0] = (
            array[yc0:yc1, xc0:xc1]
        )
    return stamps


def seg_vignet_column(seg_vignets):
    """The ``SEG_VIGNET`` LDAC column: one int32 seg stamp per object.

    Parameters
    ----------
    seg_vignets : numpy.ndarray
        Segmentation stamps, shape ``(n_obj, stamp_size, stamp_size)``, cut
        on ``VIGNET``'s grid (:func:`cut_stamps`)

    Returns
    -------
    astropy.io.fits.Column
        The column, laid out as ``VIGNET`` is

    """
    n_obj, ny, nx = seg_vignets.shape
    return fits.Column(
        name="SEG_VIGNET",
        format=f"{ny * nx}J",
        array=seg_vignets.astype(np.int32, copy=False).reshape(n_obj, ny * nx),
        dim=f"({nx},{ny})",
    )


# Double-precision positions add_seg_vignet centres SEG_VIGNET on.
DOUBLE_POSITIONS = ("X_IMAGE_DBL", "Y_IMAGE_DBL")


def vignet_centre(pos):
    """The 0-based pixel SExtractor centres VIGNET on, along one axis.

    SExtractor 2.25.0 (``src/analyse.c``, ``ix=(int)(obj->mx+0.49999)``,
    unchanged in Debian's 2.25.0+ds-3) truncates the 0-based barycentre plus
    0.49999. That is not round-to-nearest: a fractional part in
    [0.5, 0.50001) goes down, where ``np.rint`` would go up (or to even).

    Parameters
    ----------
    pos : array_like of float
        1-based double-precision position (``X_IMAGE_DBL`` or
        ``Y_IMAGE_DBL``; SExtractor writes ``mx + 1``)

    Returns
    -------
    numpy.ndarray
        0-based pixel index, int64

    """
    mx = np.asarray(pos, np.float64) - 1.0
    return np.trunc(mx + 0.49999).astype(np.int64)


def seg_vignet_param_file(dot_param, output_path):
    """Write a SExtractor parameter file that also asks for the double
    positions.

    SExtractor centres VIGNET from its double-precision barycentre
    (:func:`vignet_centre`), which the float32 ``X_IMAGE`` / ``Y_IMAGE``
    cannot resolve near half pixels; ``X_IMAGE_DBL`` / ``Y_IMAGE_DBL``
    carry it.
    :func:`add_seg_vignet` reads them and drops them again.

    Parameters
    ----------
    dot_param : str
        Path to the configured parameter file
    output_path : str
        Path to write the extended parameter file to

    Returns
    -------
    str
        ``output_path``

    """
    with open(dot_param) as f:
        text = f.read()
    if text and not text.endswith("\n"):
        text += "\n"
    with open(output_path, "w") as f:
        f.write(text + "".join(f"{name}\n" for name in DOUBLE_POSITIONS))
    return output_path


def add_seg_vignet_in_memory(
    hdus,
    seg,
    *,
    keep_status=None,
    cat_path="",
    seg_path="",
    w_log=None,
):
    """Add ``SEG_VIGNET`` and ``SEG_LABEL`` to ``LDAC_OBJECTS`` in memory.

    When ``keep_status`` (a ``NUMBER -> PSF_DET`` mapping from
    ``decouple_detection``) is provided, row filtering, dropped-label
    remapping to ``UNMATCHED_LABEL``, and ``PSF_DET`` attachment are fused into
    the same pass so stamps are cut only for kept rows.
    """
    objects = next(h for h in hdus if h.name == "LDAC_OBJECTS")
    data = objects.data
    missing = [name for name in DOUBLE_POSITIONS if name not in data.names]
    if missing:
        raise ValueError(
            f"{cat_path} lacks {', '.join(missing)}, which SEG_VIGNET is"
            + " centred on; run SExtractor with seg_vignet_param_file."
        )
    all_numbers = np.asarray(data["NUMBER"], dtype=np.int64)
    if keep_status is not None:
        from shapepipe.modules.sextractor_package.match_catalogue import (
            UNMATCHED_LABEL,
            relabel,
        )
        det = np.array(
            [keep_status.get(int(n), 0) for n in all_numbers], dtype=np.int32
        )
        keep = det > 0
        col = vignet_centre(data["X_IMAGE_DBL"][keep])
        row = vignet_centre(data["Y_IMAGE_DBL"][keep])
        size = data["VIGNET"].shape[1]
        seg_vignets = cut_stamps(seg, col, row, size, 0)
        seg_vignets = relabel(
            seg_vignets,
            all_numbers,
            np.where(keep, all_numbers, UNMATCHED_LABEL),
        )
        kept_cols = [
            fits.Column(
                name=c.name,
                format=c.format,
                unit=c.unit,
                dim=c.dim,
                array=data[c.name][keep],
            )
            for c in objects.columns.columns
            if c.name not in DOUBLE_POSITIONS
        ]
        kept_numbers = data["NUMBER"][keep]
        extra_cols = [
            seg_vignet_column(seg_vignets),
            fits.Column(name="SEG_LABEL", format="J", array=kept_numbers),
            fits.Column(name="PSF_DET", format="J", array=det[keep]),
        ]
    else:
        col = vignet_centre(data["X_IMAGE_DBL"])
        row = vignet_centre(data["Y_IMAGE_DBL"])
        size = data["VIGNET"].shape[1]
        seg_vignets = cut_stamps(seg, col, row, size, 0)
        kept_cols = [
            c for c in objects.columns.columns
            if c.name not in DOUBLE_POSITIONS
        ]
        kept_numbers = data["NUMBER"]
        extra_cols = [
            seg_vignet_column(seg_vignets),
            fits.Column(name="SEG_LABEL", format="J", array=kept_numbers),
        ]

    new = fits.BinTableHDU.from_columns(
        kept_cols + extra_cols,
        header=objects.header,
        name="LDAC_OBJECTS",
    )
    if w_log:
        centre = size // 2
        own = (
            np.mean(seg_vignets[:, centre, centre] == kept_numbers)
            if len(col)
            else np.nan
        )
        w_log.info(
            f"SEG_VIGNET cut from {seg_path} for {len(col)} objects;"
            + f" centre label = NUMBER for {own:.4f}"
        )
    return [new if h is objects else h for h in hdus]


def add_seg_vignet(cat_path, seg_path, w_log=None):
    """Add the ``SEG_VIGNET`` column to a SExtractor catalogue.

    The SEGMENTATION check image, whose labels are the catalogue's
    ``NUMBER``, is cut on the grid of each object's VIGNET, centred where
    SExtractor centres VIGNET (:func:`vignet_centre` of ``X_IMAGE_DBL`` /
    ``Y_IMAGE_DBL``, :func:`cut_stamps`), and written, int32 and 0 off the image, as
    ``SEG_VIGNET`` in ``LDAC_OBJECTS``, which sets ngmix's catalogue-level
    neighbour flag. ``SEG_LABEL`` keeps each object's check-image label,
    which the catalogue join does not renumber, so vignetmaker can relabel
    the full check image to the final ``NUMBER``. The double positions
    (:func:`seg_vignet_param_file`) are dropped; every other HDU and column
    is kept.

    Parameters
    ----------
    cat_path : str
        Path to the SExtractor FITS-LDAC catalogue, rewritten in place
    seg_path : str
        Path to the SEGMENTATION check image
    w_log : logging.Logger, optional
        Pipeline logger

    Raises
    ------
    ValueError
        If the catalogue lacks the double positions

    """
    with fits.open(cat_path) as hdul:
        hdus = [hdu.copy() for hdu in hdul]
    seg = fits.getdata(seg_path)
    hdus = add_seg_vignet_in_memory(
        hdus, seg, cat_path=cat_path, seg_path=seg_path, w_log=w_log,
    )
    fits.HDUList(hdus).writeto(cat_path, overwrite=True)


def get_header_value(image_path, key):
    """Get Header Value.

    This function reads a value from the header image.

    Parameters
    ----------
    image_path: str
        Path to the input image
    key: str
        Key from which the value is requested (has to be a float)

    Returns
    -------
    float
        Value associated to the key provided

    """
    h = fits.getheader(image_path)

    val = h[key]

    try:
        val = float(val)
    except Exception:
        raise ValueError(
            f"The key {key} does not return a float value. Got {val}"
        )

    return val


def ccd_candidate_mask(
    w, ra, dec, ccd_size, margin_frac=0.5, *, _trig=None
):
    """CCD Candidate Mask.

    Flag catalogue positions that lie near a CCD's sky footprint.

    @sc [decision:detection.epoch_membership_ccd_bounds,label:invariant] candidate-mask-is-superset
    The mask only prefilters the strict CCD_SIZE test in
    :func:`make_post_process`; it must keep every position that test could
    accept. Tightening it (margin, radius) silently drops epochs and lowers
    N_EPOCH instead of just skipping divergent WCS inversions.

    The footprint is obtained by forward-projecting (pixel to world) the
    CCD centre and corners, which is always well defined.  The returned
    mask selects positions within the corner radius plus a fractional
    margin; only those need the (iterative, and potentially divergent)
    inverse projection in :func:`make_post_process`.

    Parameters
    ----------
    w : astropy.wcs.WCS
        Single-CCD WCS
    ra : numpy.ndarray
        Right ascension values in degrees
    dec : numpy.ndarray
        Declination values in degrees
    ccd_size : list
        CCD pixel bounds ``[xmin, xmax, ymin, ymax]``
    margin_frac : float, optional
        Fractional margin added to the footprint radius; default is
        ``0.5``

    Returns
    -------
    numpy.ndarray
        Boolean mask over the input positions

    """
    xmin, xmax = int(ccd_size[0]), int(ccd_size[1])
    ymin, ymax = int(ccd_size[2]), int(ccd_size[3])
    corners_x = [xmin, xmin, xmax, xmax, (xmin + xmax) / 2.0]
    corners_y = [ymin, ymax, ymin, ymax, (ymin + ymax) / 2.0]
    c_ra, c_dec = w.all_pix2world(corners_x, corners_y, 0)

    ra0, dec0 = np.radians(c_ra[-1]), np.radians(c_dec[-1])
    sin_d0, cos_d0 = np.sin(dec0), np.cos(dec0)

    def _sep(ra_a, dec_a):
        return np.arccos(np.clip(
            sin_d0 * np.sin(dec_a)
            + cos_d0 * np.cos(dec_a) * np.cos(ra_a - ra0),
            -1.0,
            1.0,
        ))

    radius = max(
        _sep(np.radians(c_ra[idx]), np.radians(c_dec[idx]))
        for idx in range(4)
    )
    cos_thresh = np.cos(radius * (1.0 + margin_frac))

    if _trig is not None:
        ra_r, sin_dec, cos_dec = _trig
        cos_sep = sin_d0 * sin_dec + cos_d0 * cos_dec * np.cos(ra_r - ra0)
        return cos_sep > cos_thresh

    ra_r, dec_r = np.radians(ra), np.radians(dec)
    return _sep(ra_r, dec_r) < radius * (1.0 + margin_frac)


def make_post_process_in_memory(
    hdus, f_wcs_path, pos_params, ccd_size, *, cat_path="", w_log=None
):
    """Append ``N_EPOCH`` and per-exposure ``EPOCH_*`` HDUs to ``hdus``."""
    objects = next(h for h in hdus if h.name == "LDAC_OBJECTS")

    # One lock-free read of the whole header log: merge_headers wrote and
    # closed it in an earlier step, and keyed SqliteDict reads would take an
    # NFS lock per access.
    f_wcs = read_sqlitedict(f_wcs_path)
    # Tile-level logs from merge_headers carry a "TILE_ID" metadata entry
    # (inserted first); n_hdu must be derived from a real exposure entry,
    # otherwise it measures the tile ID string and truncates the CCD scan.
    exp_keys = [key for key in f_wcs if key != "TILE_ID"]
    if len(exp_keys) == 0:
        raise IOError(f"Could not read sql file '{f_wcs_path}'")
    n_hdu = len(f_wcs[exp_keys[0]])

    history = []
    for idx in hdus[1].data[0][0]:
        if re.split("HISTORY", idx)[0] == "":
            history.append(idx)

    exp_list = []
    pattern = r"([0-9]+)p?\.(.*)"
    for hist in history:
        m = re.search(pattern, hist)
        if m is None:
            raise ValueError(
                f"Could not parse exposure ID from HISTORY entry: '{hist}'"
            )
        exp_list.append(m.group(1))

    exp_list = list(dict.fromkeys(exp_list))

    obj_id = np.copy(objects.data["NUMBER"])

    ra = np.copy(objects.data[pos_params[0]])
    dec = np.copy(objects.data[pos_params[1]])
    ra_r = np.radians(ra)
    dec_r = np.radians(dec)
    trig = (ra_r, np.sin(dec_r), np.cos(dec_r))

    column = file_io.FITSCatalogue.fits_column
    epochs = []
    n_epoch = np.zeros(len(obj_id), dtype="int32")
    xlo, xhi = int(ccd_size[0]), int(ccd_size[1])
    ylo, yhi = int(ccd_size[2]), int(ccd_size[3])
    for idx, exp in enumerate(exp_list):
        if exp not in f_wcs:
            raise KeyError(
                f"Exposure {exp} used in image {cat_path} but not"
                + f" found in header file {f_wcs_path}. Make sure this"
                + " file is complete."
            )
        pos_tmp = np.full(len(obj_id), -1, dtype="int32")
        exp_ccds = f_wcs[exp]
        for idx_j in range(n_hdu):
            w = exp_ccds[idx_j]["WCS"]
            near = ccd_candidate_mask(w, ra, dec, ccd_size, _trig=trig)
            if not near.any():
                continue
            try:
                pix_near = w.all_world2pix(ra[near], dec[near], 0, quiet=True)
            except InvalidCoordinateError:
                if w_log is not None:
                    w_log.info(
                        f"WCS inversion diverged for {near.sum()} objects"
                        + f" near exposure {exp} HDU {idx_j};"
                        + " no epoch recorded for them"
                    )
                continue
            ind_near = (
                (pix_near[0] > xlo)
                & (pix_near[0] < xhi)
                & (pix_near[1] > ylo)
                & (pix_near[1] < yhi)
            )
            hits = np.flatnonzero(near)[ind_near]
            if len(hits):
                pos_tmp[hits] = idx_j
                n_epoch[hits] += 1
        epochs.append(fits.BinTableHDU.from_columns(
            [
                column("NUMBER", obj_id),
                column("EXP_NAME", np.full(len(obj_id), exp)),
                column("CCD_N", pos_tmp),
            ],
            name=f"EPOCH_{idx}",
        ))

    new = fits.BinTableHDU.from_columns(
        objects.data.columns + fits.ColDefs([column("N_EPOCH", n_epoch)]),
        header=objects.header, name="LDAC_OBJECTS",
    )
    return [new if h is objects else h for h in hdus] + epochs


def make_post_process(cat_path, f_wcs_path, pos_params, ccd_size, w_log=None):
    """Make Post Processing.

    This function will add one HDU for each epoch to the SExtractor catalogue.
    Note that this only works for tiles.

    @sc [decision:detection.epoch_membership_ccd_bounds,label:convention] epoch-bounds-strict-per-ccd
    An object is on a CCD when its inverse-projected pixel lies strictly inside
    CCD_SIZE (33, 2080, 1, 4612 committed), and each such CCD adds one to
    N_EPOCH. A WCS inversion that fails drops that one CCD's epoch for the
    objects near it, never the tile. CCD_N is the 0-based index that split_exp
    gives the CCD file and its header entry.

    @sc [decision:preparation.epoch_provenance_from_tile_history]

    The columns will be:

    - ``NUMBER``: same as SExtractor NUMBER
    - ``EXP_NAME``: name of the single exposure for this epoch
    - ``CCD_N``: extension where the object was detected

    @sc [decision:preparation.epoch_provenance_from_tile_history,label:invariant] duplicate-history-cards-count-once
    Repeated HISTORY cards for one exposure yield one EPOCH HDU and count once
    in N_EPOCH, as find_exposures' deduplicated list does.

    Parameters
    ----------
    cat_path: str
        Path to the outputed SExtractor catalog
    f_wcs_path: str
        Path to the log file containing WCS for all single exp CCDs
    pos_params: list
        World coordinates to use to match the objects.
    ccd_size: list
        CCD pixel bounds to inverse-project onto, ``[xmin, xmax, ymin, ymax]``
    w_log: logging.Logger, optional
        Pipeline logger

    Raises
    ------
    IOError
        If SQL file not found

    """
    with fits.open(cat_path) as hdul:
        hdus = [hdu.copy() for hdu in hdul]
    hdus = make_post_process_in_memory(
        hdus, f_wcs_path, pos_params, ccd_size, cat_path=cat_path, w_log=w_log,
    )
    fits.HDUList(hdus).writeto(cat_path, overwrite=True)


class SExtractorCaller:
    """The SExtractor Caller.

    This class constructs the command line to call SExtractor based on the
    input files and parameters.

    Parameters
    ----------
    path_input_files: list
        List with all the paths for the input files
    path_output_dir: str
        Path for the output directory
    number_string: str
        Pipeline internal file numbering
    path_dot_sex: str
        Path to the ``.sex`` config file
    path_dot_param: str
        Path to the ``.param`` config file
    path_dot_conv: str
        Path to the ``.conv`` kernel file
    use_weight: bool
        Specify if a weight is profided for the measurement
    use_flag: bool
        Specify if a flag is provided for the measurement
    use_psf: bool
        Specify if a psf is provided for the model
    use_detection_image: bool
        Specify if a detection image is provided
    use_detection_weight: bool
        Specify if a detection weight is provided
    use_zero_point: bool
        Specify whether or not to use a zero point from the input image
    use_backgroud: bool
        Specify whether or not to use a background value form the input image
    zero_point_key: str, optional
        Header key corresponding to the zero point
    background_key: str, optional
        Header key corresponding to the background value
    check_image: str, optional
        If provided, add SExtractor check image to the output
    output_prefix: str, optional
        If provided, add a prefix to the output file names

    """

    def __init__(
        self,
        path_input_files,
        path_output_dir,
        number_string,
        path_dot_sex,
        path_dot_param,
        path_dot_conv,
        use_weight,
        use_flag,
        use_psf,
        use_detection_image,
        use_detection_weight,
        use_zero_point,
        use_background,
        zero_point_key=None,
        background_key=None,
        check_image=None,
        output_prefix=None,
    ):

        self.cmd_line = ""
        self._cmd_line_extra = ""

        self._meas_img_path = path_input_files[0]
        self._all_input_path = path_input_files

        self._path_output_dir = path_output_dir
        self._num_str = number_string
        self.path_output_file = self.get_output_name(output_prefix)

        self._path_dot_sex = path_dot_sex
        self._path_dot_param = path_dot_param
        self._path_dot_conv = path_dot_conv

        self.set_input_files(
            use_weight,
            use_flag,
            use_psf,
            use_detection_image,
            use_detection_weight,
        )

        # Collect optional arguments for SExtractor
        self.get_zero_point(use_zero_point, zero_point_key)
        self.get_background(use_background, background_key)
        self.get_check_image(check_image)

    def get_output_name(self, output_prefix=None):
        """Get Output Names.

        Construct the output file path.

        Parameters
        ----------
        output_prefix: str, optional
            Prefix to add to the output name

        Returns
        -------
        str
            Full path of the output file

        """
        if isinstance(output_prefix, type(None)):
            self.prefix = ""
        else:
            if (output_prefix.lower() is not None) & (output_prefix != ""):
                self.prefix = output_prefix + "_"
            else:
                self.prefix = ""

        output_file_name = self.prefix + f"sexcat{self._num_str}.fits"
        output_file_path = f"{self._path_output_dir}/{output_file_name}"

        return output_file_path

    def set_input_files(
        self,
        use_weight,
        use_flag,
        use_psf,
        use_detect_img,
        use_detect_weight,
    ):
        """Set Input Files.

        Set up all of the input image files.

        Without a detection image, SExtractor runs in single-image mode on
        the measurement image: ``img -WEIGHT_IMAGE w``. With one, it runs in
        dual-image mode, ``det,img -WEIGHT_IMAGE det_w,w``. Dual-image mode
        with the same image twice is not equivalent to single-image mode: it
        changes the background and the photometry of a fifth of the objects of
        a UNIONS tile (#936).

        @sc [decision:detection.weight_map_usage,label:convention] weight-map-on-both-images
        With a weight file, the same map weights detection and measurement (a
        separate detection weight only when DETECTION_WEIGHT is set); without
        one, the command line forces ``-WEIGHT_TYPE None`` over the config's
        MAP_WEIGHT, which changes the detection set. Extra inputs are
        positional (image, weight, flag, psf, detection image, detection
        weight): a reordering that keeps the count mis-assigns files without
        raising.

        Parameters
        ----------
        use_weight: bool
            Specify if a weight is profided for the measurement
        use_flag: bool
            Specify if a flag is provided for the measurement
        use_psf: bool
            Specify if a psf is provided for the model
        use_detect_img: bool
            Specify if a detection image is provided
        use_detect_weight: bool
            Specify if a detection weight is provided

        Raises
        ------
        ValueError
            For invalid detection weight

        """
        extra = 1

        if use_weight:
            weight_image = self._all_input_path[extra]
            extra += 1

        if use_flag:
            self._cmd_line_extra += (
                " -FLAG_IMAGE " + f"{self._all_input_path[extra]}"
            )
            extra += 1

        if use_psf:
            self._cmd_line_extra += (
                " -PSF_NAME " + f"{self._all_input_path[extra]}"
            )
            extra += 1

        # Check for separate files for detection and measurement

        # First, consistency checks
        if use_detect_weight and not use_detect_img:
            raise ValueError(
                "DETECTION_WEIGHT cannot be True "
                + "if DETECTION_IMAGE is False"
            )
        if use_detect_weight and not use_weight:
            raise ValueError(
                "DETECTION_WEIGHT cannot be True " + "if WEIGHT_FILE is False"
            )

        # A separate detection image switches SExtractor to dual-image mode;
        # without one, the measurement image alone (single-image mode).
        if use_detect_img:
            self._image_arg = (
                f"{self._all_input_path[extra]},{self._meas_img_path}"
            )
            extra += 1
        else:
            self._image_arg = self._meas_img_path

        # In dual-image mode the detection image takes the detection weight
        # if given, else the measurement weight.
        if use_weight:
            weight_arg = weight_image
            if use_detect_img:
                if use_detect_weight:
                    detect_weight_path = self._all_input_path[extra]
                    extra += 1
                else:
                    detect_weight_path = weight_image
                weight_arg = f"{detect_weight_path},{weight_image}"
            self._cmd_line_extra += f" -WEIGHT_IMAGE {weight_arg}"
        else:
            self._cmd_line_extra += " -WEIGHT_TYPE None"

        if extra != len(self._all_input_path):
            raise ValueError(
                "Incoherence between input file number and keys "
                + f"related to extra files: 1 regular + {extra-1} extra "
                + "files not compatible with total file list "
                + f"length of {len(self._all_input_path)}"
            )

    def get_zero_point(self, use_zp, zp_key=None):
        """Get Zero Point.

        Use a zero point from an input image header.

        Parameters
        ----------
        use_zp: bool
            If ``True``, add the zero point to the command line
        zp_key: str
            Header key corresponding to the zero point

        @sc [decision:photometric_zeropoint]
        """
        if use_zp and not isinstance(zp_key, type(None)):
            zp_value = get_header_value(self._meas_img_path, zp_key)
            self._cmd_line_extra += f" -MAG_ZEROPOINT {zp_value}"

    def get_background(self, use_bkg, bkg_key=None):
        """Get Background.

        Use a background value from an input image header.

        Parameters
        ----------
        use_bkg: bool
            If ``True``, add the background value to the command line
        bkg_key: str
            Header key corresponding to the background value

        @sc [decision:detection.background_model]
        """
        if use_bkg and not isinstance(bkg_key, type(None)):
            bkg_value = get_header_value(self._meas_img_path, bkg_key)
            self._cmd_line_extra += (
                f" -BACK_TYPE MANUAL -BACK_VALUE {bkg_value}"
            )

    def get_check_image(self, check_image):
        """Get Check Image.

        Handle the check images if any are requested.

        Parameters
        ----------
        check_image: list
            List of SExtractor keys corresponding to check images

        """
        if (len(check_image) == 1) & (check_image[0] == ""):
            check_type = ["NONE"]
            check_name = ["none"]
            self.check_paths = {}
        else:
            check_type = []
            check_name = []
            for key in check_image:
                check_type.append(key.upper())
                check_name.append(
                    self._path_output_dir
                    + "/"
                    + self.prefix
                    + key.lower()
                    + self._num_str
                    + ".fits"
                )
            self.check_paths = dict(zip(check_type, check_name))

        self._cmd_line_extra += (
            f' -CHECKIMAGE_TYPE {",".join(check_type)} '
            + f'-CHECKIMAGE_NAME {",".join(check_name)}'
        )

    def make_command_line(self, exec_path):
        """Make Command Line.

        This method constructs the command line to run SExtractor.

        Parameters
        ----------
        exec_path: str
            Path to SExtractor executable

        Returns
        -------
        str
            Full command line to call SExtractor

        """
        # Base arguments for SExtractor
        command_line_base = (
            f"{exec_path} {self._image_arg} "
            + f"-c {self._path_dot_sex} "
            + f"-PARAMETERS_NAME {self._path_dot_param} "
            + f"-FILTER_NAME {self._path_dot_conv} "
            + f"-CATALOG_NAME {self.path_output_file}"
        )

        command_line = f"{command_line_base} {self._cmd_line_extra}"

        return command_line

    @staticmethod
    def parse_errors(stderr, stdout):
        """Parse Errors.

        This methoid moves errors from the standard output of SExtractor to
        the standard error.

        Parameters
        ----------
        stderr: str
            String containing the standard error contents
        stdout: str
            String containing the standard output content

        Returns
        -------
        tuple
            Updated standard output and error

        """
        check_error = re.findall("error", stdout.lower())
        check_error2 = re.findall("all done", stdout.lower())

        if check_error == []:
            stderr2 = ""
        else:
            stderr2 = stdout

        if check_error2 == []:
            stderr2 = stdout

        return stdout, stderr2
