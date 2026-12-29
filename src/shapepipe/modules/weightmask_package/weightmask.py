"""WEIGHTMASK.

Generate per-CCD inverse-variance weight maps and defect flag masks for
single-exposure images using ``astroai/weightmask``.

"""

from __future__ import annotations

import contextlib
import hashlib
import io
import json
import os
import re
import uuid
import zipfile
import zlib
from pathlib import Path

import numpy as np
import yaml
from astropy.io import fits
from scipy.ndimage import binary_opening, label, uniform_filter
from weightmask import QUALITY_BITS
from weightmask import __version__ as WM_VERSION
from weightmask.bad import _median_at, detect_non_illuminated
from weightmask.config import clean_config_dict, resolve_config
from weightmask.contract import DEFAULT_ZERO_WEIGHT_BITS
from weightmask.process import process_image
from weightmask.variance import amplifier_sections, level_amplifiers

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

# @sc [decision:masking.pixel_mask_source]
# Master-flat local-median-ratio bad-pixel thresholds inside DATASEC on the
# amplifier-leveled flat. Pixels outside (FLAT_BAD_LOW, FLAT_BAD_HIGH) of their
# clean 15x15 local median catch unmasked dust fibers, scratches, silicon pits,
# missed bad columns, and biased horizontal rows without flagging smooth QE
# gradients, optical vignetting, or A/B amplifier seams. Morphological opening
# with a FLAT_SENTINEL_BOX square excludes >=5x5 constant <=FLAT_SENTINEL_FLOOR
# blocks baked into pre-2018B Elixir master flats over healthy DR6 science
# pixels while still catching narrow (<5 px) dead columns and pixels.
FLAT_BAD_LOW = 0.80
FLAT_BAD_HIGH = 1.25
FLAT_LOCAL_SIZE = 15
FLAT_SENTINEL_FLOOR = 1e-3
FLAT_SENTINEL_BOX = 5
_FLAT_BAD_CACHE_VERSION = 1

_CCD_SUFFIX_RE = re.compile(r"-(\d+)$")
_FLAT_RUN_RE = re.compile(r"(?:^|\.)(\d{2}[AB]M\d{2})\.", re.IGNORECASE)
_FLAT_VER_RE = re.compile(r"\.(\d+)\.fits(?:\.fz)?$", re.IGNORECASE)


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
# the YAML sets it. Keeping dynamic_objlim off prevents L.A.Cosmic from raising
# objlim with masked fraction on bright or crowded exposures, so compact cosmic
# rays stay masked while faint star cores remain clean in sharp seeing.
SHAPEPIPE_DEFAULTS = {
    "cosmic_ray": {"dynamic_objlim": False},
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
        overrides.setdefault("streak_masking", {})["enable"] = bool(
            streak_masking
        )

    return resolve_config(overrides)


def parse_flat_run_id(flat_name: str) -> str | None:
    """Extract the CADC MegaCam run token (e.g. ``'18Bm01'``) from ``FLAT``.

    Matches Elixir header values like ``'flat.R.MP9602.18BM01.fits'`` and
    CADC filenames like ``'18Bm01.flat.r3.40.03.fits.fz'``.
    """
    match = _FLAT_RUN_RE.search(str(flat_name))
    if match is None:
        return None
    tok = match.group(1)
    return f"{tok[:3].upper()}m{tok[4:]}"


def resolve_flat_path(
    flat_dir: str | Path,
    sci_header: fits.Header,
) -> Path:
    """Resolve the master flatfield MEF file for ``sci_header['FLAT']``.

    Checks an exact filename match (with or without ``.fz``) first, then falls
    back to matching CADC MegaCam run flats ``<run>.flat.r*.fits[.fz]``,
    preferring compressed ``.fits.fz`` and the highest version suffix.
    """
    flat_name = sci_header.get("FLAT")
    flat_str = str(flat_name).strip() if flat_name is not None else ""
    if not flat_str:
        raise KeyError(
            "FLAT_DIR was specified, but the science header has no "
            "'FLAT' keyword."
        )
    flat_root = Path(flat_dir)
    candidates = [flat_root / flat_str]
    if not flat_str.endswith(".fz"):
        candidates.append(flat_root / f"{flat_str}.fz")
    for path in candidates:
        if path.is_file():
            return path

    run_id = parse_flat_run_id(flat_str)
    if run_id is not None and flat_root.is_dir():
        matches = [
            p
            for p in flat_root.glob(f"{run_id}.flat.r*.fits*")
            if p.is_file()
            and not p.name.startswith(".")
            and (p.name.endswith(".fits.fz") or p.name.endswith(".fits"))
        ]
        if matches:

            def _sort_key(path: Path) -> tuple[int, int, str]:
                ver_m = _FLAT_VER_RE.search(path.name)
                ver = int(ver_m.group(1)) if ver_m else -1
                return (1 if path.name.endswith(".fz") else 0, ver, path.name)

            return max(matches, key=_sort_key)

    raise FileNotFoundError(
        f"Master flat '{flat_str}' not found in {flat_root}"
    )


def compute_flat_bad_mask(
    flat_data: np.ndarray,
    sci_header: fits.Header,
    *,
    low_thresh: float = FLAT_BAD_LOW,
    high_thresh: float = FLAT_BAD_HIGH,
    size: int = FLAT_LOCAL_SIZE,
    sentinel_floor: float = FLAT_SENTINEL_FLOOR,
    sentinel_box: int = FLAT_SENTINEL_BOX,
) -> np.ndarray:
    """Compute a clean local-median-ratio bad-pixel mask from one flat HDU.

    Restricts detection to the illuminated ``DATASEC`` rectangle, levels the
    two MegaCam amplifiers before local filtering, replaces invalid/sentinel
    pixels with the CCD median when evaluating the ``size x size`` local median
    so wide dead blocks do not trigger false flags on healthy neighbors, and
    excludes ``sentinel_box x sentinel_box`` or larger blocks of
    ``flat <= sentinel_floor`` (pre-2018B Elixir static-mask sentinels over
    healthy DR6 science pixels).
    """
    flat_arr = np.ascontiguousarray(flat_data, dtype=np.float32)
    shape = flat_arr.shape
    non_illum = detect_non_illuminated(shape, sci_header)
    datasec = ~non_illum
    ys, xs = np.nonzero(datasec)
    if ys.size == 0:
        return np.zeros(shape, dtype=bool)
    r0, r1 = int(ys.min()), int(ys.max()) + 1
    c0, c1 = int(xs.min()), int(xs.max()) + 1

    raw_invalid = (~np.isfinite(flat_arr)) | (flat_arr <= sentinel_floor)
    sections = amplifier_sections(sci_header, shape)
    if sections is not None:
        with contextlib.redirect_stdout(io.StringIO()):
            flat_lvl = level_amplifiers(
                flat_arr, sections, bad_mask=raw_invalid
            )
    else:
        flat_lvl = flat_arr

    raw_sub = flat_arr[r0:r1, c0:c1]
    sub = flat_lvl[r0:r1, c0:c1]
    finite_sentinel = np.isfinite(raw_sub) & (raw_sub <= sentinel_floor)
    if sentinel_box > 1 and np.any(finite_sentinel):
        sentinel_blocks = binary_opening(
            finite_sentinel,
            structure=np.ones((sentinel_box, sentinel_box), dtype=bool),
        )
    else:
        sentinel_blocks = np.zeros(sub.shape, dtype=bool)

    sub_inv = raw_invalid[r0:r1, c0:c1] | (~np.isfinite(sub))
    valid_vals = sub[~sub_inv]
    out = np.zeros(shape, dtype=bool)
    if valid_vals.size == 0:
        out[r0:r1, c0:c1] = sub_inv & ~sentinel_blocks
        return out
    ccd_med = float(np.median(valid_vals[::7]))
    if not (np.isfinite(ccd_med) and ccd_med > 0):
        out[r0:r1, c0:c1] = sub_inv & ~sentinel_blocks
        return out

    clean = np.where(sub_inv, np.asarray(ccd_med, dtype=np.float32), sub)
    sub_bad = sub_inv & ~sentinel_blocks

    # Fast exact bracketed local-median ratio: only pixels whose value or local
    # neighborhood can cross (low_thresh, high_thresh) evaluate the exact
    # median.
    lower, upper = 0.85 * ccd_med, 1.15 * ccd_med
    split = (size * size // 2 + 0.5) / (size * size)
    low_frac = uniform_filter((clean <= lower).astype(np.float32), size)
    high_frac = uniform_filter((clean < upper).astype(np.float32), size)
    bracketed = (low_frac < split) & (high_frac > split)
    margin = 1e-4
    clear = (
        bracketed
        & (sub > low_thresh * upper * (1.0 + margin))
        & (sub < high_thresh * lower * (1.0 - margin))
    )
    cand = (~clear) & (~sub_inv)
    pixels = np.nonzero(cand)
    if pixels[0].size > 0:
        meds = _median_at(clean, pixels, size)
        meds = np.where(meds > 0, meds, ccd_med)
        ratio = sub[pixels] / meds
        bad_sel = (ratio <= low_thresh) | (ratio >= high_thresh)
        sub_bad[pixels[0][bad_sel], pixels[1][bad_sel]] = True

    out[r0:r1, c0:c1] = sub_bad
    return out


def _flat_bad_cache_path(
    flat_path: Path,
    hdu_index: int,
    shape: tuple[int, int],
    sci_header: fits.Header,
    *,
    low_thresh: float = FLAT_BAD_LOW,
    high_thresh: float = FLAT_BAD_HIGH,
    size: int = FLAT_LOCAL_SIZE,
    sentinel_floor: float = FLAT_SENTINEL_FLOOR,
    sentinel_box: int = FLAT_SENTINEL_BOX,
) -> Path | None:
    """Return the packed-mask cache file path for one flat HDU, or None."""
    try:
        real_path = os.path.realpath(flat_path)
        stat = os.stat(real_path)
    except OSError:
        return None
    hdr_keys = (
        "DATASEC",
        "CCDSIZE",
        "DETSECA",
        "DETSECB",
        "DATASECA",
        "DATASECB",
        "AMPSECA",
        "AMPSECB",
        "DSECA",
        "DSECB",
    )
    hdr_sig = {k: str(sci_header.get(k, "")) for k in hdr_keys}
    payload = json.dumps(
        {
            "v": _FLAT_BAD_CACHE_VERSION,
            "path": real_path,
            "size": stat.st_size,
            "mtime_ns": stat.st_mtime_ns,
            "hdu": int(hdu_index),
            "shape": [int(shape[0]), int(shape[1])],
            "hdr": hdr_sig,
            "low": low_thresh,
            "high": high_thresh,
            "win": size,
            "floor": sentinel_floor,
            "sbox": sentinel_box,
        },
        sort_keys=True,
    )
    digest = hashlib.sha256(payload.encode()).hexdigest()[:32]
    return flat_path.parent / ".flat_bad_cache" / f"flatbad_{digest}.npz"


def resolve_flat_bad_mask(
    flat_dir: str | Path,
    sci_header: fits.Header,
    ccd_index: int,
    *,
    shape: tuple[int, int] | None = None,
    w_log=None,
) -> tuple[np.ndarray, Path]:
    """Return the cached clean bad-pixel mask for one master-flat HDU.

    When ``shape`` is supplied and a matching cache entry exists under
    ``<flat_dir>/.flat_bad_cache/``, the packed boolean mask is loaded directly
    without opening or decompressing the master-flat MEF file.
    """
    flat_path = resolve_flat_path(flat_dir, sci_header)
    hdu_index = ccd_index + 1

    cache_path = (
        _flat_bad_cache_path(flat_path, hdu_index, shape, sci_header)
        if shape is not None
        else None
    )
    if cache_path is not None and cache_path.is_file():
        try:
            with np.load(cache_path, allow_pickle=False) as cached:
                cached_shape = tuple(int(v) for v in cached["shape"])
                if cached_shape == shape:
                    bits = np.unpackbits(
                        cached["packed"], count=shape[0] * shape[1]
                    )
                    return bits.reshape(shape).astype(bool), flat_path
        except (
            OSError,
            ValueError,
            KeyError,
            EOFError,
            zipfile.BadZipFile,
            zlib.error,
        ):
            pass

    with fits.open(flat_path) as hdul:
        if hdu_index >= len(hdul):
            raise ValueError(
                f"Flat {flat_path} has {len(hdul)} HDUs; "
                f"cannot read HDU {hdu_index}."
            )
        flat_data = np.ascontiguousarray(
            hdul[hdu_index].data, dtype=np.float32
        )

    if shape is not None and flat_data.shape != shape:
        raise ValueError(
            f"Flat {flat_path} HDU {hdu_index} shape {flat_data.shape} "
            f"does not match science shape {shape}."
        )

    flat_bad_mask = compute_flat_bad_mask(flat_data, sci_header)

    if cache_path is None:
        cache_path = _flat_bad_cache_path(
            flat_path, hdu_index, flat_data.shape, sci_header
        )
    if cache_path is not None:
        tmp_path = cache_path.with_name(
            f".{cache_path.stem}.tmp.{os.getpid()}.{uuid.uuid4().hex[:8]}.npz"
        )
        try:
            cache_path.parent.mkdir(parents=True, exist_ok=True)
            np.savez_compressed(
                tmp_path,
                packed=np.packbits(flat_bad_mask.ravel()),
                shape=np.asarray(flat_bad_mask.shape, dtype=np.int32),
            )
            os.replace(tmp_path, cache_path)
        except OSError as exc:
            with contextlib.suppress(OSError):
                tmp_path.unlink()
            if w_log is not None:
                w_log.warning(
                    f"Could not cache flat bad-pixel mask at {cache_path}: "
                    f"{exc}"
                )

    return flat_bad_mask, flat_path


_MEF_BYTES_CACHE: dict[tuple[str, int, int], bytes] = {}
_MEF_CACHE_MAX_BYTES = 100_000_000


def _resolve_survey_mef_path(
    survey_mef_dir: str | Path, kind: str, exp_prefix: str
) -> Path:
    """Resolve delivered ``weight`` or ``flag`` MEF in ``survey_mef_dir``."""
    root = Path(survey_mef_dir)
    for ext in (".fitsfz", ".fits", ".fits.fz"):
        cand = root / f"{kind}{exp_prefix}{ext}"
        if cand.is_file():
            return cand
    raise FileNotFoundError(
        f"Survey {kind} MEF for '{exp_prefix}' not found in {root}"
    )


def _read_mef_hdu(
    mef_path: Path, hdu_index: int, *, as_int16: bool = False
) -> np.ndarray:
    """Read one CCD HDU from a single-exposure MEF.

    Small compressed MEFs (~15 MB) are buffered once per worker process so an
    SMP worker handling multiple CCDs avoids repeated network reads; large
    uncompressed MEFs open directly via memmap.
    """
    real_path = os.path.realpath(mef_path)
    st = os.stat(real_path)
    cache_key = (real_path, st.st_size, st.st_mtime_ns)
    raw = _MEF_BYTES_CACHE.get(cache_key)
    if raw is None and st.st_size <= _MEF_CACHE_MAX_BYTES:
        raw = Path(real_path).read_bytes()
        if len(_MEF_BYTES_CACHE) >= 2:
            _MEF_BYTES_CACHE.clear()
        _MEF_BYTES_CACHE[cache_key] = raw
    source = io.BytesIO(raw) if raw is not None else real_path
    with fits.open(source, memmap=(raw is None)) as hdul:
        if hdu_index >= len(hdul):
            raise ValueError(
                f"MEF {mef_path} has {len(hdul)} HDUs; "
                f"cannot read HDU {hdu_index}."
            )
        data = np.array(hdul[hdu_index].data, copy=True)
    if as_int16:
        data = data.astype(np.int16)
    return data


def _survey_badpix_mask_from_arrays(
    flag_arr: np.ndarray | None = None,
    weight_arr: np.ndarray | None = None,
    shape: tuple[int, int] | None = None,
) -> np.ndarray | None:
    """Build a boolean defect mask from delivered survey flag/weight arrays."""
    if flag_arr is None and weight_arr is None:
        return None

    bad = None
    compact_cr = False
    if flag_arr is not None:
        flag_arr = np.asarray(flag_arr)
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
    if weight_arr is not None:
        weight_arr = np.asarray(weight_arr)
        if shape is not None and weight_arr.shape != shape:
            raise ValueError(
                f"Survey weight shape {weight_arr.shape} does not match "
                f"science shape {shape}."
            )
        zero_w = ((~np.isfinite(weight_arr)) | (weight_arr <= 0)) & ~compact_cr
        bad = zero_w if bad is None else (bad | zero_w)
    return bad


def build_survey_badpix_mask_from_mef(
    survey_mef_dir: str | Path,
    file_number_string: str,
    shape: tuple[int, int] | None = None,
) -> np.ndarray:
    """Build the delivered survey defect mask directly from exposure MEFs."""
    ccd_index = parse_ccd_index(file_number_string)
    exp_prefix = file_number_string.rsplit("-", 1)[0]
    hdu_index = ccd_index + 1
    flag_mef = _resolve_survey_mef_path(survey_mef_dir, "flag", exp_prefix)
    weight_mef = _resolve_survey_mef_path(survey_mef_dir, "weight", exp_prefix)
    flag_arr = _read_mef_hdu(flag_mef, hdu_index, as_int16=True)
    weight_arr = _read_mef_hdu(weight_mef, hdu_index, as_int16=False)
    return _survey_badpix_mask_from_arrays(
        flag_arr=flag_arr, weight_arr=weight_arr, shape=shape
    )


def build_survey_badpix_mask(
    flag_path: str | Path | None = None,
    weight_path: str | Path | None = None,
    shape: tuple[int, int] | None = None,
) -> np.ndarray | None:
    """Build a boolean defect mask from delivered survey flag/weight splits.

    CFIS delivered survey flags and zero-weight pixels carry Elixir's static
    bad pixels, bad columns, and hot pixels. Passing their union into
    ``weightmask`` as ``badpix_mask`` preserves those defects beside
    master-flat bad-pixel flags while letting ``weightmask`` add histogram
    saturation, bleed trails, and cosmic-ray masking on top. Compact islands of
    the delivered cosmic-ray value ``SURVEY_CR_FLAG``, and the zero weight they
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
    flag_arr = fits.getdata(flag_path) if flag_path is not None else None
    weight_arr = fits.getdata(weight_path) if weight_path is not None else None
    return _survey_badpix_mask_from_arrays(
        flag_arr=flag_arr, weight_arr=weight_arr, shape=shape
    )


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
        Override ``streak_masking.enable``. Default is ``None`` (uses
        ``weightmask``'s packaged default, enabled).
    preserve_survey_mask : bool, optional
        If ``True`` (default), pass delivered survey defects
        ``(flag != 0) | (weight <= 0)``, less compact cosmic-ray islands (see
        :func:`build_survey_badpix_mask`), into ``weightmask`` as
        ``badpix_mask``.
    flat_dir : str, optional
        Optional directory containing master flat MEF files matching header
        ``FLAT``. Supplies flag-only bad pixels beside delivered flags;
        weights stay unit-flat ``F = 1`` regardless of ``flat_dir``.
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
        survey_mef_dir=None,
        config_path=None,
        streak_masking=None,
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
        self._survey_mef_dir = survey_mef_dir or None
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

        flat_bad_mask = None
        flat_path = None
        if self._flat_dir:
            ccd_index = parse_ccd_index(self._file_number_string)
            flat_bad_mask, flat_path = resolve_flat_bad_mask(
                self._flat_dir,
                sci_header,
                ccd_index,
                shape=sci_data.shape,
                w_log=self._w_log,
            )

        badpix_mask = None
        if self._preserve_survey_mask:
            if self._flag_path is not None or self._weight_path is not None:
                badpix_mask = build_survey_badpix_mask(
                    flag_path=self._flag_path,
                    weight_path=self._weight_path,
                    shape=sci_data.shape,
                )
            elif self._survey_mef_dir:
                badpix_mask = build_survey_badpix_mask_from_mef(
                    self._survey_mef_dir,
                    self._file_number_string,
                    shape=sci_data.shape,
                )

        # Master flats supply bad-pixel flags only; weights keep unit flat
        # because raw master-flat amplifier steps degrade empirical noise
        # tracking and amplifier-leveled flat weights do not improve scatter.
        stdout_buf = io.StringIO()
        with contextlib.redirect_stdout(stdout_buf):
            quality_mask, _ivar, weight_map, _conf, _sky, info = process_image(
                sci_data,
                dict(sci_header),
                None,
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
            bool(flat_bad_mask is not None),
            "master flatfield bad pixels flagged in BAD",
        )
        if flat_path is not None:
            out_header["WM_FLTF"] = (
                flat_path.resolve().name[:68],
                "master flatfield used for BAD",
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
