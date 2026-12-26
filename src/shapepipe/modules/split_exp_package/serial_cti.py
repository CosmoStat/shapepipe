"""SERIAL CHARGE TRANSFER INEFFICIENCY CORRECTION.

Undo MegaCam's serial-register charge transfer inefficiency (CTI) in place
before an exposure is split into per-CCD files.

During horizontal readout of each MegaCam CCD42-90 chip, the left half
(columns 32..1055) shifts toward the left amplifier at column 32 and the right
half (columns 1056..2079) shifts toward the right amplifier at column 2079.
Bulk silicon traps capture charge with per-transfer Shockley-Read-Hall capture
probability ``P_CAPTURE`` in proportion to the occupied electron-cloud volume
``(S / S_REF) ** BETA``, and release it exponentially with e-folding length
``TAU`` pixels into trailing pixels away from the amplifier. Each of the 80
amplifiers carries its own trap density ``RHO_BY_AMP[ccd][half]`` (ADU per
transfer at ``S_REF``), calibrated from the even-numbered exposures of UNIONS.

Inverse correction applies two iterations of Massey et al. (2010) fixed-point
deconvolution using an ``O(N)`` single-pass forward transfer operator over
log-spaced charge slices above the local sky floor. For integer ``int16``
chips, fractional pixel updates use deterministic unbiased stochastic rounding
so sub-ADU corrections on faint galaxies are preserved without quantization
dead-zones while keeping peak memory and disk footprint unchanged. Dead
(``<= 0``), saturated (``>= 32760``), and overscan pixels are untouched.

"""

import os

import numpy as np

# @sc [decision:preparation.serial_cti]
# Power-law charge-cloud volume exponent.
BETA = 0.4
# @sc [decision:preparation.serial_cti]
# Serial trap release e-folding length in pixels.
TAU = 1.2
# @sc [decision:preparation.serial_cti]
# Per-transfer Shockley-Read-Hall trap capture probability.
P_CAPTURE = 0.25
S_REF = 1000.0
S_MAX = 36000.0
N_PRESCAN = 32.0
N_SLICES = 10
# @sc [decision:preparation.serial_cti]
# Fixed-point Massey et al. (2010) inverse iterations.
N_ITER = 2

# Untrimmed MegaCam single-exposure CCD geometry (with 32-px overscan borders).
# Simulated exposures arrive trimmed to (4612, 2048) and are left untouched.
MEGACAM_SHAPE = (4644, 2112)
ACTIVE_ROWS = 4612
OVERSCAN_X = 32

# Values downstream weightmask recognizes as saturated or dead.
SATURATED = 32760
DEAD = 0

# Per-amplifier trap density rho_a [ADU / transfer at S_REF = 1000 ADU],
# indexed by (ccd, half) where half=0 is left (cols 32..1055) and half=1 is
# right (cols 1056..2079). Calibrated strictly on even-numbered exposures.
RHO_BY_AMP = (
    (0.06362, 0.13639),  # CCD 00
    (0.08079, 0.04000),  # CCD 01
    (0.03139, 0.06264),  # CCD 02
    (0.04768, 0.04690),  # CCD 03
    (0.05372, 0.11990),  # CCD 04
    (0.04363, 0.04022),  # CCD 05
    (0.05624, 0.08258),  # CCD 06
    (0.07549, 0.03156),  # CCD 07
    (0.19097, 0.04393),  # CCD 08
    (0.09972, 0.08865),  # CCD 09
    (0.12972, 0.06645),  # CCD 10
    (0.19349, 0.11836),  # CCD 11
    (0.05978, 0.06032),  # CCD 12
    (0.00412, 0.02405),  # CCD 13
    (0.15600, 0.22535),  # CCD 14
    (0.05013, 0.03048),  # CCD 15
    (0.05925, 0.04462),  # CCD 16
    (0.06613, 0.08636),  # CCD 17
    (0.13249, 0.04134),  # CCD 18
    (0.03044, 0.04529),  # CCD 19
    (0.07974, 0.05056),  # CCD 20
    (0.01915, 0.01603),  # CCD 21
    (0.00000, 0.00000),  # CCD 22
    (0.03403, 0.02585),  # CCD 23
    (0.03765, 0.07504),  # CCD 24
    (0.03282, 0.06775),  # CCD 25
    (0.04963, 0.05434),  # CCD 26
    (0.00972, 0.13075),  # CCD 27
    (0.03448, 0.02733),  # CCD 28
    (0.01843, 0.06511),  # CCD 29
    (0.00000, 0.06287),  # CCD 30
    (0.00000, 0.03659),  # CCD 31
    (0.02201, 0.00000),  # CCD 32
    (0.00000, 0.08187),  # CCD 33
    (0.06428, 0.05752),  # CCD 34
    (0.02598, 0.01867),  # CCD 35
    (0.00000, 0.08218),  # CCD 36
    (0.02024, 0.02968),  # CCD 37
    (0.01054, 0.05740),  # CCD 38
    (0.00468, 0.01524),  # CCD 39
)


# Module-level kernel definitions (zero closures so Numba disk cache keys stay
# process-independent across concurrent workers sharing NUMBA_CACHE_DIR).
def _make_slices(sky_lo, beta, s_max, s_ref, nk):
    lo = sky_lo if sky_lo > 20.0 else 20.0
    if lo >= s_max * 0.5:
        lo = 20.0
    s_edges = np.empty(nk + 1, dtype=np.float32)
    w_slices = np.empty(nk, dtype=np.float32)
    inv_span = np.empty(nk, dtype=np.float32)
    log_lo = np.log(lo)
    step = (np.log(s_max) - log_lo) / nk
    for k in range(nk + 1):
        s_edges[k] = np.float32(np.exp(log_lo + k * step))
    for k in range(nk):
        a = float(s_edges[k])
        b = float(s_edges[k + 1])
        w_slices[k] = np.float32((b / s_ref) ** beta - (a / s_ref) ** beta)
        inv_span[k] = np.float32(1.0 / (b - a))
    return s_edges, w_slices, inv_span


def _forward_row(
    row_in,
    row_out,
    sky_val,
    rho,
    p_cap,
    r,
    s_edges,
    w_slices,
    inv_span,
    n_pre,
):
    nx = row_in.shape[0]
    nk = w_slices.shape[0]
    one_m_r = np.float32(1.0) - r
    eq_fac = (p_cap * one_m_r) / (r + p_cap * one_m_r)
    occ = np.empty(nk, dtype=np.float32)
    k_active = 0
    for k in range(nk):
        fk = (sky_val - s_edges[k]) * inv_span[k]
        if fk <= np.float32(0.0):
            occ[k] = np.float32(0.0)
        else:
            if fk > np.float32(1.0):
                fk = np.float32(1.0)
            occ[k] = fk * eq_fac
            k_active = k

    for j in range(nx):
        s = row_in[j]
        if s < np.float32(0.0):
            s = np.float32(0.0)
        while k_active + 1 < nk and s > s_edges[k_active + 1]:
            k_active += 1
        dq = np.float32(0.0)
        new_k = 0
        for k in range(k_active + 1):
            ok = occ[k]
            lo = s_edges[k]
            if s > lo:
                fk = (s - lo) * inv_span[k]
                if fk > np.float32(1.0):
                    fk = np.float32(1.0)
                if fk > ok:
                    cap = p_cap * (fk - ok)
                    o_mid = ok + cap
                else:
                    cap = np.float32(0.0)
                    o_mid = ok
            else:
                cap = np.float32(0.0)
                o_mid = ok
            rel = o_mid * r
            o_next = o_mid - rel
            occ[k] = o_next
            dq += w_slices[k] * (rel - cap)
            if o_next > np.float32(1e-6):
                new_k = k
        k_active = new_k
        val = s + (np.float32(j) + n_pre) * rho * dq
        if val < np.float32(0.0):
            val = np.float32(0.0)
        row_out[j] = val


def _half_sky_rms(half_view, dead_val, sat_val):
    ny, nx = half_view.shape
    step_y = 7 if ny > 35 else 1
    step_x = 7 if nx > 35 else 1
    sample = half_view[::step_y, ::step_x].ravel()
    cnt = 0
    for i in range(sample.shape[0]):
        v = float(sample[i])
        if np.isfinite(v) and v > dead_val and v < sat_val:
            cnt += 1
    if cnt < 10:
        return np.float32(300.0), np.float32(15.0)
    buf = np.empty(cnt, dtype=np.float32)
    idx = 0
    for i in range(sample.shape[0]):
        v = float(sample[i])
        if np.isfinite(v) and v > dead_val and v < sat_val:
            buf[idx] = np.float32(v)
            idx += 1
    med = np.float32(np.median(buf))
    for i in range(cnt):
        buf[i] = abs(buf[i] - med)
    rms = np.float32(1.4826 * np.median(buf))
    if rms < np.float32(1.0):
        rms = np.float32(1.0)
    return med, rms


def _forward_half(
    half_in,
    rho_val,
    beta,
    tau,
    p_cap_val,
    s_max,
    s_ref,
    n_pre,
    nk,
    dead_val,
    sat_val,
):
    ny, nx = half_in.shape
    out = np.empty((ny, nx), dtype=np.float32)
    if rho_val <= 1e-6:
        for y in range(ny):
            for x in range(nx):
                out[y, x] = np.float32(half_in[y, x])
        return out
    sky_med, sky_rms = _half_sky_rms(half_in, dead_val, sat_val)
    s_edges, w_slices, inv_span = _make_slices(
        float(sky_med) - 4.0 * float(sky_rms), beta, s_max, s_ref, nk
    )
    r = np.float32(1.0 - np.exp(-1.0 / tau))
    rho = np.float32(rho_val)
    p_cap = np.float32(p_cap_val)
    n_pre32 = np.float32(n_pre)
    row_in = np.empty(nx, dtype=np.float32)
    row_out = np.empty(nx, dtype=np.float32)
    keep = np.empty(nx, dtype=np.uint8)
    sat_f = np.float32(sat_val)
    for y in range(ny):
        for x in range(nx):
            v = float(half_in[y, x])
            if not np.isfinite(v) or v <= dead_val or v >= sat_val:
                keep[x] = 1
                row_in[x] = (
                    sky_med
                    if (not np.isfinite(v) or v <= dead_val)
                    else sat_f
                )
            else:
                keep[x] = 0
                row_in[x] = np.float32(v)
        _forward_row(
            row_in,
            row_out,
            sky_med,
            rho,
            p_cap,
            r,
            s_edges,
            w_slices,
            inv_span,
            n_pre32,
        )
        for x in range(nx):
            out[y, x] = (
                np.float32(half_in[y, x]) if keep[x] == 1 else row_out[x]
            )
    return out


def _correct_half_int16(
    half_view,
    rho_val,
    beta,
    tau,
    p_cap_val,
    s_max,
    s_ref,
    n_pre,
    nk,
    n_iter,
    seed,
    dead_val,
    sat_val,
):
    if rho_val <= 1e-6:
        return
    ny, nx = half_view.shape
    sky_med, sky_rms = _half_sky_rms(half_view, dead_val, sat_val)
    s_edges, w_slices, inv_span = _make_slices(
        float(sky_med) - 4.0 * float(sky_rms), beta, s_max, s_ref, nk
    )
    r = np.float32(1.0 - np.exp(-1.0 / tau))
    rho = np.float32(rho_val)
    p_cap = np.float32(p_cap_val)
    n_pre32 = np.float32(n_pre)
    obs = np.empty(nx, dtype=np.float32)
    est = np.empty(nx, dtype=np.float32)
    fwd = np.empty(nx, dtype=np.float32)
    keep = np.empty(nx, dtype=np.uint8)
    sat_f = np.float32(sat_val)
    sat_m1 = np.float32(sat_val - 1.0)
    sat_i = int(sat_val)
    dead_i = int(dead_val)

    state = np.uint64(seed) ^ np.uint64(0x9E3779B97F4A7C15)
    if state == np.uint64(0):
        state = np.uint64(1)

    for y in range(ny):
        for x in range(nx):
            iv = half_view[y, x]
            if iv <= dead_i or iv >= sat_i:
                keep[x] = 1
                obs[x] = sky_med if iv <= dead_i else sat_f
            else:
                keep[x] = 0
                obs[x] = np.float32(iv)
            est[x] = obs[x]

        for _ in range(n_iter):
            _forward_row(
                est,
                fwd,
                sky_med,
                rho,
                p_cap,
                r,
                s_edges,
                w_slices,
                inv_span,
                n_pre32,
            )
            for x in range(nx):
                if keep[x] == 0:
                    val = est[x] + (obs[x] - fwd[x])
                    if val < np.float32(1.0):
                        val = np.float32(1.0)
                    elif val > sat_m1:
                        val = sat_m1
                    est[x] = val

        for x in range(nx):
            if keep[x] == 0:
                val = est[x]
                fl = np.floor(val)
                frac = val - fl
                if frac > np.float32(0.0):
                    state ^= state >> np.uint64(12)
                    state ^= state << np.uint64(25)
                    state ^= state >> np.uint64(27)
                    u = np.float32(
                        (
                            (state * np.uint64(2685821657736338717))
                            >> np.uint64(40)
                        )
                        * (1.0 / 16777216.0)
                    )
                    if u < frac:
                        fl += np.float32(1.0)
                iv_out = int(fl)
                if iv_out < 1:
                    iv_out = 1
                elif iv_out >= sat_i:
                    iv_out = sat_i - 1
                half_view[y, x] = np.int16(iv_out)


def _correct_half_float(
    half_view,
    rho_val,
    beta,
    tau,
    p_cap_val,
    s_max,
    s_ref,
    n_pre,
    nk,
    n_iter,
    dead_val,
    sat_val,
):
    if rho_val <= 1e-6:
        return
    ny, nx = half_view.shape
    sky_med, sky_rms = _half_sky_rms(half_view, dead_val, sat_val)
    s_edges, w_slices, inv_span = _make_slices(
        float(sky_med) - 4.0 * float(sky_rms), beta, s_max, s_ref, nk
    )
    r = np.float32(1.0 - np.exp(-1.0 / tau))
    rho = np.float32(rho_val)
    p_cap = np.float32(p_cap_val)
    n_pre32 = np.float32(n_pre)
    obs = np.empty(nx, dtype=np.float32)
    est = np.empty(nx, dtype=np.float32)
    fwd = np.empty(nx, dtype=np.float32)
    keep = np.empty(nx, dtype=np.uint8)
    sat_f = np.float32(sat_val)
    sat_m1 = np.float32(sat_val - 1.0)
    min_pos = np.float32(1e-6)

    for y in range(ny):
        for x in range(nx):
            v = float(half_view[y, x])
            if not np.isfinite(v) or v <= dead_val or v >= sat_val:
                keep[x] = 1
                obs[x] = (
                    sky_med
                    if (not np.isfinite(v) or v <= dead_val)
                    else sat_f
                )
            else:
                keep[x] = 0
                obs[x] = np.float32(v)
            est[x] = obs[x]

        for _ in range(n_iter):
            _forward_row(
                est,
                fwd,
                sky_med,
                rho,
                p_cap,
                r,
                s_edges,
                w_slices,
                inv_span,
                n_pre32,
            )
            for x in range(nx):
                if keep[x] == 0:
                    val = est[x] + (obs[x] - fwd[x])
                    if val < min_pos:
                        val = min_pos
                    elif val > sat_m1:
                        val = sat_m1
                    est[x] = val

        for x in range(nx):
            if keep[x] == 0:
                half_view[y, x] = est[x]


_KERNELS = None


def _get_kernels():
    """Compile and cache the module-level Numba serial-CTI kernels on first use."""
    global _KERNELS
    global _make_slices, _forward_row, _half_sky_rms
    global _forward_half, _correct_half_int16, _correct_half_float
    if _KERNELS is not None:
        return _KERNELS

    from numba import njit

    use_cache = bool(os.environ.get("NUMBA_CACHE_DIR"))
    _make_slices = njit(cache=use_cache)(_make_slices)
    _forward_row = njit(cache=use_cache)(_forward_row)
    _half_sky_rms = njit(cache=use_cache)(_half_sky_rms)
    _forward_half = njit(cache=use_cache)(_forward_half)
    _correct_half_int16 = njit(cache=use_cache)(_correct_half_int16)
    _correct_half_float = njit(cache=use_cache)(_correct_half_float)
    _KERNELS = (_forward_half, _correct_half_int16, _correct_half_float)
    return _KERNELS


def _half_seed(half_view, amp_idx):
    """Deterministic positive int64 seed derived from pixel content and amp index."""
    ny, nx = half_view.shape
    sy = max(1, ny // 16)
    sx = max(1, nx // 16)
    sub = np.asarray(half_view[::sy, ::sx], dtype=np.int64).ravel()
    acc = (amp_idx + 1) * 0x9E3779B97F4A7C15
    mask64 = 0xFFFFFFFFFFFFFFFF
    for val in sub[:64]:
        acc = (acc ^ ((int(val) & 0xFFFFFFFF) + 0x517CC1B727220A95)) & mask64
        acc = (acc * 0xBF58476D1CE4E5B9) & mask64
    seed = acc & 0x7FFFFFFFFFFFFFFF
    return seed if seed != 0 else 1


def forward_serial_cti_half(
    half_in,
    rho,
    *,
    beta=BETA,
    tau=TAU,
    p_capture=P_CAPTURE,
    n_prescan=N_PRESCAN,
    n_slices=N_SLICES,
):
    """Apply the forward serial CTI operator to one half-chip in readout order.

    Column index 0 is closest to the amplifier and charge trails toward larger
    column indices. Returns a ``float32`` copy.

    """
    forward_half, _, _ = _get_kernels()
    return forward_half(
        np.ascontiguousarray(half_in, dtype=np.float32),
        float(rho),
        float(beta),
        float(tau),
        float(p_capture),
        float(S_MAX),
        float(S_REF),
        float(n_prescan),
        int(n_slices),
        float(DEAD),
        float(SATURATED),
    )


def correct_serial_cti(
    chips,
    *,
    rho_by_amp=RHO_BY_AMP,
    beta=BETA,
    tau=TAU,
    p_capture=P_CAPTURE,
    n_prescan=N_PRESCAN,
    n_slices=N_SLICES,
    n_iter=N_ITER,
    overscan_x=OVERSCAN_X,
    active_rows=ACTIVE_ROWS,
):
    """Undo serial CTI on the chips of one MegaCam exposure, in place.

    When called with the default ``RHO_BY_AMP`` table, only full 40-chip
    untrimmed MegaCam exposures (shape ``(4644, 2112)``) are modified; trimmed
    simulated exposures ``(4612, 2048)`` and non-MegaCam mosaics are left
    untouched.

    Parameters
    ----------
    chips : list of numpy.ndarray
        The images of the exposure's chips, in HDU order.
    rho_by_amp : sequence of (float, float), optional
        Per-chip ``(left_rho, right_rho)`` trap densities at ``S_REF``.
    beta, tau, p_capture, n_prescan, n_slices, n_iter : numeric, optional
        Serial CTI model and fixed-point inversion parameters.
    overscan_x : int, optional
        Number of overscan columns on each side of a chip.
    active_rows : int or None, optional
        Number of active science rows starting at row 0 (``None`` uses all).

    Returns
    -------
    int
        Number of amplifiers corrected (0 if the exposure was skipped).

    """
    if len(chips) != len(rho_by_amp):
        return 0
    if rho_by_amp is RHO_BY_AMP and any(
        chip.shape != MEGACAM_SHAPE for chip in chips
    ):
        return 0

    _, correct_int16, correct_float = _get_kernels()
    n_corrected = 0
    for ccd, (chip, (rho_l, rho_r)) in enumerate(zip(chips, rho_by_amp)):
        ny, nx = chip.shape
        y_end = ny if active_rows is None else min(ny, active_rows)
        half_x = nx // 2
        if half_x <= overscan_x:
            continue
        views = (
            (chip[:y_end, overscan_x:half_x], float(rho_l), 2 * ccd),
            (
                chip[:y_end, nx - overscan_x - 1 : half_x - 1 : -1],
                float(rho_r),
                2 * ccd + 1,
            ),
        )
        for view, rho, amp_idx in views:
            if rho <= 1e-6:
                continue
            dt = view.dtype
            if dt == np.int16:
                correct_int16(
                    view,
                    rho,
                    float(beta),
                    float(tau),
                    float(p_capture),
                    float(S_MAX),
                    float(S_REF),
                    float(n_prescan),
                    int(n_slices),
                    int(n_iter),
                    _half_seed(view, amp_idx),
                    float(DEAD),
                    float(SATURATED),
                )
            elif dt.kind == "i" and dt.itemsize == 2:
                # Non-native signed 16-bit (e.g. uncompressed big-endian FITS >i2).
                buf = np.ascontiguousarray(view, dtype=np.int16)
                correct_int16(
                    buf,
                    rho,
                    float(beta),
                    float(tau),
                    float(p_capture),
                    float(S_MAX),
                    float(S_REF),
                    float(n_prescan),
                    int(n_slices),
                    int(n_iter),
                    _half_seed(buf, amp_idx),
                    float(DEAD),
                    float(SATURATED),
                )
                view[:] = buf
            elif dt.kind == "f" and dt.isnative:
                correct_float(
                    view,
                    rho,
                    float(beta),
                    float(tau),
                    float(p_capture),
                    float(S_MAX),
                    float(S_REF),
                    float(n_prescan),
                    int(n_slices),
                    int(n_iter),
                    float(DEAD),
                    float(SATURATED),
                )
            elif dt.kind == "f":
                # Non-native float (e.g. uncompressed big-endian FITS >f4).
                buf = np.ascontiguousarray(view, dtype=dt.newbyteorder("="))
                correct_float(
                    buf,
                    rho,
                    float(beta),
                    float(tau),
                    float(p_capture),
                    float(S_MAX),
                    float(S_REF),
                    float(n_prescan),
                    int(n_slices),
                    int(n_iter),
                    float(DEAD),
                    float(SATURATED),
                )
                view[:] = buf
            else:
                buf = view.astype(np.float32, copy=True)
                correct_float(
                    buf,
                    rho,
                    float(beta),
                    float(tau),
                    float(p_capture),
                    float(S_MAX),
                    float(S_REF),
                    float(n_prescan),
                    int(n_slices),
                    int(n_iter),
                    float(DEAD),
                    float(SATURATED),
                )
                view[:] = np.rint(buf).astype(dt)
            n_corrected += 1
    return n_corrected
