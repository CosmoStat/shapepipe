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

The inverse is the fixed-point iteration of Massey et al. (2010) around a
forward transfer that follows the traps through each row once, over log-spaced
slices of charge above the local sky floor. Results are rounded up or down at
random with the fraction as probability, from a seed fixed by the pixels, so
that shifts below one ADU on faint galaxies survive in ``int16``. Dead
(``<= 0``), saturated (``>= 32760``), and overscan pixels are untouched.

"""

import numpy as np
from numba import njit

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


@njit(cache=True)
def _sky(half):
    """Median and robust scatter of the unflagged pixels, on every 7th."""
    sample = half[::7, ::7].ravel()
    sample = sample[(sample > DEAD) & (sample < SATURATED)].astype(np.float32)
    if sample.size < 10:
        return np.float32(300.0), np.float32(15.0)
    sky = np.float32(np.median(sample))
    rms = np.float32(1.4826 * np.median(np.abs(sample - sky)))
    return sky, max(rms, np.float32(1.0))


@njit(cache=True)
def _slices(floor):
    """Log-spaced charge slices: edges, trap volume, and inverse width of each."""
    if floor < 20.0 or floor >= S_MAX * 0.5:
        floor = 20.0
    step = (np.log(S_MAX) - np.log(floor)) / N_SLICES
    edges = np.empty(N_SLICES + 1, dtype=np.float32)
    volume = np.empty(N_SLICES, dtype=np.float32)
    inv_width = np.empty(N_SLICES, dtype=np.float32)
    for k in range(N_SLICES + 1):
        edges[k] = np.float32(np.exp(np.log(floor) + k * step))
    for k in range(N_SLICES):
        lo, hi = float(edges[k]), float(edges[k + 1])
        volume[k] = np.float32((hi / S_REF) ** BETA - (lo / S_REF) ** BETA)
        inv_width[k] = np.float32(1.0 / (hi - lo))
    return edges, volume, inv_width


@njit(cache=True)
def _transfer_row(row_in, row_out, sky, rho, edges, volume, inv_width):
    """Read one row out through the traps; column 0 is next to the amplifier."""
    release = np.float32(1.0 - np.exp(-1.0 / TAU))
    capture = np.float32(P_CAPTURE)
    # Traps start in equilibrium with the sky.
    kept = capture * (np.float32(1.0) - release)
    equilibrium = kept / (release + kept)
    occ = np.empty(N_SLICES, dtype=np.float32)
    top = 0
    for k in range(N_SLICES):
        fill = min((sky - edges[k]) * inv_width[k], np.float32(1.0))
        occ[k] = max(fill, np.float32(0.0)) * equilibrium
        if fill > np.float32(0.0):
            top = k

    for j in range(row_in.shape[0]):
        s = max(row_in[j], np.float32(0.0))
        while top + 1 < N_SLICES and s > edges[top + 1]:
            top += 1
        dq = np.float32(0.0)
        # Slices above the last one holding charge need no visit.
        last = 0
        for k in range(top + 1):
            captured = np.float32(0.0)
            if s > edges[k]:
                fill = min((s - edges[k]) * inv_width[k], np.float32(1.0))
                if fill > occ[k]:
                    captured = capture * (fill - occ[k])
            held = occ[k] + captured
            released = held * release
            occ[k] = held - released
            dq += volume[k] * (released - captured)
            if occ[k] > np.float32(1e-6):
                last = k
        top = last
        row_out[j] = max(
            s + (np.float32(j) + np.float32(N_PRESCAN)) * rho * dq,
            np.float32(0.0),
        )


@njit(cache=True)
def _correct_half(half, rho, seed):
    """Invert serial CTI on one half chip in place, column 0 at the amplifier."""
    ny, nx = half.shape
    rho = np.float32(rho)
    sky, rms = _sky(half)
    edges, volume, inv_width = _slices(float(sky) - 4.0 * float(rms))
    obs = np.empty(nx, dtype=np.float32)
    est = np.empty(nx, dtype=np.float32)
    fwd = np.empty(nx, dtype=np.float32)
    # xorshift64*, for the rounding.
    state = np.uint64(seed) ^ np.uint64(0x9E3779B97F4A7C15)

    for y in range(ny):
        row = half[y]
        for x in range(nx):
            obs[x] = sky if row[x] <= DEAD else min(row[x], SATURATED)
        est[:] = obs
        for _ in range(N_ITER):
            _transfer_row(est, fwd, sky, rho, edges, volume, inv_width)
            for x in range(nx):
                if DEAD < row[x] < SATURATED:
                    est[x] = min(
                        max(est[x] + (obs[x] - fwd[x]), np.float32(1.0)),
                        np.float32(SATURATED - 1),
                    )
        for x in range(nx):
            if DEAD < row[x] < SATURATED:
                low = np.floor(est[x])
                frac = est[x] - low
                if frac > np.float32(0.0):
                    state ^= state >> np.uint64(12)
                    state ^= state << np.uint64(25)
                    state ^= state >> np.uint64(27)
                    draw = (
                        state * np.uint64(2685821657736338717)
                    ) >> np.uint64(40)
                    if np.float32(draw * (1.0 / 16777216.0)) < frac:
                        low += np.float32(1.0)
                row[x] = np.int16(low)


def _seed(half, amp):
    """Reproducible seed of a half chip, from some of its pixels."""
    ny, nx = half.shape
    acc = (amp + 1) * 0x9E3779B97F4A7C15
    mask64 = 0xFFFFFFFFFFFFFFFF
    for val in half[:: ny // 16, :: nx // 16].ravel()[:64]:
        acc = (acc ^ ((int(val) & 0xFFFFFFFF) + 0x517CC1B727220A95)) & mask64
        acc = (acc * 0xBF58476D1CE4E5B9) & mask64
    return acc & 0x7FFFFFFFFFFFFFFF


def correct_serial_cti(chips):
    """Undo serial CTI on the chips of one MegaCam exposure, in place.

    Exposures of another shape, such as simulated ones, which arrive trimmed,
    are left untouched.

    Parameters
    ----------
    chips : list of numpy.ndarray
        The ``int16`` images of the exposure's 40 chips, in HDU order.

    Returns
    -------
    int
        Number of amplifiers corrected (0 if the exposure was skipped).

    """
    if any(chip.shape != MEGACAM_SHAPE for chip in chips):
        return 0
    n_corrected = 0
    for ccd, (chip, rhos) in enumerate(zip(chips, RHO_BY_AMP)):
        if not chip.dtype.isnative or chip.dtype != np.int16:
            chip = np.ascontiguousarray(chip, dtype=np.int16)
            chips[ccd] = chip
        active = chip[:ACTIVE_ROWS, OVERSCAN_X:-OVERSCAN_X]
        middle = active.shape[1] // 2
        halves = active[:, :middle], active[:, :middle - 1:-1]
        for side, (half, rho) in enumerate(zip(halves, rhos)):
            if rho > 0:
                amp = 2 * ccd + side
                _correct_half(half, rho, _seed(half, amp))
                n_corrected += 1
    return n_corrected
