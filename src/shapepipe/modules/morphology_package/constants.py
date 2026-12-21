"""MORPHOLOGY CONSTANTS.

Output schema, flag bits and model-selection thresholds.

"""

# Model labels in fitting order; the index is the row of the chi2 table.
MODELS: tuple[str, ...] = ("PSF", "REX", "EXP", "DEV", "SER")
# Free shape parameters of each model (position and flux are common to all).
N_SHAPE: tuple[int, ...] = (0, 1, 3, 3, 4)

# A more complex model must also lower chi2 by this fraction of the
# point-source detection chi2. Without it, PSF-model errors at the per-cent
# level turn every bright star into a galaxy and every bright galaxy into SER.
SYS_FRAC: float = 0.005

# Growth-curve flux fractions, and the radii columns they fill.
FLUX_FRACTIONS: tuple[float, ...] = (0.2, 0.5, 0.8, 0.9)

# MORPH_FLAGS bits.
FLAG_NOT_FITTED: int = 1
FLAG_NEIGHBOURS_DROPPED: int = 2
FLAG_SHAPE_BOUND: int = 4
FLAG_SERSIC_BOUND: int = 8
FLAG_GROWTH_CURVE: int = 16
FLAG_NOT_CONVERGED: int = 32

# Output columns: name -> dtype. Rows follow the detection catalogue.
SCHEMA: dict[str, str] = {
    "OBJECT_ID": "i8",
    "NUMBER": "i8",
    "MORPH_TYPE": "S3",
    "SERSIC_N": "f4",
    "SERSIC_N_ERR": "f4",
    "FRACDEV": "f4",
    "FRACDEV_ERR": "f4",
    "MORPH_RE_ARCSEC": "f4",
    "MORPH_BA": "f4",
    "MORPH_PA": "f4",
    "MORPH_DELTA_CHI2_DEV_EXP": "f4",
    "MORPH_DELTA_CHI2_PSF": "f4",
    "MORPH_RCHISQ": "f4",
    "MORPH_FLAGS": "i4",
    "FLUX_RADIUS_20": "f4",
    "FLUX_RADIUS_50": "f4",
    "FLUX_RADIUS_80": "f4",
    "FLUX_RADIUS_90": "f4",
    "CONC_82": "f4",
    "CONC_95": "f4",
    "MORPH_SPREAD_MODEL": "f4",
    "MORPH_SPREADERR_MODEL": "f4",
}
