"""PSFEX REGULARIZATION RUNNER.

Serial per-exposure module runner for Gram-matrix Ridge / focal-plane
regularization of PSFEx degree-2 models.
"""

import json
import math
import os
import re
import tarfile
from collections.abc import Iterable

from shapepipe.modules.module_decorator import module_runner
from shapepipe.modules.psfex_reg_package.psfex_reg import (
    JAX_NONAFFINE_MODES,
    JAX_RUNG1_MODES,
    regularize_exposure_psfs,
)


def _flatten_paths(items):
    """Recursively flatten ShapePipe's nested serial input_file_list / ndarrays."""
    out = []
    for item in items:
        if isinstance(item, (str, bytes, os.PathLike)):
            out.append(str(item))
        elif isinstance(item, Iterable):
            out.extend(_flatten_paths(item))
        else:
            out.append(str(item))
    return out


def split_star_paths(paths):
    """Star catalogues ``[training, reserve]`` among ``paths``, told apart by the
    percentage in ``star_split_ratio_<percent>-<number>.fits``."""
    split = [], []
    for path in paths:
        name = re.match(r"star_split_ratio_(\d+)-.*\.fits$", os.path.basename(path))
        if name:
            split[int(name.group(1)) < 50].append(path)
    return list(split)


def use_given_models(given_dir, star_path, output_psf_dir):
    """Unpack an exposure's ``.psf`` files from ``<given_dir>/<exposure>.tar``,
    a tar as ``exp_persist`` writes, into ``output_psf_dir``.

    ``star_path`` is any ``star_split_ratio_<percent>-<exposure>-<ccd>.fits``
    of the exposure. Returns the number of models.
    """
    exposure = os.path.basename(star_path).split("-")[1]
    os.makedirs(output_psf_dir, exist_ok=True)
    with tarfile.open(os.path.join(given_dir, f"{exposure}.tar")) as tar:
        models = [m for m in tar.getmembers() if m.name.endswith(".psf")]
        for model in models:
            path = os.path.join(output_psf_dir, os.path.basename(model.name))
            with open(path, "wb") as out:
                out.write(tar.extractfile(model).read())
    return len(models)


@module_runner(
    version="1.0",
    input_module="psfex_runner",
    file_pattern=["star_split_ratio_80", "psfex_cat"],
    file_ext=[".psf", ".cat"],
    depends=["numpy", "scipy", "astropy", "galsim"],
    run_method="serial",
)
def psfex_reg_runner(
    input_file_list,
    run_dirs,
    file_number_string,
    config,
    module_config_sec,
    w_log,
):
    """Regularize an exposure's PSFEx degree-2 `.psf` models in place.

    With ``SP_GIVEN_PSF_DIR`` set, no PSF is fitted: the exposure's models are
    taken from that directory, with the reserve-star verdicts they carry. An
    image into which galaxies were drawn with a known model is then measured
    with that same model. Only the options fitted without PSFEx
    (``JAX_NONAFFINE_MODES``) take given models; the others refuse the variable.
    """
    raw_lam = (
        config.getexpanded(module_config_sec, "LAMBDA_QUAD").strip()
        if config.has_option(module_config_sec, "LAMBDA_QUAD")
        else "0"
    )
    if raw_lam.lower() in ("inf", "infinity"):
        lambda_quad = math.inf
    else:
        lambda_quad = float(raw_lam)

    raw_lam_lin = (
        config.getexpanded(module_config_sec, "LAMBDA_LIN").strip()
        if config.has_option(module_config_sec, "LAMBDA_LIN")
        else "0"
    )
    lambda_lin = float(raw_lam_lin)

    prior_mode = (
        config.getexpanded(module_config_sec, "PRIOR_MODE").strip()
        if config.has_option(module_config_sec, "PRIOR_MODE")
        else "zero"
    )
    fp_degree = (
        int(config.getexpanded(module_config_sec, "FP_DEGREE").strip())
        if config.has_option(module_config_sec, "FP_DEGREE")
        else 1
    )
    static_template = (
        config.getexpanded(module_config_sec, "STATIC_TEMPLATE").strip()
        if config.has_option(module_config_sec, "STATIC_TEMPLATE")
        else ""
    ) or None
    star_thresh = (
        int(config.getexpanded(module_config_sec, "STAR_THRESH").strip())
        if config.has_option(module_config_sec, "STAR_THRESH")
        else 20
    )
    chi2_thresh = (
        config.getfloat(module_config_sec, "CHI2_THRESH")
        if config.has_option(module_config_sec, "CHI2_THRESH")
        else 10.0
    )
    star_split_half = (
        config.getexpanded(module_config_sec, "STAR_SPLIT_HALF").strip().upper()
        if config.has_option(module_config_sec, "STAR_SPLIT_HALF")
        else ""
    )
    bpz_dir = (
        config.getexpanded(module_config_sec, "BPZ_DIR").strip()
        if config.has_option(module_config_sec, "BPZ_DIR")
        else ""
    )
    gaia_cat = (
        config.getexpanded(module_config_sec, "GAIA_COLOUR_CAT").strip()
        if config.has_option(module_config_sec, "GAIA_COLOUR_CAT")
        else ""
    )
    own_star_cat = (
        config.getexpanded(module_config_sec, "OWN_STAR_COLOUR_CAT").strip()
        if config.has_option(module_config_sec, "OWN_STAR_COLOUR_CAT")
        else ""
    )
    output_psf_dir = (
        config.getexpanded(module_config_sec, "OUTPUT_PSF_DIR").strip()
        if config.has_option(module_config_sec, "OUTPUT_PSF_DIR")
        else ""
    ) or None
    star_colours_path = (
        config.getexpanded(module_config_sec, "STAR_COLOURS").strip()
        if config.has_option(module_config_sec, "STAR_COLOURS")
        else ""
    ) or None
    backend = (
        config.getexpanded(module_config_sec, "BACKEND").strip()
        if config.has_option(module_config_sec, "BACKEND")
        else "auto"
    ) or "auto"
    star_colours = None
    if star_colours_path:
        import numpy as np

        if star_colours_path.endswith(".npz"):
            star_colours = dict(np.load(star_colours_path, allow_pickle=False))
        else:
            import pandas as pd

            star_colours = pd.read_parquet(star_colours_path)
    static_ccd_map_path = (
        config.getexpanded(module_config_sec, "STATIC_CCD_MAP").strip()
        if config.has_option(module_config_sec, "STATIC_CCD_MAP")
        else ""
    )
    star_field_eps = (
        float(config.getexpanded(module_config_sec, "STAR_FIELD_EPS"))
        if config.has_option(module_config_sec, "STAR_FIELD_EPS")
        else 1.0
    )

    all_paths = _flatten_paths(input_file_list)
    psf_paths = [p for p in all_paths if p.endswith(".psf")]
    cat_paths = [p for p in all_paths if p.endswith(".cat")]
    star_paths = split_star_paths(all_paths)

    given_dir = os.environ.get("SP_GIVEN_PSF_DIR")
    if given_dir and prior_mode not in JAX_NONAFFINE_MODES:
        raise ValueError(
            f"SP_GIVEN_PSF_DIR is set, but PRIOR_MODE = {prior_mode} fits its own "
            f"PSF; given models need one of {sorted(JAX_NONAFFINE_MODES)}"
        )

    # With ALLOW_NO_INPUT, an exposure none of whose CCDs has stars to fit: it
    # gets no PSF model, in the output directory the tiles look for models in.
    if not all_paths:
        if output_psf_dir:
            os.makedirs(output_psf_dir, exist_ok=True)
        with open(os.path.join(run_dirs["output"], "psfex_reg_summary.json"), "w") as out:
            json.dump({"status": "no_valid_ccds", "prior_mode": prior_mode,
                       "n_regularized": 0}, out)
        w_log.info("Not enough stars: no CCD of the exposure has a star catalogue")
        return None, None

    if prior_mode in JAX_NONAFFINE_MODES:
        if not star_paths[0]:
            raise RuntimeError(
                f"psfex_reg_runner ({prior_mode}) expected training star catalogues, "
                f"got 0 from {len(all_paths)} paths"
            )
        if given_dir:
            n = use_given_models(given_dir, star_paths[0][0], output_psf_dir)
            summary_path = os.path.join(run_dirs["output"], "psfex_reg_summary.json")
            with open(summary_path, "w") as out:
                json.dump({"given_psf_dir": given_dir, "n_models": n}, out)
            w_log.info(f"psfex_reg_runner: {n} PSF models taken from {given_dir}")
            return None, None
    else:
        needs_psf_inputs = (
            lambda_quad > 0.0
            or lambda_lin > 0.0
            or prior_mode in ("joint", "joint_stars")
            or prior_mode in JAX_RUNG1_MODES
        )
        if needs_psf_inputs and (not psf_paths or not cat_paths):
            raise RuntimeError(
                f"psfex_reg_runner expected both .psf and .cat inputs, got "
                f"{len(psf_paths)} .psf and {len(cat_paths)} .cat from {len(all_paths)} paths"
            )
    summary_path = os.path.join(run_dirs["output"], "psfex_reg_summary.json")

    summary = regularize_exposure_psfs(
        psf_paths=psf_paths,
        cat_paths=cat_paths,
        lambda_quad=lambda_quad,
        lambda_lin=lambda_lin,
        prior_mode=prior_mode,
        fp_degree=fp_degree,
        static_template_path=static_template,
        star_thresh=star_thresh,
        chi2_thresh=chi2_thresh,
        output_summary_path=summary_path,
        star_paths=star_paths,
        star_split_half=star_split_half,
        output_psf_dir=output_psf_dir,
        bpz_dir=bpz_dir,
        gaia_cat=gaia_cat,
        own_star_cat=own_star_cat,
        star_colours=star_colours,
        star_field_eps=star_field_eps,
        static_ccd_map_path=static_ccd_map_path,
        backend=backend,
    )
    w_log.info(f"psfex_reg_runner summary: {summary}")
    if "star_colour_source" in summary:
        w_log.info(
            f"PSF stars' colours from {summary['star_colour_source']} "
            f"({summary['n_chrom_valid']} stars with a colour)"
        )
    return None, None
