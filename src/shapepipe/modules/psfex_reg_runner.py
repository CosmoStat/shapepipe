"""PSFEX REGULARIZATION RUNNER.

Fits one PSF model to the pixels of the stars of all of an exposure's CCDs
(:mod:`tael`), without PSFEx, and writes it as one
``.psf`` file a CCD, in PSFEx's format.
"""

import json
import os
import re
import tarfile
from collections.abc import Iterable

from shapepipe.modules.module_decorator import module_runner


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


def fit_psf(train_paths, reserve_paths, output_psf_dir, prior_mode, gaia_cat, backend):
    """Fit an exposure's PSF via :mod:`tael`, on the job's JAX server where it
    has one (``SP_JAX_SERVER``), and return the fit's summary.

    @sc [decision:star_selection_psf.psf_brighter_fatter]
    @sc [decision:star_selection_psf.psf_star_background]
    """
    server = os.environ.get("SP_JAX_SERVER", "")
    request = dict(
        train_paths=train_paths, reserve_paths=reserve_paths,
        out_psf_dir=output_psf_dir, prior_mode=prior_mode, gaia_cat=gaia_cat,
        backend=backend,
    )
    if server and backend != "cpu":
        from shapepipe.modules.jax_psf_package import gpu_server

        return gpu_server.submit_to_server(
            gpu_server._choose_socket(server), {"op": "psf", **request}
        )
    from tael.pipeline import run_standalone_rung2_exposure

    return run_standalone_rung2_exposure(**request)


@module_runner(
    version="1.0",
    input_module="setools_runner",
    file_pattern=["star_split_ratio_90", "star_split_ratio_10"],
    file_ext=[".fits", ".fits"],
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
    """Fit an exposure's PSF.

    ``PRIOR_MODE`` is the model (``psfex_reg_prior`` of ``workflow/config.yaml``) and
    ``OUTPUT_PSF_DIR`` where its ``.psf`` files go. A model with a colour term reads the
    stars' colours in ``GAIA_COLOUR_CAT``.

    Each CCD's WCS is then fitted again to Gaia's stars at the exposure's date
    (``wcs_refine``), in the headers that the tiles read, where ``SP_GAIA_BINARY_CAT``
    has proper motions.

    With ``SP_GIVEN_PSF_DIR`` set, no PSF is fitted: the exposure's models are
    taken from that directory, with the reserve-star verdicts they carry. An
    image into which galaxies were drawn with a known model is then measured
    with that same model.
    """
    def option(key, default=""):
        if not config.has_option(module_config_sec, key):
            return default
        return config.getexpanded(module_config_sec, key).strip()

    prior_mode = option("PRIOR_MODE")
    output_psf_dir = option("OUTPUT_PSF_DIR")
    summary_path = os.path.join(run_dirs["output"], "psfex_reg_summary.json")

    all_paths = _flatten_paths(input_file_list)
    train_paths, reserve_paths = split_star_paths(all_paths)
    given_dir = os.environ.get("SP_GIVEN_PSF_DIR")
    if not all_paths:
        # With ALLOW_NO_INPUT, an exposure none of whose CCDs has stars to fit: it
        # gets no PSF model, in the output directory the tiles look for models in.
        os.makedirs(output_psf_dir, exist_ok=True)
        summary = {"status": "no_valid_ccds", "prior_mode": prior_mode, "n_regularized": 0}
        w_log.info("Not enough stars: no CCD of the exposure has a star catalogue")
    elif given_dir:
        n = use_given_models(given_dir, train_paths[0], output_psf_dir)
        summary = {"given_psf_dir": given_dir, "n_models": n}
        w_log.info(f"psfex_reg_runner: {n} PSF models taken from {given_dir}")
    else:
        summary = fit_psf(
            train_paths, reserve_paths, output_psf_dir, prior_mode,
            option("GAIA_COLOUR_CAT"), option("BACKEND", "auto"),
        )
        w_log.info(f"psfex_reg_runner summary: {summary}")
        if "star_colour_source" in summary:
            w_log.info(
                f"PSF stars' colours from {summary['star_colour_source']} "
                f"({summary['n_chrom_valid']} stars with a colour)"
            )
        from shapepipe.utilities.wcs_refine import refine_exposure_headers

        # Positions as delivered stay where a PSF is given: the galaxies were drawn at them.
        exp_id = os.path.basename(all_paths[0]).split("-")[1]
        summary["wcs_refine"] = refine_exposure_headers(
            os.path.join(
                os.environ.get("SP_RUN", ""), "output", "run_sp_exp_Sp",
                "split_exp_runner", "output", f"headers-{exp_id}.npy",
            ),
            all_paths, os.environ.get("SP_GAIA_BINARY_CAT", ""), w_log=w_log,
        )
    with open(summary_path, "w") as out:
        out.write(json.dumps(summary, indent=2) + "\n")
    return None, None
