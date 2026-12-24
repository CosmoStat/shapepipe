#!/usr/bin/env python3
"""Resolve a run config: config.yaml with SP_RUN_CONFIG merged on top, then
two tables of defaults filling whatever is still unset -- `input_types:`
entry for input_type, overridden by the `machines:` entry for
(machine, input_type). One definition shared by the Snakefile, bin/sp and
container.py.

Precedence, lowest first: config.yaml's top level < input_types[input_type]
< machines[machine][input_type] < the run config. config.yaml's top level
sits beneath both tables only because it sets none of the keys they carry;
tests/unit/test_run_config.py holds it to that.

CLI (used by bin/sp): run_config.py CONFIG_YAML RUN_CONFIG KEY[.SUBKEY]
prints the resolved value, or an empty line if unset. RUN_CONFIG may be "".
"""

import getpass
import os
import re
import sys

import yaml

PLACEHOLDER = "TBD"
# The tables themselves: read here, never defaults or $-expanded.
TABLES = ("input_types", "machines")
# `run` is required in its own right, not only through `$run` in the paths:
# it names the campaign's merged catalogues, so a run config whose paths
# never mention `$run` must still set it.
REQUIRED = ("run", "tile_list", "inputs.tiles", "inputs.exposures",
            "outputs.run_dir", "outputs.index_db")
# ngmix's BLEND_HANDLING values, which `blend_handling` takes. A copy, because
# the Snakefile validates it outside the container; tests/unit holds it equal
# to ngmix_package.ngmix.BLEND_HANDLINGS.
BLEND_HANDLINGS = ("noisefill", "uberseg", "uberseg_noisefill")
SHAPE_ESTIMATORS = ("metacal", "genshear", "both")
# ngmix_backend values that name an engine by its hardware.
NGMIX_BACKEND_ALIASES = {"gpu": "jax", "cpu": "numba"}
# psfex_reg_prior: the PSFs that PSFEx fits and psfex_reg_runner adjusts, and
# those fitted to the pixels without PSFEx, each with the same model without its
# colour term. tests/module/test_psfex_reg.py holds both to psfex_reg.py.
PSFEX_PRIORS = ("zero", "focal_plane", "fp_global", "static", "joint",
                "joint_stars", "jax_pixel")
PIXEL_PSF_PRIORS = {
    "rung2_nonaffine": "rung2_nonaffine",
    "stack5": "rung2_nonaffine",
    "jax_nonaffine": "jax_nonaffine",
    "jax_nonaffine_chromatic": "jax_nonaffine",
    "jax_nonaffine_shared_optics": "jax_nonaffine_shared_optics",
    "stack5_shared_optics": "jax_nonaffine_shared_optics",
}
COLOUR_PSF_PRIORS = tuple(
    p for p, plain in PIXEL_PSF_PRIORS.items() if p != plain)


def merge(base, over):
    """Recursive dict merge; `over` wins (as snakemake's update_config)."""
    out = dict(base)
    for key, value in over.items():
        if isinstance(value, dict) and isinstance(out.get(key), dict):
            out[key] = merge(out[key], value)
        else:
            out[key] = value
    return out


# $name or ${name}. The brace form is not decoration: `_` is a word character,
# so `$shear_$grid` parses its first name as `shear_` and silently fails to
# match a `shear` key. Anything adjacent to more word characters needs braces.
_VAR_RE = re.compile(r"\$\{(\w+)\}|\$(\w+)")


def _expand(value, variables):
    """Replace $name / ${name} for each set name in `variables`.

    Names come from every top-level scalar in the config plus `base_dir` from
    the machines: entry and `USER`, whoever runs, so a run config can name its own shorthands -- a long
    output root written once and reused, rather than repeated per path. An
    unknown name is left as-is, which is what makes the "unresolved" check
    below able to see it.
    """
    if isinstance(value, str):
        return _VAR_RE.sub(
            lambda m: str(variables.get(m.group(1) or m.group(2))
                          or m.group(0)),
            value,
        )
    if isinstance(value, dict):
        return {k: _expand(v, variables) for k, v in value.items()}
    if isinstance(value, list):
        return [_expand(v, variables) for v in value]
    return value


def apply_defaults(config):
    """Fill unset keys from the input_types: and machines: tables, in place.

    The machine is `machine:` when the run config states one, else SP_PROFILE
    (default nibi) -- the same value bin/sp picks the SLURM profile with.
    input_types[input_type] holds what follows from the kind of input alone
    (the PSF model, the tile detection); machines[machine][input_type] holds
    where things are on that machine, and wins where the two overlap.

    A key already in `config` wins; for dict values (`inputs`, `outputs`) the
    merge is per sub-key. Every resolved key then has `$name` / `${name}`
    expanded: `$base_dir` is machines[machine].base_dir, `$USER` whoever runs,
    and any top-level scalar is a variable too (`$run` is the top-level `run:`).

    Last, the switches that follow another key are filled where unset: native
    detection columns follow `tile_detection: sextractor`, per-image detection
    follows them where metacal alone measures shapes, Tractor photometry
    follows `tractor.band_dirs`, and photo-z `frostz.bundle`. `ngmix_backend`
    takes its engine's name (gpu is jax, cpu is numba). A tile's own detections
    follow a PSF fitted to its exposures (detection_defaults).
    """
    input_type = config.get("input_type", "data")
    machine = config.get("machine") or os.environ.get("SP_PROFILE", "nibi")
    entry = (config.get("machines") or {}).get(machine) or {}
    defaults = merge((config.get("input_types") or {}).get(input_type) or {},
                     entry.get(input_type) or {})
    # Resolve top-level scalar shorthands against each other before expanding
    # paths: re.sub does not rescan substitutions in one pass. Stop at a
    # fixpoint or ten passes; unresolved() catches remaining $ references,
    # including cycles.
    variables = {k: v for k, v in config.items()
                 if isinstance(v, (str, int, float))}
    variables["base_dir"] = entry.get("base_dir")
    variables["USER"] = getpass.getuser()
    for _ in range(10):
        resolved = {k: (_expand(v, variables) if isinstance(v, str) else v)
                    for k, v in variables.items()}
        if resolved == variables:
            break
        variables = resolved
    for key, default in defaults.items():
        if isinstance(default, dict):
            config[key] = merge(default, config.get(key) or {})
        else:
            config.setdefault(key, default)
    for key in config:
        if key not in TABLES:
            config[key] = _expand(config[key], variables)
    backend = config.get("ngmix_backend")
    if backend in NGMIX_BACKEND_ALIASES:
        config["ngmix_backend"] = NGMIX_BACKEND_ALIASES[backend]
    for key, value in (
            ("native_detection_cols",
             config.get("tile_detection") == "sextractor"),
            ("tractor_photometry", bool(get(config, "tractor.band_dirs"))),
            ("frostz_photoz", bool(get(config, "frostz.bundle")))):
        config.setdefault(key, value)
    config.setdefault(
        "per_image_detection",
        config["native_detection_cols"]
        and (config.get("shape_estimator") or "metacal") == "metacal")
    detection_defaults(config)
    return config


def detection_defaults(config):
    """Fill the unset detection keys, in place, each from the one before it, so
    that a run config can change or switch off one of them alone.

    Two kinds of run keep SExtractor's round filter: one with the simulations'
    known PSF, since the kernel is made from fitted PSF models, and one joined to
    the UNIONS catalogue, whose detections were made through that filter.
    """
    if (config.get("tile_detection") == "sextractor"
            and config.get("psf_model") == "psfex"):
        config.setdefault("detect_kernel", "coadd_psf_map")
    if config.get("detect_kernel") == "coadd_psf_map":
        config.setdefault("detect_thresh", 4.0)
        config.setdefault("detect_segmentation", "round")
        if (config["detect_segmentation"] == "round"
                and config.get("tile_detection") == "sextractor"):
            config.setdefault("counter_psf_filter", True)


def get(config, dotted):
    value = config
    for part in dotted.split("."):
        value = value.get(part) if isinstance(value, dict) else None
    return value


def _dollar_keys(value, prefix):
    """Dotted keys under `value` whose string still holds a `$`."""
    if isinstance(value, dict):
        return [k for key, sub in value.items()
                for k in _dollar_keys(sub, f"{prefix}.{key}")]
    if isinstance(value, list):
        return sorted({k for sub in value for k in _dollar_keys(sub, prefix)})
    return [prefix] if isinstance(value, str) and "$" in value else []


def unresolved(config):
    """REQUIRED keys that are unset, the placeholder, or hold an unexpanded
    $variable, then every other resolved value (recursively through
    inputs/outputs; the tables themselves excluded) that still holds one
    (e.g. `$run` with no `run:` set, or a misspelt name)."""
    missing = [k for k in REQUIRED
               if get(config, k) in (None, "", PLACEHOLDER)
               or "$" in str(get(config, k))]
    dollar = [k for key in config if key not in TABLES
              for k in _dollar_keys(config[key], key)]
    return missing + [k for k in dollar if k not in missing]


def catalogue_source(config):
    """`inputs.catalogues` and the retrieve mode its prefix implies.

    The source is a local directory (symlinked in) or a vos: URL (downloaded).
    Returns ("", "symlink") when unset or the placeholder; raises ValueError
    if `tile_detection: unions_catalogue` then has nothing to fetch.
    """
    source = get(config, "inputs.catalogues") or ""
    if source == PLACEHOLDER:
        source = ""
    if config.get("tile_detection") == "unions_catalogue" and not source:
        raise ValueError(
            "tile_detection=unions_catalogue needs `inputs.catalogues:` (a local "
            "directory or vos: URL holding the per-tile CFIS.<tile>.r.cat files).")
    return source, "vos" if source.startswith("vos:") else "symlink"


def fitted_psf_prior(config):
    """The `psfex_reg_prior` the exposures are fitted with, and why it is not
    the one the config names ("" when it is).

    A colour term corrects each star's PSF to one colour and each galaxy's from
    it. Where galaxies have no colours, correcting the stars alone would leave
    the galaxies' PSF at a colour that is not theirs, so the same model is
    fitted without the term.
    """
    prior = config.get("psfex_reg_prior") or "zero"
    if prior not in COLOUR_PSF_PRIORS:
        return prior, ""
    if config.get("input_type", "data") == "image_sims":
        why = "simulated stars and galaxies share one colour"
    elif config.get("bpz_dir") and config.get("bpz_table"):
        return prior, ""
    elif not config.get("frostz_photoz"):
        why = "galaxies have no colours without photo-z (frostz.bundle)"
    else:
        raw_bands = get(config, "tractor.bands")
        if raw_bands is not None and raw_bands != "":
            bands = (
                [str(b).strip() for b in raw_bands if str(b).strip()]
                if isinstance(raw_bands, (list, tuple))
                else [b.strip() for b in str(raw_bands).split(",") if b.strip()]
            )
            min_bands = int(get(config, "frostz.min_bands") or 2)
            if len(bands) < min_bands:
                why = (
                    f"frostz needs at least {min_bands} bands for galaxy colours "
                    f"(tractor.bands has {len(bands)}: {','.join(bands)})"
                )
                return PIXEL_PSF_PRIORS[prior], why
        return prior, ""
    return PIXEL_PSF_PRIORS[prior], why


def fetches_gaia(config):
    """Whether the run gets each tile's Gaia stars itself: its catalogue
    masks them, on real sky, and no `gaia_star_cat` holds them already."""
    return bool(config["native_detection_cols"]
                and config.get("input_type", "data") == "data"
                and not config.get("gaia_star_cat"))


def load(config_yaml, run_config=None):
    with open(config_yaml) as f:
        config = yaml.safe_load(f) or {}
    if run_config:
        with open(run_config) as f:
            config = merge(config, yaml.safe_load(f) or {})
    return apply_defaults(config)


if __name__ == "__main__":
    config_yaml, run_config, key = sys.argv[1:4]
    value = get(load(config_yaml, run_config or None), key)
    print("" if value is None else value)
