#!/usr/bin/env python3
"""Resolve a run config: workflow/config.yaml's own keys, then those it holds for the
run's `input_type`, then those of its `machine`, then the run config's, each over the
last, and what follows from them. One definition, for the Snakefile and the scripts.
"""

import getpass
import itertools
import re
import sys

import yaml

# `run` is required in its own right, not only through `$run` in the paths:
# it names the campaign's merged catalogues, so a run config whose paths
# never mention `$run` must still set it.
REQUIRED = ("run", "machine", "tile_list", "inputs.tiles", "inputs.exposures",
            "outputs.run_dir", "outputs.products_dir")
# tractor_package.constants.BANDS, copied because the Snakefile reads this file
# outside the container.
BANDS = ("u", "g", "r", "i", "z", "z2")
# Files of `inputs.aux`, which `sp stage` fetches: the dust map, the photo-z weights and
# the stars of Gaia DR4 over the whole survey.
DUST_MAP = "sfd_ebv.fits"
FROSTZ_BUNDLE = "frostz_bundle-v1-own.npz"
GAIA_DR4 = "gaia_dr4_unions.h5"
# psfex_reg_prior: the PSFs fitted to the pixels, each with the same model without
# its colour term. tests/module/test_psfex_reg.py holds them to psfex_reg.py.
PIXEL_PSF_PRIORS = {
    "rung2_nonaffine": "rung2_nonaffine",
    "stack5": "rung2_nonaffine",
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
    """Replace $name / ${name} by each name set in `variables`. An unknown name is left
    as it is, for `unresolved` to see."""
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


def expand(config):
    """The config with its $variables written out: any top-level scalar is one, such as
    `$run` and `$base_dir`, and `$USER` is whoever runs. So a run config can name its own
    shorthands, a long root written once."""
    variables = {k: v for k, v in config.items() if isinstance(v, (str, int, float))}
    variables["USER"] = getpass.getuser()
    # They may name one another, and re.sub does not rescan what it put in: repeat
    # until nothing changes. A cycle keeps its `$`, which `unresolved` reports.
    for _ in range(10):
        resolved = _expand(variables, variables)
        if resolved == variables:
            break
        variables = resolved
    return _expand(config, variables)


def derive(config):
    """Fill, in place, the paths that follow from other keys. With photometry the bands'
    coadds are in `inputs.tiles`, where the joint fit finds Subaru's z too, on data; the
    files all tiles read are in `inputs.aux`."""
    inputs = config["inputs"]
    aux, data = inputs.get("aux"), config["input_type"] == "data"
    tractor = config.setdefault("tractor", {})
    if tractor.get("bands"):
        tractor.setdefault("band_dirs", [inputs["tiles"]])
        if aux:
            tractor.setdefault("dust_map", f"{aux}/{DUST_MAP}")
            config.setdefault("frostz", {}).setdefault("bundle", f"{aux}/{FROSTZ_BUNDLE}")
        if data:
            config.setdefault("hsc_z_dir", inputs["tiles"])
    if not config["hsc_z_fit"]:
        config.pop("hsc_z_dir", None)
    if aux and config["psf_star_selection"] != "star_selection":
        config.setdefault("gaia_binary_cat", f"{aux}/{GAIA_DR4}")
    return config


def photoz_bundle(config):
    """The photo-z weights of a run that makes photo-z, or None: they need photometry."""
    return (get(config, "tractor.bands") and get(config, "frostz.bundle")) or None


def aperture_photometry(config):
    """Whether the run measures each row on its own five images."""
    return bool(config["aperture_photometry"] and photoz_bundle(config)
                and config["per_image_detection"])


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
    """The REQUIRED keys that are unset, then every key that holds a $variable nothing
    sets, such as `$run` without `run:`, or a misspelt name."""
    missing = [k for k in REQUIRED
               if not get(config, k) or "$" in str(get(config, k))]
    dollar = [k for key in config for k in _dollar_keys(config[key], key)]
    return missing + [k for k in dollar if k not in missing]


def band_choices(config):
    """The band lists in which `sp stage` and `sp stream` may measure a tile,
    the preferred first: `tractor.bands: u,g,r,i,z/z2` takes z2 where the
    archive has no z."""
    bands = get(config, "tractor.bands") or ""
    bands = bands.split(",") if isinstance(bands, str) else bands
    return [",".join(choice) for choice in itertools.product(
        *([b.strip() for b in band.split("/")] for band in bands))]


def with_bands(config, bands):
    """The config of tiles measured in `bands`, one of its band_choices."""
    return {**config, "tractor": {**config["tractor"], "bands": bands}}


def photometry_bands(config):
    """The bands `tractor.bands` lists, a comma-separated string or a list."""
    bands = get(config, "tractor.bands") or ""
    bands = [b.strip() for b in bands.split(",")] if isinstance(bands, str) else list(bands)
    unknown = [b for b in bands if b and b not in BANDS]
    if unknown:
        raise ValueError(f"tractor.bands: unknown {', '.join(unknown)}; "
                         f"expected some of {', '.join(BANDS)}.")
    return [b for b in bands if b]


def fetched_bands(config):
    """The bands whose tiles `sp stage` puts in `inputs.tiles`: r and, unless
    `tractor.band_dirs` says the others are elsewhere, those measured."""
    here = get(config, "tractor.band_dirs") == [get(config, "inputs.tiles")]
    return photometry_bands(config) if here else ["r"]


def fitted_psf_prior(config):
    """The `psfex_reg_prior` the exposures are fitted with, and why it is not
    the one the config names ("" when it is).

    A colour term corrects each star's PSF to one colour and each galaxy's from
    it. Where galaxies have no colours, correcting the stars alone would leave
    the galaxies' PSF at a colour that is not theirs, so the same model is
    fitted without the term. A simulation says that its stars have colours by
    naming them (`gaia_colour_cat`).

    @sc [decision:star_selection_psf.psf_chromaticity]
    """
    prior = config["psfex_reg_prior"]
    if prior not in COLOUR_PSF_PRIORS:
        return prior, ""
    if (config.get("input_type", "data") == "image_sims"
            and (config.get("gaia_colour_cat") or "none") == "none"):
        why = "the simulated stars have no colours (gaia_colour_cat)"
    elif config.get("bpz_dir") and config.get("bpz_table"):
        return prior, ""
    elif not photoz_bundle(config):
        why = "galaxies have no colours without photo-z (tractor.bands, frostz.bundle)"
    else:
        bands = photometry_bands(config)
        if len(bands) < 2:
            return PIXEL_PSF_PRIORS[prior], (
                "photo-z needs at least 2 bands for galaxy colours "
                f"(tractor.bands has {len(bands)}: {','.join(bands)})")
        return prior, ""
    return PIXEL_PSF_PRIORS[prior], why


def fetches_gaia(config):
    """Whether the run gets each tile's Gaia stars itself: its catalogue
    masks them, on real sky, and no `gaia_star_cat` holds them already."""
    return (config.get("input_type", "data") == "data"
            and not config.get("gaia_star_cat"))


def lacks_gaia_binaries(config):
    """Whether the PSF star selection vetoes Gaia's binaries and no
    `gaia_binary_cat` holds them."""
    return (config["psf_star_selection"] != "star_selection"
            and not config.get("gaia_binary_cat"))


def lacks_star_colours(config):
    """Whether the fitted PSF model has a colour term and no file named in the
    run config holds the stars' colours."""
    prior, _ = fitted_psf_prior(config)
    return (prior in COLOUR_PSF_PRIORS
            and not any(config.get(k) for k in
                        ("gaia_colour_cat", "own_star_colour_cat", "bpz_dir"))
            and not get(config, "inputs.star_colours"))


def fetches_exposure_gaia(config):
    """Whether the run gets the Gaia stars around each exposure itself: on real
    sky, where the PSF fit lacks them."""
    return (config.get("input_type", "data") == "data"
            and (config.get("psf_model") or "psfex") == "psfex"
            and (lacks_gaia_binaries(config) or lacks_star_colours(config)))


def listed(defaults):
    """The keys a run config may set, as one tree: config.yaml's own and those of its
    input types and machines."""
    tree = {}
    for entry in (*defaults["input_types"].values(), *defaults["machines"].values()):
        tree = merge(tree, entry)
    return merge(tree, {k: v for k, v in defaults.items()
                        if k not in ("input_types", "machines")})


def unknown_keys(tree, run, prefix=""):
    """The dotted keys of a run config that `tree` lacks."""
    unknown = []
    for key, value in run.items():
        if key not in tree:
            unknown.append(prefix + key)
        elif isinstance(value, dict) and isinstance(tree[key], dict):
            unknown += unknown_keys(tree[key], value, f"{prefix}{key}.")
    return unknown


def with_values(mapping):
    """`mapping` without the keys that have none."""
    out = {k: with_values(v) if isinstance(v, dict) else v for k, v in mapping.items()}
    return {k: v for k, v in out.items() if v is not None and v != {}}


def read(path):
    with open(path) as f:
        return yaml.safe_load(f) or {}


def load(config_yaml, run=None):
    """The resolved config of a run: a run config's path, its mapping, or nothing.

    The run config's own shorthands (top-level names it uses as $name) are written
    out where they are used, and gone from the result."""
    defaults = read(config_yaml)
    if not isinstance(run, dict):
        run = read(run) if run else {}
    used = {name for match in _VAR_RE.findall(str(run)) for name in match}
    unknown = unknown_keys(listed(defaults), run)
    if refused := [k for k in unknown if k not in used]:
        sys.exit(f"sp: the run config sets {', '.join(refused)}, which "
                 "workflow/config.yaml does not have. A setting that is gone has "
                 "one value now, in the rule or ini file that uses it.")
    kinds, machines = defaults.pop("input_types"), defaults.pop("machines")
    config = with_values(defaults)
    for layer in (kinds.get(run.get("input_type") or defaults["input_type"], {}),
                  machines.get(run.get("machine"), {}), run):
        config = merge(config, layer)
    config = derive(expand(config))
    return {k: v for k, v in config.items() if k not in unknown}
