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
# the stars of Gaia over the whole survey, DR3's magnitudes and colours, DR4's binaries.
DUST_MAP = "sfd_ebv.fits"
PHOTOZ_WEIGHTS = "frostz_bundle-v4-own.npz"
GAIA_DR3 = "gaia_dr3_unions.h5"
GAIA_DR4 = "gaia_dr4_unions.h5"
# Bounds within which an object is on a simulated CCD (2048 x 4612 without
# overscan, 0-based, strict; config_tile_Ph.ini holds MegaCam's DATASEC for
# real data).
# @sc [decision:detection.epoch_membership_ccd_bounds]
IMAGE_SIMS_CCD_SIZE = "0,2047,0,4611"
# psfex_reg_prior: the PSFs fitted to the pixels, each with the same model without
# its colour term. tests/module/test_psfex_reg.py holds them to tael.pipeline.
PIXEL_PSF_PRIORS = {
    "rung2_nonaffine": "rung2_nonaffine",
    "stack5": "rung2_nonaffine",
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


def fill(mapping, key, value):
    """Give an unset key its value."""
    if mapping.get(key) is None:
        mapping[key] = value


def derive(config):
    """Fill, in place, the paths that follow from other keys. With photometry the bands'
    coadds are in `inputs.tiles`, where the joint fit finds Subaru's z and g too, on data;
    the files all tiles read are in `inputs.aux`, which simulations do not have."""
    inputs = config.setdefault("inputs", {})
    aux, data = inputs.get("aux"), config["input_type"] == "data"
    photometry = config.setdefault("photometry", {})
    if photometry.get("bands"):
        fill(photometry, "band_dirs", [inputs.get("tiles")])
        if aux:
            fill(photometry, "dust_map", f"{aux}/{DUST_MAP}")
        if aux and photometry["dust_map"]:
            fill(photometry, "photoz_weights", f"{aux}/{PHOTOZ_WEIGHTS}")
    for band in "zg":
        if data and photometry.get("bands"):
            fill(config, f"hsc_{band}_dir", inputs.get("tiles"))
        if config.get(f"hsc_{band}_dir") is None:
            config.pop(f"hsc_{band}_dir", None)
    if aux:
        fill(config, "gaia_star_cat", f"{aux}/{GAIA_DR3}")
        fill(config, "gaia_binary_cat", f"{aux}/{GAIA_DR4}")
        if fitted_psf_prior(config)[0] in COLOUR_PSF_PRIORS:
            if not config.get("gaia_colour_cat"):
                config["gaia_colour_cat"] = f"{aux}/{GAIA_DR3}"
            if config.get("psf_model") == "fitted":
                fill(photometry, "dust_map", f"{aux}/{DUST_MAP}")
    return config


def photoz_weights(config):
    """The photo-z weights of a run that makes photo-z, or None: they need photometry."""
    return (get(config, "photometry.bands") and get(config, "photometry.photoz_weights")) or None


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
    kind = get(config, "stream.kind") or "tiles"
    required = REQUIRED if kind == "tiles" else (
        "run", "machine", "stream.band", "stream.visit_list",
        "outputs.run_dir", "outputs.products_dir",
    )
    missing = [k for k in required
               if not get(config, k) or "$" in str(get(config, k))]
    dollar = [k for key in config for k in _dollar_keys(config[key], key)]
    return missing + [k for k in dollar if k not in missing]


def band_choices(config):
    """The band lists in which `sp stage` and `sp stream` may measure a tile, the
    preferred first: `photometry.bands: u,g,r,i,z/z2` takes z and z2 where the archive
    has both, else the one it has."""
    def some(band):
        names = [b.strip() for b in band.split("/")]
        return [",".join(c) for n in range(len(names), 0, -1)
                for c in itertools.combinations(names, n)]
    bands = get(config, "photometry.bands") or ""
    bands = bands.split(",") if isinstance(bands, str) else bands
    return [",".join(choice) for choice in itertools.product(*map(some, bands))]


def with_bands(config, bands):
    """The config of tiles measured in `bands`, one of its band_choices."""
    return {**config, "photometry": {**config["photometry"], "bands": bands}}


def parse_bands(spec):
    """Parse and validate a comma-separated band string or sequence against BANDS."""
    if not spec:
        return []
    raw = ([b.strip() for b in spec.split(",")] if isinstance(spec, str)
           else [str(b).strip() for b in spec])
    bands = [b for b in raw if b]
    unknown = [b for b in bands if b not in BANDS]
    if unknown:
        raise ValueError(f"photometry.bands: unknown {', '.join(unknown)}; "
                         f"expected some of {', '.join(BANDS)}.")
    return list(dict.fromkeys(bands))


def candidate_bands(config):
    """All unique bands named in `photometry.bands` (expanding `a/b` choices), in BANDS order."""
    raw = get(config, "photometry.bands") or ""
    parts = raw.split(",") if isinstance(raw, str) else list(raw)
    seen = set()
    for part in parts:
        for name in str(part).split("/"):
            b = name.strip()
            if not b:
                continue
            if b not in BANDS:
                raise ValueError(f"photometry.bands: unknown {b}; "
                                 f"expected some of {', '.join(BANDS)}.")
            seen.add(b)
    return [b for b in BANDS if b in seen]


def photometry_bands(config):
    """The bands `photometry.bands` lists, a comma-separated string or a list."""
    return parse_bands(get(config, "photometry.bands"))


def fetched_bands(config, bands=None):
    """The bands whose tiles `sp stage` puts in `inputs.tiles`: r and, unless
    `photometry.band_dirs` says the others are elsewhere, those measured."""
    here = get(config, "photometry.band_dirs") == [get(config, "inputs.tiles")]
    if not here:
        return ["r"]
    return parse_bands(bands) if bands is not None else photometry_bands(config)


def fitted_psf_prior(config):
    """The `psfex_reg_prior` the exposures are fitted with, and why it is not
    the one the config names ("" when it is).

    On data, PSF stars carry Gaia colours whatever bands are measured; galaxies
    with two or more bands take their own frostz colour, and galaxies without
    one take the five-band shear-sample mean at their r magnitude. A simulation
    keeps the colour term only when it supplies both star colours
    (`gaia_colour_cat`) and galaxy photo-z (`photometry.bands`, `photometry.photoz_weights`).

    @sc [decision:star_selection_psf.psf_chromaticity]
    """
    prior = config["psfex_reg_prior"]
    if prior not in COLOUR_PSF_PRIORS:
        return prior, ""
    if config.get("input_type", "data") == "image_sims":
        if (config.get("gaia_colour_cat") or "none") == "none":
            return PIXEL_PSF_PRIORS[prior], (
                "the simulated stars have no colours (gaia_colour_cat)"
            )
        if not photoz_weights(config):
            return PIXEL_PSF_PRIORS[prior], (
                "galaxies have no colours without photo-z "
                "(photometry.bands, photometry.photoz_weights)"
            )
    return prior, ""


def listed(defaults):
    """The keys a run config may set, as one tree: config.yaml's own and those of its
    input types and machines."""
    tree = {}
    for entry in (*defaults["input_types"].values(), *defaults["machines"].values()):
        tree = merge(tree, entry)
    return merge(tree, {k: v for k, v in defaults.items()
                        if k not in ("input_types", "machines")})


def on_node(run, keys):
    """A run config for one of its kinds of `nodes`: with the keys of that kind."""
    return merge({k: v for k, v in run.items() if k != "nodes"}, keys)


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
    tree = listed(defaults)
    unknown = unknown_keys(tree, {k: v for k, v in run.items() if k != "nodes"})
    for kind, keys in (run.get("nodes") or {}).items():
        unknown += unknown_keys(tree, keys or {}, f"nodes.{kind}.")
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
