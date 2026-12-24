"""One exposure, from its image to its PSF:

    exp_get_images -> exp_split -> exp_weightmask -> exp_psf -> exp_persist -> exp_maps
                   -> exp_gaia_stars -----------------^

exp_gaia_stars runs when the PSF fit needs Gaia's binaries or colours and no file in the
run config holds them. Several tiles of the block read an exposure; clean_exposure
deletes its images once they all have.
"""

# XFS, a compute node's file system, reserves space past the end of a file that
# grows and holds it long after the file is closed: more than half of what an
# exposure's files take. Cutting each at its own size gives that back.
RELEASE_RESERVED = (
    'find "$SP_RUN/output" -type f -exec truncate -s +0 {{}} +\n')

rule exp_get_images:
    output:
        manifest = f"{EXP_DIR}/manifests/exp_get_images.json"
    log:
        f"{EXP_DIR}/logs/exp_get_images.json"
    params:
        pre = lambda wc: unit_pre("exp_get_images", wc.exp,
                                  exp_name=EXP_NAME[wc.exp])
    threads: 1
    retries: 2
    resources:
        mem_mb = lambda wc, attempt: 4000 * attempt,
    shell:
        sp_shell("exp_get_images", "config_exp_Gie.ini")

# Split the multi-HDU exposure into single-CCD files (+ headers-*.npy, which the
# tiles' merge_headers reads).
rule exp_split:
    input:
        rules.exp_get_images.output.manifest
    output:
        manifest = f"{EXP_DIR}/manifests/exp_split.json"
    log:
        f"{EXP_DIR}/logs/exp_split.json"
    params:
        pre = lambda wc: unit_pre("exp_split", wc.exp)
    priority: 1
    # One exposure is one input set, split by one process: 12 CPU-s, 1.4 GB.
    threads: 1
    resources:
        mem_mb = lambda wc, attempt: 2000 * attempt,
    shell:
        sp_shell("exp_split", "config_exp_Sp.ini", post=RELEASE_RESERVED)

# Per-exposure weightmap & defect-mask generation via astroai/weightmask
# (default for real data). Setting `exposure_masking: survey` skips this stage
# and reads split_exp directly.
# @sc [decision:masking.pixel_mask_source]
if EXPOSURE_MASKING == "weightmask":

    rule exp_weightmask:
        input:
            rules.exp_split.output.manifest
        output:
            manifest = f"{EXP_DIR}/manifests/exp_weightmask.json"
        log:
            f"{EXP_DIR}/logs/exp_weightmask.json"
        params:
            pre = lambda wc: unit_pre("exp_weightmask", wc.exp),
        priority: 36
        # CPU-bound: one process per thread, 625 CPU-s per exposure, 4.8 GB
        # with four.
        threads: 4
        retries: 2
        resources:
            mem_mb = lambda wc, attempt: 6000 * attempt,
        shell:
            sp_shell("exp_weightmask", "config_exp_Wm.ini", post=RELEASE_RESERVED)


# detection -> mask_query -> setools -> star colours, per CCD, then one PSF fit to
# the pixels of all CCDs' stars -> psfex_interp at the held-out stars. For the
# fake PSF, this stage only detects. Failure policy lives in
# completeness.py's COMPLETENESS table.
# The Gaia DR3 stars around the exposure, one query of ESA's archive (~3 s,
# ~200 kB) or the file `sp stage` put in inputs.gaia: the binaries the PSF star
# selection rejects, and the colours of the PSF stars.
if FETCH_EXP_GAIA:

    rule exp_gaia_stars:
        input:
            # Read for where the exposure points, which a new copy does not change.
            ancient(rules.exp_get_images.output.manifest)
        output:
            stars = f"{EXP_DIR}/gaia_stars.npz"
        params:
            staged = lambda wc: f"{INPUTS.get('gaia') or ''}/gaia-{wc.exp}.npz",
            image = lambda wc: (f"{exp_dir(wc.exp)}/output/run_sp_exp_Gie/"
                                f"get_images_runner/output/image-{wc.exp}.fitsfz"),
        threads: 1
        retries: 3
        resources:
            mem_mb = 2000,
        shell:
            "if [ -f '{params.staged}' ]; then cp '{params.staged}' {output.stars}; else "
            f"python {SCRIPTS}/build_gaia_binaries.py --exposure '{{params.image}}'"
            " --include-stars --output {output.stars}; fi"


def _exp_psf_env(exp):
    env = {"NUMBA_CACHE_DIR": f"{RUN_DIR}/.numba-cache"}
    fetched_stars = f"{exp_dir(exp)}/gaia_stars.npz"
    if PSF_MODEL == "psfex":
        if PSF_GALAXIES_HELD_OUT:
            env["SP_PSF_GALAXIES_HELD_OUT"] = "True"
        env["SP_PSFEX_REG_PRIOR"] = PSFEX_REG_PRIOR
        # Read here for the stars' colours; gaia_colour_cat: none gives them none.
        if BPZ_DIR and not _gaia_colour_none:
            env["SP_BPZ_DIR"] = BPZ_DIR
        if GAIA_COLOUR_CAT:
            env["SP_GAIA_COLOUR_CAT"] = GAIA_COLOUR_CAT
        elif FETCH_EXP_GAIA and run_config.lacks_star_colours(config):
            env["SP_GAIA_COLOUR_CAT"] = fetched_stars
        if OWN_STAR_COLOUR_CAT:
            env["SP_OWN_STAR_COLOUR_CAT"] = OWN_STAR_COLOUR_CAT
        if PSF_STAR_SELECTION != "star_selection":
            env["SP_STAR_SELECTION"] = PSF_STAR_SELECTION
            env["SP_GAIA_BINARY_CAT"] = GAIA_BINARY_CAT or fetched_stars
        if STAR_TEST_RATIO != 20:
            env["SP_STAR_TRAIN_RATIO"] = str(STAR_TRAIN_RATIO)
            env["SP_STAR_TEST_RATIO"] = str(STAR_TEST_RATIO)
    if PSF_BACKEND:
        env["SP_PSF_BACKEND"] = PSF_BACKEND
    if EXPOSURE_MASKING == "weightmask":
        env["SP_EXP_MASK_SUBDIR"] = "run_sp_exp_Wm/weightmask_runner"
    if NGMIX_WEIGHT_SOURCE == "exposure_weight":
        env["SP_EXP_MAPS"] = "BACKGROUND"
    return env


_EXP_PSF_CONFIG = (
    "config_exp_jax_psf.ini" if PSF_MODEL == "psfex" else "config_exp_fake.ini"
)


rule exp_psf:
    input:
        (rules.exp_weightmask.output.manifest
         if EXPOSURE_MASKING == "weightmask"
         else rules.exp_split.output.manifest),
        [rules.exp_gaia_stars.output.stars] if FETCH_EXP_GAIA else []
    output:
        manifest = f"{EXP_DIR}/manifests/exp_psf.json"
    log:
        f"{EXP_DIR}/logs/exp_psf.json"
    params:
        pre = lambda wc: unit_pre("exp_psf", wc.exp, env=_exp_psf_env(wc.exp))
    priority: 16
    # Four threads feed the JAX server.
    threads: 4 if JAX_SERVER and PSF_MODEL == "psfex" and PSF_BACKEND != "cpu" else 2
    retries: 2
    resources:
        mem_mb = lambda wc, attempt: (12000 if PSF_MODEL == "psfex" else 8000) * attempt,
    shell:
        sp_shell("exp_psf", _EXP_PSF_CONFIG, post=RELEASE_RESERVED)


# --- what is kept ------------------------------------------------------------
# The PSF at the validation stars, and what `persist_exp` names besides, in one tar per
# exposure (persist_exp.py).
rule exp_persist:
    input:
        rules.exp_psf.output.manifest
    output:
        manifest = f"{PROD_EXP_DIR}/manifests/exp_persist.json"
    params:
        patterns    = " ".join(f"--pattern '{p}'" for p in PERSIST_EXP),
        exp_dir     = lambda wc: exp_dir(wc.exp),
        dest        = lambda wc: f"{prod_exp_dir(wc.exp)}/psf"
    priority: 12
    threads: 1
    retries: 2
    resources:
        mem_mb = 2000,
    shell:
        "set -euo pipefail\n"
        f"python {SCRIPTS}/persist_exp.py"
        " --exp-dir '{params.exp_dir}' --exp {wildcards.exp}"
        " --dest '{params.dest}' --manifest {output.manifest}"
        " {params.patterns}"


# --- the exposure's footprint and defects -----------------------------------
# The sky covered by the exposure's pointing, by its CCDs and by those with a valid PSF,
# with counts of flagged pixels: one HealSparse map (exp_maps.py). exp_persist's
# manifest names the CCDs with a valid PSF.
# @sc [decision:masking.defect_map_from_flags]
# @sc [decision:masking.nexp_map_valid_psf_ccds]
# @sc [decision:masking.pointing_square]
_EXP_MAPS_FLAG_ARG = (
    " --flag-dir '{params.exp_dir}/output/run_sp_exp_Wm/weightmask_runner/output'"
    if EXPOSURE_MASKING == "weightmask" else ""
)


rule exp_maps:
    input:
        persist = rules.exp_persist.output.manifest
    output:
        manifest = f"{PROD_EXP_DIR}/manifests/exp_maps.json",
        fragment = f"{PROD_EXP_DIR}/maps/maps-{{exp}}.hsp"
    params:
        exp_dir     = lambda wc: exp_dir(wc.exp)
    priority: 12
    threads: 1
    retries: 2
    resources:
        # 0.15 GB typical; 1.5 GB for a fully flagged CCD (9.4M pixels)
        mem_mb = 3000,
    shell:
        "set -euo pipefail\n"
        f"python {SCRIPTS}/exp_maps.py"
        f" --exp-dir '{{params.exp_dir}}'{_EXP_MAPS_FLAG_ARG} --exp {{wildcards.exp}}"
        " --persist-manifest '{input.persist}'"
        " --fragment '{output.fragment}' --manifest {output.manifest}"


# --- cleaning ---------------------------------------------------------------
# An exposure's files take 4 GB of the node's disk; its verdicts stay for the report.
rule clean_exposure:
    input:
        lambda wc: [exposure_read(t) for t in EXP_TILES[wc.exp]],
        lambda wc: [persisted(wc.exp), exp_map(wc.exp)] if PERSISTS_PSF else []
    output:
        touch(f"{EXP_DIR}/cleaned")
    params:
        exp_dir = lambda wc: exp_dir(wc.exp)
    priority: 12
    threads: 1
    shell:
        "rm -rf '{params.exp_dir}/output'"


# --- the run's star catalogue and exposure maps -------------------------------
rule star_cat_merge:
    input:
        [persisted(e) for e in PSF_EXPOSURES]
    output:
        STAR_CAT
    threads: 1
    resources:
        mem_mb = lambda wc, attempt: 2000 * attempt
    shell:
        f"python {SCRIPTS}/merge_star_cat.py --products-dir '{PRODUCTS_DIR}'"
        f" --index-db '{INDEX_DB}' --output {{output}} --campaign '{CAMPAIGN}'"
        f" --snapshot-json '{SNAPSHOT_JSON}'"


# npoint, ntaken, nexp and nflagged: how many exposures point at a place, have a CCD
# there, one with a valid PSF, and one flagged there.
# @sc [decision:masking.defect_map_from_flags]
# @sc [decision:masking.nexp_map_valid_psf_ccds]
rule exposure_maps:
    input:
        [exp_map(e) for e in PSF_EXPOSURES]
    output:
        **EXPOSURE_MAPS
    threads: 1
    resources:
        # The four maps take 5 MiB per coverage pixel, about 13 of them an exposure.
        mem_mb = lambda wc, attempt: attempt * (1000 + 70 * len(PSF_EXPOSURES))
    shell:
        f"python {SCRIPTS}/merge_exposure_maps.py --products-dir '{PRODUCTS_DIR}'"
        f" --index-db '{INDEX_DB}'"
        " --npoint {output.npoint} --ntaken {output.ntaken}"
        " --nexp {output.nexp} --nflagged {output.nflagged}"
