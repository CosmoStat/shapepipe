"""One exposure, from its image to its PSF:

    exp_get_images -> exp_split -> exp_weightmask -> exp_psf -> exp_persist -> exp_maps

Several tiles of the block read an exposure; clean_exposure deletes its images once they
all have.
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
        mem_mb = lambda wc, attempt: 1000 * attempt,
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
    # One exposure is one input set, split by one process: 16 CPU-s, 1.4 GB.
    # Bounded by io_split so concurrent writers stay below local /scratch
    # writeback throttling and release exposures to exp_weightmask immediately.
    threads: 1
    resources:
        mem_mb = lambda wc, attempt: 2000 * attempt,
        io_split = 1,
    shell:
        sp_shell("exp_split", "config_exp_Sp.ini", post=RELEASE_RESERVED)

# Per-exposure weightmap & defect-mask generation via astroai/weightmask
# (default for real data). Setting `exposure_masking: survey` skips this stage
# and reads split_exp directly.
# @sc [decision:masking.pixel_mask_source]
if EXPOSURE_MASKING == "weightmask":

    def _exp_weightmask_env():
        flats = INPUTS.get("flats") or ""
        return {"SP_INPUT_FLATS": flats} if flats else {}

    rule exp_weightmask:
        input:
            rules.exp_split.output.manifest
        output:
            manifest = f"{EXP_DIR}/manifests/exp_weightmask.json"
        log:
            f"{EXP_DIR}/logs/exp_weightmask.json"
        params:
            pre = lambda wc: unit_pre("exp_weightmask", wc.exp, env=_exp_weightmask_env()),
        priority: 36
        # CPU-bound: one process per thread, 625 CPU-s per exposure, 4.8 GB
        # with four.
        threads: 4
        retries: 2
        resources:
            mem_mb = lambda wc, attempt: 6000 * attempt,
        shell:
            sp_shell(
                "exp_weightmask", "config_exp_Wm.ini",
                post=RELEASE_RESERVED + (
                    'if [ $rc -eq 0 ]; then\n'
                    '  rm -f "$SP_RUN/output/run_sp_exp_Sp/split_exp_runner/output"/weight-*.fits'
                    ' "$SP_RUN/output/run_sp_exp_Sp/split_exp_runner/output"/flag-*.fits\n'
                    'fi\n'
                    if config["clean"] else ""
                ),
            )


# detection -> mask_query -> setools, per CCD, then one PSF fit to
# the pixels of all CCDs' stars -> psfex_interp at the held-out stars. For the
# fake PSF, this stage only detects. Failure policy lives in
# completeness.py's COMPLETENESS table.
def _exp_psf_env():
    env = {"NUMBA_CACHE_DIR": f"{RUN_DIR}/.numba-cache"}
    if PSF_MODEL == "fitted":
        if PSF_GALAXIES_HELD_OUT:
            env["SP_PSF_GALAXIES_HELD_OUT"] = "True"
        env["SP_PSFEX_REG_PRIOR"] = PSFEX_REG_PRIOR
        env["SP_JAX_CACHE_DIR"] = f"{RUN_DIR}/.jax-cache"
        if GAIA_COLOUR_CAT:
            env["SP_GAIA_COLOUR_CAT"] = GAIA_COLOUR_CAT
        env["SP_GAIA_BINARY_CAT"] = GAIA_BINARY_CAT
    if EXPOSURE_MASKING == "weightmask":
        env["SP_EXP_MASK_SUBDIR"] = "run_sp_exp_Wm/weightmask_runner"
    if NGMIX_WEIGHT_SOURCE == "exposure_weight":
        env["SP_EXP_MAPS"] = "BACKGROUND"
    return env


_EXP_PSF_CONFIG = (
    "config_exp_jax_psf.ini" if PSF_MODEL == "fitted" else "config_exp_fake.ini"
)
# Four threads feed the JAX server on GPU; two on CPU.
_EXP_PSF_THREADS = 4 if JAX_SERVER and PSF_MODEL == "fitted" else 2


rule exp_psf:
    input:
        (rules.exp_weightmask.output.manifest
         if EXPOSURE_MASKING == "weightmask"
         else rules.exp_split.output.manifest)
    output:
        manifest = f"{EXP_DIR}/manifests/exp_psf.json"
    log:
        f"{EXP_DIR}/logs/exp_psf.json"
    params:
        pre = lambda wc: unit_pre("exp_psf", wc.exp, env=_exp_psf_env())
    # 12/core (> exp_weightmask 9/core, < tile_ngmix 20/core) so each masked
    # exposure finishes PSF fitting right away and feeds tiles to Tractor/GPU
    # while remaining exposures mask concurrently.
    priority: 12 * _EXP_PSF_THREADS
    threads: _EXP_PSF_THREADS
    retries: 2
    resources:
        mem_mb = lambda wc, attempt: (6000 if PSF_MODEL == "fitted" else 4000) * attempt,
    shell:
        sp_shell(
            "exp_psf", _EXP_PSF_CONFIG,
            post=RELEASE_RESERVED + (
                'if [ $rc -eq 0 ]; then\n'
                '  rm -f "$SP_RUN/output/run_sp_exp_SxSePsf/detection_runner/output"/sexcat-*.fits'
                ' "$SP_RUN/output/run_sp_exp_SxSePsf/mask_query_runner/output"/sexcat_ext-*.fits\n'
                'fi\n'
                if config["clean"] else ""
            ),
        )


# --- what is kept ------------------------------------------------------------
# The PSF models and validation catalogues, in one tar per exposure (persist_exp.py).
rule exp_persist:
    input:
        rules.exp_psf.output.manifest
    output:
        manifest = f"{PROD_EXP_DIR}/manifests/exp_persist.json"
    params:
        exp_dir     = lambda wc: exp_dir(wc.exp),
        dest        = lambda wc: f"{prod_exp_dir(wc.exp)}/psf"
    priority: 80
    threads: 1
    retries: 2
    resources:
        mem_mb = 2000,
    shell:
        "set -euo pipefail\n"
        f"python {SCRIPTS}/persist_exp.py"
        " --exp-dir '{params.exp_dir}' --exp {wildcards.exp}"
        " --dest '{params.dest}' --manifest {output.manifest}\n"
        + (
            "rm -rf '{params.exp_dir}/output/run_sp_exp_SxSePsf/setools_runner/output'"
            " '{params.exp_dir}/output/run_sp_exp_SxSePsf/psfex_interp_runner/output'\n"
            if config["clean"] else ""
        )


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
    priority: 80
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
        lambda wc: [final_cat(t) for t in EXP_TILES[wc.exp]],
        lambda wc: [persisted(wc.exp), exp_map(wc.exp)] if PERSISTS_PSF else []
    output:
        touch(f"{EXP_DIR}/cleaned")
    params:
        exp_dir = lambda wc: exp_dir(wc.exp)
    priority: 80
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
        f" --index-db '{INDEX_DB}' --output {{output}}"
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
