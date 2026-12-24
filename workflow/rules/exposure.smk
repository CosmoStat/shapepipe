"""Exposure chain — per exposure, keyed by exp base id (dedup is structural).

    exp_get_images -> exp_split -> exp_psf -> exp_persist -> exp_maps
                   -> exp_gaia_stars ---^

exp_gaia_stars runs when the PSF fit needs Gaia's binaries or colours and no
file in the run config holds them.

Each in the exposure's own sharded work dir, chained by manifests; every config
reads fixed ``$SP_RUN/output/run_sp_exp_*`` INPUT_DIRs, so nothing resolves a
run log. There is no `prepare_exposures` aggregation target: these chains hang
off the compute DAG (`all` <- final_cat <- tile chain <- exposure manifests).

There is no mask-generation rule. ``exp_split`` splits the delivered instrument
flag image per CCD alongside image and weight; SExtractor reads it directly.
Sky-fixed masks are queried within the PSF and tile config chains, not fetched
or rasterized by a separate rule. See ``config/cfis/star_selection.setools``
for star-selection mask cuts and ``config/cfis/config_tile_Mc.ini`` for the
catalogue mask columns.

``exp_maps`` exports the pointing hull, all CCD DATASEC footprints,
validated-PSF coverage and instrument flag counts into a HealSparse fragment.
``exposure_maps`` sums these into four campaign maps; nothing in this
workflow reads them back.

NO temp() on exposure products: exposures overlap ~7-10 tiles each, so their
consumer set spans the campaign, not one invocation. ``clean_exposure`` uses
the accumulating index to reclaim them. A temp() would delete an exposure as
soon as this invocation's readers finished, causing destructive reruns of
neighbouring tiles when the tile list grows.

The exposure rules are ungrouped: exp_get_images is a separately retried
download, exp_split has no adjacent short compute rule to fuse with, and
exp_psf is a heavy job (16 GB, 4 h). Group resource composition is documented
in prepare.smk.

NUMBER_LIST ($SP_UNIT_NUM, see unit_num in the Snakefile) is set only for
exp_split, whose numbering scheme is the exposure id. The implementing config
is config_exp_Sp.ini; get_images and exp_psf use different numbering schemes.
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
                                  exp_name=exp_name(wc.exp)),
        script_hash = SCRIPT_HASH
    threads: 1
    retries: 2
    resources:
        mem_mb = lambda wc, attempt: 4000 * attempt,
        runtime = 60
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
        pre = lambda wc: unit_pre("exp_split", wc.exp),
        script_hash = SCRIPT_HASH
    # Priorities are scaled by threads (per-core density) because Snakemake's
    # MILP scheduler maximizes sum(priority) across started jobs. Exposure
    # densities stay below tile densities (20+) so ready tiles always go first.
    priority: 1
    # One exposure is one input set, split by one process: 12 CPU-s, 1.4 GB.
    threads: 1
    resources:
        mem_mb = lambda wc, attempt: 2000 * attempt,
        runtime = 120
    shell:
        sp_shell("exp_split", "config_exp_Sp.ini", post=RELEASE_RESERVED)

# Per-exposure weightmap & defect-mask generation via astroai/weightmask
# (default for real data). Setting `exposure_masking: survey` skips this stage
# and reads split_exp directly.
# @sc [decision:masking.pixel_mask_source]
if EXPOSURE_MASKING == "weightmask":

    def _weightmask_env():
        return {
            "SP_WEIGHTMASK_CONFIG": WEIGHTMASK_CONFIG,
            "SP_WEIGHTMASK_STREAKS": (
                "" if WEIGHTMASK_STREAKS is None
                else ("True" if WEIGHTMASK_STREAKS else "False")
            ),
            "SP_WEIGHTMASK_PRESERVE_SURVEY": (
                "True" if WEIGHTMASK_PRESERVE_SURVEY else "False"
            ),
            "SP_WEIGHTMASK_FLAT_DIR": WEIGHTMASK_FLAT_DIR,
        }

    rule exp_weightmask:
        input:
            rules.exp_split.output.manifest
        output:
            manifest = f"{EXP_DIR}/manifests/exp_weightmask.json"
        log:
            f"{EXP_DIR}/logs/exp_weightmask.json"
        params:
            pre = lambda wc: unit_pre("exp_weightmask", wc.exp,
                                      env=_weightmask_env()),
            script_hash = SCRIPT_HASH,
            wm_config_hash = (path_hash(WEIGHTMASK_CONFIG)
                              if WEIGHTMASK_CONFIG else "")
        priority: 36
        # CPU-bound: one process per thread, 625 CPU-s per exposure, 4.8 GB
        # with four.
        threads: 4
        retries: 2
        resources:
            mem_mb = lambda wc, attempt: 6000 * attempt,
            runtime = 60
        shell:
            sp_shell("exp_weightmask", "config_exp_Wm.ini", post=RELEASE_RESERVED)


# PSFEx: SExtractor -> mask_query -> setools -> PSFEx -> psfex_interp, per CCD.
# For the fake PSF, this stage runs SExtractor only. Failure policy lives in
# completeness.py's COMPLETENESS table.
#
# The MCCD branch reserves 2 cores: a measured ~85 min focal-plane fit for
# ~2500 stars uses one thread (8.3 GB), with only 1.75x speedup on 8 BLAS threads.
# The per-CCD stages run 2 wide without reserving 8 cores for the serial fit.
# MCCD campaigns are refused by Snakefile::refuse_unpersistable_psf.
STANDALONE_JAX_PSF = (PSF_MODEL == "psfex"
                      and PSFEX_REG_PRIOR in run_config.PIXEL_PSF_PRIORS)


# The Gaia DR3 stars around the exposure, one query of ESA's archive (~3 s,
# ~200 kB) or the file `sp stage` put in inputs.gaia: the binaries the PSF star
# selection rejects, and the colours of the PSF stars.
if FETCH_EXP_GAIA:

    # From the head process's node, as tile_gaia_stars.
    localrules: exp_gaia_stars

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
            script_hash = script_hash("build_gaia_binaries.py")
        threads: 1
        retries: 3
        resources:
            mem_mb = 2000,
            runtime = 30
        shell:
            "if [ -f '{params.staged}' ]; then cp '{params.staged}' {output.stars}; else "
            f"python {SCRIPTS}/build_gaia_binaries.py --exposure '{{params.image}}'"
            " --include-stars --output {output.stars}; fi"


def _exp_psf_env(exp):
    env = {}
    fetched_stars = f"{exp_dir(exp)}/gaia_stars.npz"
    if PSF_MODEL == "psfex":
        if PSFEX_CONFIG != "default_0p7.psfex":
            env["SP_PSFEX_CONFIG"] = PSFEX_CONFIG
        if not STAMP_PHASE:
            env["SP_STAMP_PHASE"] = "False"
        if PSF_GALAXIES_HELD_OUT:
            env["SP_PSF_GALAXIES_HELD_OUT"] = "True"
        _joint_prior = PSFEX_REG_PRIOR in (
            "joint",
            "joint_stars",
            "jax_pixel",
            *run_config.PIXEL_PSF_PRIORS,
        )
        if _joint_prior or PSFEX_REG_LAMBDA not in ("0", "0.0") or PSFEX_REG_LAMBDA_LIN not in ("0", "0.0"):
            if PSFEX_REG_LAMBDA not in ("0", "0.0"):
                env["SP_PSFEX_REG_LAMBDA"] = PSFEX_REG_LAMBDA
            if PSFEX_REG_LAMBDA_LIN not in ("0", "0.0"):
                env["SP_PSFEX_REG_LAMBDA_LIN"] = PSFEX_REG_LAMBDA_LIN
            if PSFEX_REG_PRIOR != "zero":
                env["SP_PSFEX_REG_PRIOR"] = PSFEX_REG_PRIOR
            if PSFEX_REG_FP_DEGREE != "1":
                env["SP_PSFEX_REG_FP_DEGREE"] = PSFEX_REG_FP_DEGREE
            if PSFEX_REG_STATIC_TEMPLATE:
                env["SP_PSFEX_REG_STATIC_TEMPLATE"] = PSFEX_REG_STATIC_TEMPLATE
            if PSF_STATIC_CCD_MAP:
                env["SP_PSF_STATIC_CCD_MAP"] = PSF_STATIC_CCD_MAP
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
        if float(PSF_RESERVE_REF_N) > 0:
            env["SP_PSF_RESERVE_REF_N"] = PSF_RESERVE_REF_N
    if PSF_STAR_SPLIT:
        env["SP_STAR_SPLIT_HALF"] = PSF_STAR_SPLIT
        env["SP_STAR_SPLIT_MODE"] = PSF_STAR_SPLIT_MODE
    if float(PSF_STAR_FIELD_EPS) != 1.0:
        env["SP_STAR_FIELD_EPS"] = PSF_STAR_FIELD_EPS
    if PSF_STAR_THRESH:
        env["SP_PSF_STAR_THRESH"] = PSF_STAR_THRESH
    if PSFEX_REG_STAR_THRESH:
        env["SP_PSFEX_REG_STAR_THRESH"] = PSFEX_REG_STAR_THRESH
    if PSF_BACKEND:
        env["SP_PSF_BACKEND"] = PSF_BACKEND
    if PSF_REUSE_PREP and PSF_MODEL == "psfex":
        if STANDALONE_JAX_PSF:
            env["SP_EXP_PSF_MODULES"] = (
                "setools_runner, star_colour_runner, "
                "psfex_reg_runner, psfex_interp_runner"
            )
        else:
            env["SP_EXP_PSF_MODULES"] = (
                "setools_runner, star_colour_runner, psfex_runner, "
                "psfex_reg_runner, psfex_interp_runner"
            )
        env["SP_ALLOW_EXISTING_RUN_DIR"] = "1"
    if EXPOSURE_MASKING == "weightmask":
        env["SP_EXP_MASK_SUBDIR"] = "run_sp_exp_Wm/weightmask_runner"
    if NGMIX_WEIGHT_SOURCE == "exposure_weight" and SHAPE_ESTIMATOR == "metacal":
        env["SP_EXP_SX_CHECKIMAGE"] = "BACKGROUND"
    return env or None


_EXP_PSF_CONFIG = (
    "config_exp_jax_psf.ini" if STANDALONE_JAX_PSF else f"config_exp_{PSF_MODEL}.ini"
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
        pre = lambda wc: unit_pre("exp_psf", wc.exp, env=_exp_psf_env(wc.exp)),
        script_hash = SCRIPT_HASH
    priority: 16
    threads: 2 if PSF_MODEL == "mccd" else 8
    retries: 2
    benchmark:
        # Keep the memory-sizing benchmark outside manifests/, which
        # clean_exposure deletes wholesale.
        f"{EXP_DIR}/exp_psf.benchmark.tsv"
    resources:
        mem_mb = lambda wc, attempt: 16000 * attempt,
        runtime = 240
    shell:
        sp_shell("exp_psf", _EXP_PSF_CONFIG, post=RELEASE_RESERVED)


# --- persistence -----------------------------------------------------------
# Packs PSF products into a tar on the persistent root; see persist_exp.py for
# retention, provenance and byte-stable manifest semantics. This is a localrule
# (Snakefile): seconds of packing do not warrant ~20k SLURM submissions at DR6.
# The keep list is a params rerun trigger, so an edit re-packs without refitting.
rule exp_persist:
    input:
        rules.exp_psf.output.manifest
    output:
        manifest = f"{PROD_EXP_DIR}/manifests/exp_persist.json"
    # No `log:`: the script's only failure modes are "nothing matched" and a
    # name collision, both of which it reports on stderr and neither of which
    # has a per-CCD verdict worth a completeness record.
    params:
        # Optional products only; persist_exp.py always packs psf_validation.
        patterns    = " ".join(f"--pattern '{p}'" for p in PERSIST_EXP),
        exp_dir     = lambda wc: exp_dir(wc.exp),
        dest        = lambda wc: f"{prod_exp_dir(wc.exp)}/psf",
        script_hash = PERSIST_HASH
    priority: 12
    threads: 1
    retries: 2
    resources:
        mem_mb = 2000,
        runtime = 10
    shell:
        "set -euo pipefail\n"
        f"python {SCRIPTS}/persist_exp.py"
        " --exp-dir '{params.exp_dir}' --exp {wildcards.exp}"
        " --dest '{params.dest}' --manifest {output.manifest}"
        " {params.patterns}"


# --- the exposure's footprint and defects -----------------------------------
# One HealSparse fragment per exposure on the persistent root: the sky pixels
# covered by its pointing hull, all CCDs, and validated CCDs, with flag counts
# (workflow/scripts/exp_maps.py). It reads the split images' headers and flag
# splits from the live scratch store. Reclaimed fragments have no producer;
# missing ones require deliberate raw-MEF backfill outside the DAG.
# clean_exposure and the campaign merge both require the actual fragment.
# exp_persist's manifest names the valid-PSF CCDs.
# @sc [decision:masking.defect_map_from_flags]
# @sc [decision:masking.nexp_map_valid_psf_ccds]
# @sc [decision:masking.pointing_square]
_EXP_MAPS_FLAG_ARG = (
    " --flag-dir '{params.exp_dir}/output/run_sp_exp_Wm/weightmask_runner/output'"
    if EXPOSURE_MASKING == "weightmask" else ""
)


rule exp_maps:
    input:
        persist = lambda wc: prod_exp_manifest(wc.exp, "exp_persist")
    output:
        manifest = f"{PROD_EXP_DIR}/manifests/exp_maps.json",
        fragment = f"{PROD_EXP_DIR}/maps/maps-{{exp}}.hsp"
    params:
        exp_dir     = lambda wc: exp_dir(wc.exp),
        script_hash = EXP_MAPS_HASH
    wildcard_constraints:
        exp = exp_maps_live_pattern()
    priority: 12
    threads: 1
    retries: 2
    resources:
        # 0.15 GB typical; 1.5 GB for a fully flagged CCD (9.4M pixels)
        mem_mb = 3000,
        runtime = 20
    shell:
        "set -euo pipefail\n"
        f"python {SCRIPTS}/exp_maps.py"
        f" --exp-dir '{{params.exp_dir}}'{_EXP_MAPS_FLAG_ARG} --exp {{wildcards.exp}}"
        " --persist-manifest '{input.persist}'"
        " --fragment '{output.fragment}' --manifest {output.manifest}"


# --- reclamation -----------------------------------------------------------
# Reclaims exposure stores after their in-scope consumers finish reading them:
# after tile_vignets, or after final_cat under per_image_detection
# (exposure_read in the Snakefile). Deletion and consumer-set
# staleness are documented in clean_exposure.py; tile.smk owns reclaimed-edge
# handling. Inputs here are not ancient: rebuilt vignets must reschedule clean.
# This is a localrule (Snakefile), serialized under local-cores.
rule clean_exposure:
    input:
        # In-scope consumers only; clean_targets checks out-of-scope ones
        # at parse time. Declaring them here would pull finished tiles back
        # into the DAG. See workflow/CONTRACTS:
        # clean-exposure-waits-on-persist-iff-psf.
        lambda wc: [exposure_read(t)
                    for t in clean_consumers(wc.exp) if t in READY_SET],
        # Preserve-before-delete ordering, gated by PERSISTS_PSF. durable_edge
        # (Snakefile) uses the manifest for a live store and the durable product
        # for a reclaimed store; the custody contract above governs this edge.
        lambda wc: (durable_edge(wc.exp, "exp_persist", prod_exp_tar(wc.exp))
                    if PERSISTS_PSF else []),
        # Reclaimed maps are required leaves, never rasterization jobs.
        lambda wc: ([exp_maps_edge(wc.exp)]
                    if PERSISTS_PSF else [])
    output:
        tombstone = f"{EXP_DIR}/cleaned.json"
    params:
        consumers   = lambda wc: ",".join(clean_consumers(wc.exp)),
        script_hash = CLEAN_HASH
    priority: 12
    threads: 1
    resources:
        mem_mb = 2000,
        runtime = 30
    shell:
        f"python {SCRIPTS}/clean_exposure.py"
        " --exp-dir $(dirname {output.tombstone}) --exp {wildcards.exp}"
        " --tombstone {output.tombstone} --consumers '{params.consumers}'"


# --- the campaign's star catalogue ------------------------------------------
# One compute job per campaign writes <products_dir>/full_starcat_<run>.hdf5,
# the rho/tau statistics input. merge_star_cat.py owns the reconciled format
# and tar reading; star_cat_inputs/targets (Snakefile) select durable inputs
# and suppress the job when none remain. sp_validation reads this format once
# CosmoStat/sp_validation#340 lands; until then it opens the flat FITS catalogue.
#
# Input paths are DAG edges, not shell arguments: ~20k paths exceed Linux's
# 128 KiB limit for one argv entry. The script derives the same exposure set
# from the tile list and index; params.inputs fingerprints that set for reruns.
# See star_cat_inputs (Snakefile) for the matching-set constraint.
rule star_cat_merge:
    input:
        lambda wc: star_cat_inputs()
    output:
        star_cat = full_starcat()
    params:
        products_dir = str(PRODUCTS_DIR),
        tile_list    = str(config["tile_list"]),
        index_db     = str(INDEX_DB),
        campaign     = CAMPAIGN,
        snapshot     = str(SNAPSHOT_JSON),
        inputs       = unit_fingerprint(star_cat_exposures()),
        script_hash  = MERGE_STAR_HASH
    threads: 1
    resources:
        # Memory scales with the largest exposure, held one at a time;
        # Snakefile's sizing block owns the measurements. Retry scaling allows
        # for real catalogues exceeding the measured synthetic footprint.
        mem_mb = lambda wc, attempt: capped_mem(attempt * (
            STAR_MEM_BASE_MB
            + STAR_MEM_FACTOR * star_cat_max_bytes() // 1_000_000),
            "star_cat_merge"),
        # Runtime scales with total member bytes: ~2 min/GB measured, doubled,
        # plus a floor for opening the per-CCD members.
        runtime = lambda wc, attempt: attempt * (
            30 + 4 * star_cat_bytes() // 1_000_000_000)
    shell:
        "set -euo pipefail\n"
        f"python {SCRIPTS}/merge_star_cat.py"
        " --products-dir '{params.products_dir}'"
        " --tile-list '{params.tile_list}' --index-db '{params.index_db}'"
        " --output {output.star_cat}"
        " --campaign '{params.campaign}'"
        " --snapshot-json '{params.snapshot}'"


# --- the campaign's exposure maps -------------------------------------------
# ONE job per campaign: every fragment of the campaign's exposures, summed into
# <products_dir>/{npoint,ntaken,nexp,nflagged}_<run>.hsp: pointing hulls,
# all CCD DATASEC exposures, validated exposures, and their flag counts. Rebuilt
# whole when the exposure set or a fragment changes; inputs, fingerprint and
# the job's own rediscovery of the set follow star_cat_merge. The four maps
# require 5 MiB per nside-128 coverage pixel: ~13 per exposure, capped at
# the ~23k of the UNIONS footprint.
# @sc [decision:masking.defect_map_from_flags]
# @sc [decision:masking.nexp_map_valid_psf_ccds]
rule exposure_maps:
    input:
        lambda wc: exposure_maps_inputs()
    output:
        npoint  = npoint_map(),
        ntaken  = ntaken_map(),
        nexp    = nexp_map(),
        nflagged = nflagged_map()
    params:
        products_dir = str(PRODUCTS_DIR),
        tile_list    = str(config["tile_list"]),
        index_db     = str(INDEX_DB),
        inputs       = unit_fingerprint(exposure_maps_exposures()),
        script_hash  = MERGE_MAPS_HASH
    threads: 1
    resources:
        mem_mb = lambda wc, attempt: capped_mem(attempt * (
            1000 + 5.3 * min(13 * len(exposure_maps_exposures()), 23_000)),
            "exposure_maps"),
        runtime = lambda wc, attempt: attempt * (
            30 + len(exposure_maps_exposures()) // 30)
    shell:
        "set -euo pipefail\n"
        f"python {SCRIPTS}/merge_exposure_maps.py"
        " --products-dir '{params.products_dir}'"
        " --tile-list '{params.tile_list}' --index-db '{params.index_db}'"
        " --npoint {output.npoint} --ntaken {output.ntaken}"
        " --nexp {output.nexp} --nflagged {output.nflagged}"
