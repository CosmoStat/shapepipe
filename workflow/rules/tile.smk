"""One tile, from its exposures to its catalogue:

    tile_exp_forest -> tile_merge_headers -> tile_photometry -> tile_vignets -> tile_make_cat
                                                             -> tile_ngmix x N -> tile_make_cat

tile_photometry detects on the r coadd, prepares the planes that later steps read
($SP_RUN/prepared/) and, with photometry.bands, fits Tractor photometry and photo-z.
tile_make_cat joins the chunks of tile_ngmix, measures every row's photometry and photo-z
on its own images where there is photo-z, and writes the catalogue.

A tile waits for the manifests of its exposures. ShapePipe finds their files through the
"forest", a directory of links per tile (build_forest.py), which is $SP_EXP.

ShapePipe makes no masks for tiles. Sky-fixed masks reach the tile as catalogue columns:
tile_make_cat queries the configured HealSparse maps at every object's (RA, Dec).
"""

def tile_exp_split(wc):
    return [exp_manifest(e, "exp_split") for e in TILE_EXP[wc.tile]]


def tile_exp_psf(wc):
    return [exp_manifest(e, "exp_psf") for e in TILE_EXP[wc.tile]]


def tile_exp_maps(wc):
    return [exp_map(e) for e in TILE_EXP[wc.tile]] if PERSISTS_PSF else []


rule tile_exp_forest:
    input:
        tile_exp_split,
        tile_exp_psf
    output:
        forest = directory(f"{TILE_DIR}/exp_forest")
    params:
        cmd = lambda wc: (f"python {SCRIPTS}/build_forest.py --tile {wc.tile} "
                          f"--run-dir {RUN_DIR} --index {INDEX_DB}"),
    priority: 60
    threads: 1
    resources:
        mem_mb = 2000,
    shell:
        "{params.cmd} --forest {output.forest}"

# Merge single-exposure WCS headers into the tile-level sqlite
# (log_exp_headers-<IDra>-<IDdec>.sqlite, which Ph / PiViVi / ngmix consume).
# Reads headers-*.npy through the forest -> the split manifests are the edge.
rule tile_merge_headers:
    input:
        forest = rules.tile_exp_forest.output.forest,
        split  = tile_exp_split,
        fe     = f"{TILE_DIR}/manifests/tile_find_exposures.json",
    output:
        manifest = f"{TILE_DIR}/manifests/tile_merge_headers.json"
    log:
        f"{TILE_DIR}/logs/tile_merge_headers.json"
    params:
        pre = lambda wc: unit_pre("tile_merge_headers", wc.tile,
                                  forest=forest_dir(wc.tile)),
    priority: 60
    threads: 1
    resources:
        mem_mb = lambda wc, attempt: 1000 * attempt,
    shell:
        sp_shell("tile_merge_headers", "config_tile_Mh_exp.ini")

PHOTOMETRY_STAGE_INPUTS = {
    "mh": rules.tile_merge_headers.output.manifest,
    "fe": f"{TILE_DIR}/manifests/tile_find_exposures.json",
    "forest": rules.tile_exp_forest.output.forest,
    "split": tile_exp_split,
    "psf": tile_exp_psf,
}


def tile_hsc_bands(tile):
    """The bands of HSC_DIRS that `tile` has a Subaru coadd in."""
    bands = TILE_BANDS.get(tile)
    return [b for b in HSC_DIRS if HSC_DIRS[b] and (not bands or b in bands)]


def hsc_env(tile):
    """SP_HSC_Z_DIR, SP_HSC_G_DIR and SP_HSC_VISIT_PSF_DIR for `tile`.

    When the campaign sets a band's folder, every tile gets a non-empty path so
    ngmix writes the same columns for final_cat_merge. A tile without the band
    gets a folder that doesn't exist, so that ngmix fits it without the band and
    never opens a coadd that a shared directory happens to hold.
    """
    has = tile_hsc_bands(tile)
    return {"SP_HSC_VISIT_PSF_DIR": HSC_VISIT_PSF_DIR,
            **{f"SP_HSC_{b.upper()}_DIR": folder if b in has or not folder
               else f"{tile_dir(tile)}/no_hsc_{b}" for b, folder in HSC_DIRS.items()}}


def photometry_env(tile):
    """What tile_photometry reads: the Gaia stars, for image simulations (their
    trimmed CCDs) the epoch-membership CCD bounds, and the inputs of Tractor and
    frostz."""
    env = {"NUMBA_CACHE_DIR": f"{RUN_DIR}/.numba-cache"}
    if INPUT_TYPE == "data":
        env["SP_UNFITTED_MAP"] = star_mask(INPUTS["masks"])
    if GAIA_STAR_CAT:
        env["SP_GAIA_STAR_CAT"] = GAIA_STAR_CAT
    if GAIA_BINARY_CAT:
        env["SP_GAIA_BINARY_CAT"] = GAIA_BINARY_CAT
    if TRACTOR_PHOTOMETRY:
        env["SP_BAND_DIRS"] = ",".join(PHOTOMETRY["band_dirs"])
        env["SP_BANDS"] = ",".join(TILE_BANDS[tile])
        env["SP_DUST_MAP"] = str(PHOTOMETRY.get("dust_map") or "")
        env["SP_JAX_CACHE_DIR"] = f"{RUN_DIR}/.jax-cache"
    if EXPOSURE_MASKING == "weightmask":
        env["SP_EXP_MASK_RUNNER"] = "weightmask_runner"
    if PHOTOZ:
        env["SP_PHOTOZ_WEIGHTS"] = PHOTOZ_WEIGHTS
    return env


# Processes fitting the tile, photo-z's threads included: 8, or 7 or 6 where tiles side by
# side then leave fewer of the job's cores idle, as three do on 21. On a GPU the JAX server
# fits the scene batches while up to 4 host threads stack r, build the r/HSC PSFs, load and
# calibrate bands, and cut stamps; without Tractor, four threads detect.
PHOTOMETRY_THREADS = ((min(4, max(2, workflow.cores // 2)) if JAX_SERVER
                       else min(8, 7, 6, key=lambda n: workflow.cores % n))
                      if TRACTOR_PHOTOMETRY else 4)


# The r search, Subaru z and g for the shapes, and with photometry.bands Tractor and frostz.
rule tile_photometry:
    input:
        **PHOTOMETRY_STAGE_INPUTS
    output:
        manifest = f"{TILE_DIR}/manifests/tile_photometry.json",
        **({"phot": f"{PROD_TILE_DIR}/tractor_phot-{{tile}}.parquet"}
           if TRACTOR_PHOTOMETRY else {}),
        **({"sed": f"{PROD_TILE_DIR}/frostz_sed-{{tile}}.parquet"}
           if PHOTOZ else {}),
    log:
        f"{TILE_DIR}/logs/tile_photometry.json"
    params:
        pre = lambda wc: unit_pre(
            "tile_photometry", wc.tile,
            env={**photometry_env(wc.tile), **hsc_env(wc.tile)},
            forest=forest_dir(wc.tile)),
        parquet = lambda wc: tractor_phot(wc.tile),
        frostz_pq = lambda wc: frostz_sed(wc.tile),
    # On a GPU node, keep tile_photometry below tile_ngmix so finished
    # tiles run depth-first through ngmix -> make_cat instead of staging
    # all photometry upfront and piling every tile_make_cat into a GPU-idle tail.
    priority: (18 if JAX_SERVER else 60) * PHOTOMETRY_THREADS
    threads: PHOTOMETRY_THREADS
    retries: 1
    resources:
        # 12 to 13 GB with Tractor's eight processes.
        mem_mb = lambda wc, attempt: (15000 if TRACTOR_PHOTOMETRY else 8000) * attempt,
    shell:
        sp_shell(
            "tile_photometry", "config_tile_Ph.ini", batch="1",
            post="".join(
                f"[ $rc -ne 0 ] || {command}\n" for command, wanted in (
                    ('cp -f "{params.parquet}" "{output.phot}"', TRACTOR_PHOTOMETRY),
                    ('cp -f "{params.frostz_pq}" "{output.sed}"', PHOTOZ),
                ) if wanted),
        )


def _exposure_reader_env(tile):
    """What a stage exports to read the exposures' images and PSF models."""
    env = {}
    if PSF_GALAXIES_HELD_OUT:
        env["SP_PSF_GALAXIES_HELD_OUT"] = "True"
    if CHROMATIC_PSF:
        env["SP_CHROMATIC_PSF"] = "True"
        if PHOTOZ:
            env["SP_FROSTZ_SED"] = frostz_sed(tile)
        if PHOTOMETRY.get("dust_map"):
            env["SP_DUST_MAP"] = str(PHOTOMETRY["dust_map"])
    if EXPOSURE_MASKING == "weightmask":
        env["SP_EXP_MASK_RUNNER"] = "weightmask_runner"
    return env


VIGNETS_THREADS = min(4, workflow.cores) if JAX_SERVER else 8

# The PSF of each exposure at each galaxy.
rule tile_vignets:
    input:
        ph     = rules.tile_photometry.output.manifest,
        forest = rules.tile_exp_forest.output.forest,
        split  = tile_exp_split,
        psf    = tile_exp_psf,
        fe     = f"{TILE_DIR}/manifests/tile_find_exposures.json",
    output:
        manifest = f"{TILE_DIR}/manifests/tile_vignets.json",
    log:
        f"{TILE_DIR}/logs/tile_vignets.json"
    params:
        pre = lambda wc: unit_pre(
            "tile_vignets", wc.tile,
            forest=forest_dir(wc.tile),
            env=_exposure_reader_env(wc.tile)),
    priority: 30 * VIGNETS_THREADS
    threads: VIGNETS_THREADS
    resources:
        mem_mb = lambda wc, attempt: 8000 * attempt,
    shell:
        sp_shell("tile_vignets", f"config_tile_PiViVi_{PSF_MODEL}.ini")


# Detection and shapes on each metacalibrated image, in chunks of the tile's sky, from the
# exposures themselves. Each chunk writes a directory of its own, and tile_make_cat reads
# chunks 1 to N from the path of the first.
rule tile_ngmix:
    input:
        ph     = rules.tile_photometry.output.manifest,
        forest = rules.tile_exp_forest.output.forest,
        split  = tile_exp_split,
        psf    = tile_exp_psf,
        fe     = f"{TILE_DIR}/manifests/tile_find_exposures.json",
    output:
        manifest = f"{TILE_DIR}/manifests/tile_ngmix_{{chunk}}.json",
        chunkdir = temp(directory(f"{TILE_DIR}/output/run_sp_tile_ngmix_Ng{{chunk}}u")),
    log:
        f"{TILE_DIR}/logs/tile_ngmix_{{chunk}}.json"
    params:
        pre = lambda wc: unit_pre("tile_ngmix", wc.tile,
            forest=forest_dir(wc.tile),
            env={**_exposure_reader_env(wc.tile),
                 "SP_NGMIX_CHUNK": wc.chunk, "NGMIX_N_CHUNKS": NGMIX_CHUNKS,
                 "SP_NGMIX_WEIGHT_SOURCE": NGMIX_WEIGHT_SOURCE,
                 **hsc_env(wc.tile),
                 "SP_HSC_G_COLOUR": int(G_PSF_COLOUR),
                 "SP_HSC_Z_COLOUR": int(Z_PSF_COLOUR),
                 "SP_NGMIX_BACKEND": NGMIX_BACKEND,
                 # numba caches compiled kernels beside its source,
                 # read-only in the container: one cache per run.
                 "NUMBA_CACHE_DIR": f"{RUN_DIR}/.numba-cache"}),
    priority: 25 if JAX_SERVER else 20
    threads: 1
    retries: 2
    resources:
        # Peaks: numba 1.3 GB, jax feeder ~1.8 GB (stamps stay resident on GPU server),
        # plus 1 GB for each Subaru coadd read by every chunk.
        mem_mb = lambda wc, attempt: attempt * (
            {"numba": 1600, "jax": 2200}[NGMIX_BACKEND]
            + 1000 * len(tile_hsc_bands(wc.tile)))
    shell:
        sp_shell("tile_ngmix", "config_tile_Ng.ini")


def ngmix_manifests(wc):
    return [f"{tile_dir(wc.tile)}/manifests/tile_ngmix_{k}.json"
            for k in range(1, NGMIX_CHUNKS + 1)]


def ngmix_chunkdirs(wc):
    return [f"{tile_dir(wc.tile)}/output/run_sp_tile_ngmix_Ng{k}u"
            for k in range(1, NGMIX_CHUNKS + 1)]


MAKE_CAT_THREADS = 4 if PHOTOZ else 1

# The tile's catalogue: the chunks of tile_ngmix, the sky masks, Tractor's photometry and
# photo-z, and the photometry of every row on its own images.
rule tile_make_cat:
    input:
        vignets = rules.tile_vignets.output.manifest,
        exp_maps = tile_exp_maps,
        ph    = rules.tile_photometry.output.manifest,
        ngmix = ngmix_manifests,
        chunkdirs = ngmix_chunkdirs,
    output:
        manifest  = f"{TILE_DIR}/manifests/tile_make_cat.json",
        final_cat = f"{PROD_TILE_DIR}/final_cat-{{tile}}.hdf5",
        stats = f"{PROD_TILE_DIR}/tile_make_cat.json",
        tile_logs = f"{PROD_TILE_DIR}/tile_logs-{{tile}}.tar.gz",
    log:
        f"{TILE_DIR}/logs/tile_make_cat.json"
    params:
        pre = lambda wc: unit_pre(
            "tile_make_cat", wc.tile,
            env={"NGMIX_N_CHUNKS": NGMIX_CHUNKS,
                 "SP_PSF_RUNNER": ("psfex_interp_runner" if PSF_MODEL == "fitted"
                                   else "fake_interp_runner"),
                 **({"SP_EXP_MAP_PATHS": ",".join(exp_map(e) for e in TILE_EXP[wc.tile])}
                    if PERSISTS_PSF else {}),
                 **({"SP_TRACTOR_PHOT": tractor_phot(wc.tile)}
                    if TRACTOR_PHOTOMETRY else {}),
                 **({"SP_FROSTZ_SED": frostz_sed(wc.tile)} if PHOTOZ else {}),
                 **({"SP_CHROMATIC_PSF": "True"} if CHROMATIC_PSF else {}),
                 **({"SP_PHOTOZ_WEIGHTS": PHOTOZ_WEIGHTS}
                    if PHOTOZ else {}),
                 **({"SP_GAIA_BINARY_CAT": GAIA_BINARY_CAT}
                    if PHOTOZ and GAIA_BINARY_CAT else {})},
        ),
    priority: 80 * MAKE_CAT_THREADS
    threads: MAKE_CAT_THREADS
    resources:
        mem_mb = lambda wc, attempt: (4500 if PHOTOZ else 1000) * attempt,
    shell:
        sp_shell("tile_make_cat", "config_tile_Mc.ini", batch="1",
                 post="if [ $rc -eq 0 ]; then\n"
                      '  cp -f "$(ls -1 "$SP_RUN"/output/run_sp_tile_Mc/make_cat_runner'
                      '/output/final_cat*.hdf5 | head -1)" {output.final_cat}\n'
                      '  cp -f {output.manifest} {output.stats}.tmp\n'
                      '  mv -f {output.stats}.tmp {output.stats}\n'
                      f'  python {SCRIPTS}/pack_tile_logs.py --tile-dir "$SP_RUN"'
                      ' --output {output.tile_logs}\n'
                      + (
                          '  rm -rf "$SP_RUN/output/run_sp_tile_PiViVi"'
                          ' "$SP_RUN/output/run_sp_tile_Mc"\n'
                          if config["clean"] else ""
                      )
                      + "fi\n")


# --- cleaning ---------------------------------------------------------------
# Once the tile is finished only its verdicts stay, for the report.
rule clean_tile:
    input:
        lambda wc: final_cat(wc.tile),
        rules.tile_make_cat.output.stats,
    output:
        touch(f"{TILE_DIR}/cleaned")
    params:
        tile_dir = lambda wc: tile_dir(wc.tile)
    priority: 80
    threads: 1
    shell:
        "find '{params.tile_dir}' -mindepth 1 -maxdepth 1 ! -name manifests ! -name logs"
        " -exec rm -rf {{}} +"


# --- the run's catalogue ----------------------------------------------------
rule final_cat_merge:
    input:
        [final_cat(t) for t in TILES],
    output:
        FINAL_CAT
    threads: 1
    resources:
        mem_mb = lambda wc, attempt: 2000 * attempt
    shell:
        "set -euo pipefail\n"
        f"python {SCRIPTS}/merge_final_cat.py --products-dir '{PRODUCTS_DIR}'"
        f" --index-db '{INDEX_DB}' --output {{output}} --campaign '{CAMPAIGN}'"
        # final_cat.param followed by the optional stages' lists.
        f" --param-file <(cat '{CONFIG_DIR}/final_cat.param'"
        + "".join(f" '{path}'" for path in FINAL_CAT_EXTRA_PARAMS) + ")"
        f" --snapshot-json '{SNAPSHOT_JSON}'"
