"""One tile, from its exposures to its catalogue:

    tile_exp_forest -> tile_merge_headers -> tile_photometry -> tile_vignets -> tile_ngmix x N
                       -> tile_merge_cats -> tile_make_cat -> tile_aperture

tile_photometry finds the objects and, with tractor.bands, fits Tractor and frostz;
tile_aperture runs with photo-z and aperture_photometry (config.yaml).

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
    "uz": f"{TILE_DIR}/manifests/tile_uncompress.json",
    "mh": rules.tile_merge_headers.output.manifest,
    "fe": f"{TILE_DIR}/manifests/tile_find_exposures.json",
}
# The filters are made from the exposures' fitted PSFs.
if PSF_MODEL == "fitted":
    PHOTOMETRY_STAGE_INPUTS["forest"] = rules.tile_exp_forest.output.forest
    PHOTOMETRY_STAGE_INPUTS["psf"] = tile_exp_psf


def photometry_env(tile):
    """What Tractor and frostz read, on the coadds (config_tile_Ph.ini) and on each
    image (config_tile_Ap.ini)."""
    env = {}
    if TRACTOR_PHOTOMETRY:
        env["SP_TRACTOR_BAND_DIRS"] = ",".join(TRACTOR_CFG["band_dirs"])
        env["SP_TRACTOR_BANDS"] = ",".join(TILE_BANDS[tile])
        env["SP_TRACTOR_DUST_MAP"] = str(TRACTOR_CFG.get("dust_map") or "")
        env["SP_JAX_CACHE_DIR"] = f"{RUN_DIR}/.jax-cache"
    if FROSTZ_PHOTOZ:
        env["SP_FROSTZ_BUNDLE"] = FROSTZ_BUNDLE
    return env


def tile_hsc_bands(tile):
    """The bands of HSC_DIRS that `tile` has a Subaru coadd in."""
    bands = TILE_BANDS.get(tile)
    return [b for b in HSC_DIRS if HSC_DIRS[b] and (not bands or b in bands)]


def hsc_env(tile):
    """SP_HSC_Z_DIR and SP_HSC_G_DIR for `tile`.

    When the campaign sets a band's folder, every tile gets a non-empty path so
    ngmix writes the same columns for final_cat_merge. A tile without the band
    gets a folder that doesn't exist, so that ngmix fits it without the band and
    never opens a coadd that a shared directory happens to hold.
    """
    has = tile_hsc_bands(tile)
    return {f"SP_HSC_{b.upper()}_DIR": folder if b in has or not folder
            else f"{tile_dir(tile)}/no_hsc_{b}" for b, folder in HSC_DIRS.items()}


def detect_env():
    """What the search reads: the Gaia stars and, for image simulations (their
    trimmed CCDs), the epoch-membership CCD bounds."""
    env = {"NUMBA_CACHE_DIR": f"{RUN_DIR}/.numba-cache"}
    if INPUT_TYPE == "image_sims":
        env["SP_CCD_SIZE"] = run_config.IMAGE_SIMS_CCD_SIZE
    if GAIA_STAR_CAT:
        env["SP_GAIA_STAR_CAT"] = GAIA_STAR_CAT
    if GAIA_BINARY_CAT:
        env["SP_GAIA_BINARY_CAT"] = GAIA_BINARY_CAT
    return env


# Processes fitting the tile, photo-z's threads included. On a GPU the JAX server
# fits it, and two threads load its bands; without Tractor, four threads detect.
PHOTOMETRY_THREADS = (2 if JAX_SERVER else 8) if TRACTOR_PHOTOMETRY else 4


# The r search, Subaru z and g for the shapes, and with tractor.bands Tractor and frostz.
rule tile_photometry:
    input:
        **PHOTOMETRY_STAGE_INPUTS
    output:
        manifest = f"{TILE_DIR}/manifests/tile_photometry.json",
        **({"phot": f"{PROD_TILE_DIR}/tractor_phot-{{tile}}.parquet"}
           if TRACTOR_PHOTOMETRY else {}),
        **({"sed": f"{PROD_TILE_DIR}/frostz_sed-{{tile}}.parquet"}
           if FROSTZ_PHOTOZ else {}),
    log:
        f"{TILE_DIR}/logs/tile_photometry.json"
    params:
        pre = lambda wc: unit_pre(
            "tile_photometry", wc.tile,
            env={**detect_env(), **photometry_env(wc.tile), **hsc_env(wc.tile),
                 **({"SP_UNFITTED_MAP": star_mask(INPUTS["masks"])}
                    if INPUT_TYPE == "data" else {})},
            forest=forest_dir(wc.tile) if PSF_MODEL == "fitted" else None),
        parquet = lambda wc: tractor_phot(wc.tile),
        frostz_pq = lambda wc: frostz_sed(wc.tile),
    priority: 60 * PHOTOMETRY_THREADS
    threads: PHOTOMETRY_THREADS
    retries: 1
    resources:
        # 12 to 13 GB with Tractor's eight processes.
        mem_mb = lambda wc, attempt: (15000 if TRACTOR_PHOTOMETRY else 8000) * attempt,
    shell:
        # The apertures read data's r image in inputs.tiles, but a simulated tile's
        # only here: a simulation names it differently there.
        sp_shell(
            "tile_photometry", "config_tile_Ph.ini", batch="1",
            post="".join(
                f"[ $rc -ne 0 ] || {command}\n" for command, wanted in (
                    ('cp -f "{params.parquet}" "{output.phot}"', TRACTOR_PHOTOMETRY),
                    ('cp -f "{params.frostz_pq}" "{output.sed}"', FROSTZ_PHOTOZ),
                    ('rm -rf "$SP_RUN/output/run_sp_tile_Git" "$SP_RUN/output/run_sp_tile_Uz"',
                     config["clean"] and INPUT_TYPE == "data"),
                ) if wanted),
        )


def _exposure_reader_env(tile):
    """What a stage exports to read the exposures' images and PSF models."""
    env = {}
    if PSF_GALAXIES_HELD_OUT:
        env["SP_PSF_GALAXIES_HELD_OUT"] = "True"
    if CHROMATIC_PSF:
        env["SP_CHROMATIC_PSF"] = "True"
        if FROSTZ_PHOTOZ:
            env["SP_FROSTZ_SED"] = frostz_sed(tile)
        if TRACTOR_CFG.get("dust_map"):
            env["SP_DUST_MAP"] = str(TRACTOR_CFG["dust_map"])
    if EXPOSURE_MASKING == "weightmask":
        env["SP_EXP_MASK_RUNNER"] = "weightmask_runner"
    return env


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
    priority: 240
    threads: 8
    resources:
        mem_mb = lambda wc, attempt: 8000 * attempt,
    shell:
        sp_shell("tile_vignets", f"config_tile_PiViVi_{PSF_MODEL}.ini")


# Detection and shapes on each metacalibrated image, in chunks of the tile's sky, from the
# exposures themselves. Each chunk writes a directory of its own, and merge_sep_cats finds
# chunks 2 to N from the path of the first.
rule tile_ngmix:
    input:
        vignets  = rules.tile_vignets.output.manifest,
        ph       = rules.tile_photometry.output.manifest,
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
                 "SP_HSC_G_COLOUR": int(
                     bool(HSC_DIRS["g"]) and CHROMATIC_PSF and INPUT_TYPE == "data"),
                 "SP_NGMIX_BACKEND": NGMIX_BACKEND,
                 # numba caches compiled kernels beside its source,
                 # read-only in the container: one cache per run.
                 "NUMBA_CACHE_DIR": f"{RUN_DIR}/.numba-cache"}),
    priority: 20
    threads: 1
    retries: 2
    resources:
        # Peaks: numba 1.3 GB, and 1 GB for each Subaru coadd, which every chunk reads.
        mem_mb = lambda wc, attempt: attempt * (
            {"numba": 1600, "jax": 4000}[NGMIX_BACKEND]
            + 1000 * len(tile_hsc_bands(wc.tile)))
    shell:
        sp_shell("tile_ngmix", "config_tile_Ng.ini")


def ngmix_manifests(wc):
    return [f"{tile_dir(wc.tile)}/manifests/tile_ngmix_{k}.json"
            for k in range(1, NGMIX_CHUNKS + 1)]


def ngmix_chunkdirs(wc):
    return [f"{tile_dir(wc.tile)}/output/run_sp_tile_ngmix_Ng{k}u"
            for k in range(1, NGMIX_CHUNKS + 1)]


# The gather: merge the N chunk catalogues. N_SPLIT_MAX comes from the workflow's
# own chunk count via $NGMIX_N_CHUNKS (env-expanded by the module).
rule tile_merge_cats:
    input:
        manifests = ngmix_manifests,
        chunkdirs = ngmix_chunkdirs,
    output:
        manifest = f"{TILE_DIR}/manifests/tile_merge_cats.json"
    log:
        f"{TILE_DIR}/logs/tile_merge_cats.json"
    params:
        pre = lambda wc: unit_pre("tile_merge_cats", wc.tile,
                                  env={"NGMIX_N_CHUNKS": NGMIX_CHUNKS}),
    priority: 80
    threads: 1
    resources:
        mem_mb = lambda wc, attempt: 1000 * attempt,
    shell:
        sp_shell("tile_merge_cats", "config_tile_Ms.ini")

# The tile's catalogue.
rule tile_make_cat:
    input:
        vignets = rules.tile_vignets.output.manifest,
        ms    = rules.tile_merge_cats.output.manifest,
        exp_maps = tile_exp_maps,
        ph    = rules.tile_photometry.output.manifest,
    output:
        manifest  = f"{TILE_DIR}/manifests/tile_make_cat.json",
        final_cat = f"{PROD_TILE_DIR}/final_cat-{{tile}}.hdf5",
        stats = f"{PROD_TILE_DIR}/tile_make_cat.json",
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
                 **({"SP_FROSTZ_SED": frostz_sed(wc.tile)} if FROSTZ_PHOTOZ else {}),
                 **({"SP_CHROMATIC_PSF": "True"} if CHROMATIC_PSF else {})},
        ),
    priority: 80
    threads: 1
    resources:
        mem_mb = lambda wc, attempt: 1000 * attempt,
    shell:
        sp_shell("tile_make_cat", "config_tile_Mc.ini",
                 post="if [ $rc -eq 0 ]; then\n"
                      '  cp -f "$(ls -1 "$SP_RUN"/output/run_sp_tile_Mc/make_cat_runner'
                      '/output/final_cat*.hdf5 | head -1)" {output.final_cat}\n'
                      '  cp -f {output.manifest} {output.stats}.tmp\n'
                      '  mv -f {output.stats}.tmp {output.stats}\n'
                      + (
                          '  rm -rf "$SP_RUN/output/run_sp_tile_PiViVi"'
                          ' "$SP_RUN/output/run_sp_tile_Ms"'
                          ' "$SP_RUN/output/run_sp_tile_Mc"\n'
                          if config["clean"] else ""
                      )
                      + "fi\n")


# --- photometry of each image -------------------------------------------------
# Fluxes and photo-z of every row of the catalogue on its own five images.
if APERTURE_PHOTOMETRY:

    rule tile_aperture:
        input:
            cat = lambda wc: final_cat(wc.tile),
        output:
            table = f"{PROD_TILE_DIR}/aperture_phot-{{tile}}.parquet",
        params:
            pre = lambda wc: unit_pre(
                "tile_aperture", wc.tile,
                env={**photometry_env(wc.tile),
                     **({"SP_GAIA_STAR_CAT": GAIA_STAR_CAT} if GAIA_STAR_CAT else {})},
            ),
        priority: 280
        threads: 4
        resources:
            mem_mb = lambda wc, attempt: 7500 * attempt,
        shell:
            THREADS_ENV
            + "{params.pre}\n"
            "set -euo pipefail\n"
            'mkdir -p "$SP_RUN/aperture_input"\n'
            'ln -sfn "{input.cat}" "$SP_RUN/aperture_input/final_cat$SP_UNIT_NUM.hdf5"\n'
            'shapepipe_run -c "$SP_CONFIG/config_tile_Ap.ini" -b 1\n'
            'cp "$SP_RUN/output/run_sp_tile_Ap/aperture_photometry_runner/output/'
            'aperture_phot$SP_UNIT_NUM.parquet" "{output.table}"\n'


# --- cleaning ---------------------------------------------------------------
# Once the tile is finished only its verdicts stay, for the report.
rule clean_tile:
    input:
        lambda wc: final_cat(wc.tile),
        rules.tile_make_cat.output.stats,
        lambda wc: [aperture_phot(wc.tile)] if APERTURE_PHOTOMETRY else []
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
        aperture_targets()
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
        + (f" --aperture-param '{APERTURE_PARAM}'" if APERTURE_PHOTOMETRY else "") +
        f" --snapshot-json '{SNAPSHOT_JSON}'"
