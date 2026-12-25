"""One tile, from its exposures to its catalogue:

    tile_exp_forest -> tile_merge_headers -> tile_detect -> tile_tractor
                                                         -> tile_vignets -> tile_ngmix x N
                       -> tile_merge_cats -> tile_make_cat -> tile_aperture

tile_tractor runs with tractor.bands, tile_aperture with photo-z and aperture_photometry
(config.yaml).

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
# (log_exp_headers-<IDra>-<IDdec>.sqlite, which Sx / PiViVi / ngmix consume).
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

DETECT_INPUTS = {"uz": f"{TILE_DIR}/manifests/tile_uncompress.json",
                 "mh": rules.tile_merge_headers.output.manifest,
                 "fe": f"{TILE_DIR}/manifests/tile_find_exposures.json"}
# The filters are made from the exposures' fitted PSFs.
if PSF_MODEL == "fitted":
    DETECT_INPUTS["forest"] = rules.tile_exp_forest.output.forest
    DETECT_INPUTS["psf"] = tile_exp_psf


def detect_env():
    """tile_detect's exports: which PSF models to read, the Gaia stars and, for
    image simulations (their trimmed CCDs), the epoch-membership CCD bounds."""
    env = {"NUMBA_CACHE_DIR": f"{RUN_DIR}/.numba-cache"}
    if INPUT_TYPE == "image_sims":
        env["SP_CCD_SIZE"] = run_config.IMAGE_SIMS_CCD_SIZE
    if GAIA_STAR_CAT:
        env["SP_GAIA_STAR_CAT"] = GAIA_STAR_CAT
    if GAIA_BINARY_CAT:
        env["SP_GAIA_BINARY_CAT"] = GAIA_BINARY_CAT
    return env


rule tile_detect:
    input:
        **DETECT_INPUTS
    output:
        manifest = f"{TILE_DIR}/manifests/tile_detect.json"
    log:
        f"{TILE_DIR}/logs/tile_detect.json"
    params:
        pre = lambda wc: unit_pre(
            "tile_detect", wc.tile, env=detect_env(),
            forest=forest_dir(wc.tile) if PSF_MODEL == "fitted" else None),
    priority: 240
    threads: 4
    retries: 1
    resources:
        mem_mb = lambda wc, attempt: 8000 * attempt,
    shell:
        # Tractor and the apertures read data's r image in inputs.tiles, but a simulated
        # tile's only here: a simulation names it differently there.
        sp_shell(
            "tile_detect", "config_tile_Sx.ini",
            post=(
                'if [ $rc -eq 0 ]; then\n'
                '  rm -rf "$SP_RUN/output/run_sp_tile_Git" "$SP_RUN/output/run_sp_tile_Uz"\n'
                'fi\n'
                if config["clean"] and INPUT_TYPE == "data" else ""
            ),
        )


if TRACTOR_PHOTOMETRY:

    def photometry_env(tile):
        """Environment exports shared by config_tile_Tr.ini and config_tile_Ap.ini."""
        env = {
            "SP_TRACTOR_BAND_DIRS": ",".join(TRACTOR_CFG["band_dirs"]),
            "SP_TRACTOR_BANDS": ",".join(TILE_BANDS[tile]),
            "SP_TRACTOR_DUST_MAP": str(TRACTOR_CFG.get("dust_map") or ""),
        }
        if FROSTZ_PHOTOZ:
            env["SP_FROSTZ_BUNDLE"] = FROSTZ_BUNDLE
        return env

    # Processes fitting the tile, photo-z's threads included. On a GPU the JAX server
    # fits it, and two threads load its bands.
    TRACTOR_THREADS = 2 if JAX_SERVER else 8

    rule tile_tractor:
        input:
            det = rules.tile_detect.output.manifest,
        output:
            manifest = f"{TILE_DIR}/manifests/tile_tractor.json",
            phot = f"{PROD_TILE_DIR}/tractor_phot-{{tile}}.parquet",
            **({"sed": f"{PROD_TILE_DIR}/frostz_sed-{{tile}}.parquet"}
               if FROSTZ_PHOTOZ else {}),
        log:
            f"{TILE_DIR}/logs/tile_tractor.json"
        params:
            pre = lambda wc: unit_pre(
                "tile_tractor", wc.tile, env=photometry_env(wc.tile)
            ),
            parquet = lambda wc: tractor_phot(wc.tile),
            frostz_pq = lambda wc: frostz_sed(wc.tile) if FROSTZ_PHOTOZ else "",
        priority: 40 * TRACTOR_THREADS
        threads: TRACTOR_THREADS
        resources:
            # 12 to 13 GB with eight processes.
            mem_mb = lambda wc, attempt: 15000 * attempt,
        shell:
            sp_shell("tile_tractor", "config_tile_Tr.ini", batch="1",
                     post="if [ $rc -eq 0 ]; then\n"
                          '  cp -f "{params.parquet}" "{output.phot}"\n'
                          + ('  cp -f "{params.frostz_pq}" "{output.sed}"\n'
                             if FROSTZ_PHOTOZ else "")
                          + "fi\n")


# The tables tile_make_cat joins to the catalogue. tile_vignets and tile_ngmix read the
# galaxies' colours in them, where the PSF has a colour term.
PHOTOMETRY_INPUTS = {
    **({"tractor": rules.tile_tractor.output.manifest}
       if TRACTOR_PHOTOMETRY else {}),
}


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
        sx     = rules.tile_detect.output.manifest,
        forest = rules.tile_exp_forest.output.forest,
        split  = tile_exp_split,
        psf    = tile_exp_psf,
        fe     = f"{TILE_DIR}/manifests/tile_find_exposures.json",
        **PHOTOMETRY_INPUTS,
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

def tile_has_z(tile):
    """Whether `tile` reads an HSC z coadd when HSC_Z_DIR is set."""
    if not HSC_Z_DIR:
        return False
    bands = TILE_BANDS.get(tile)
    return not bands or "z" in bands


def tile_hsc_z_dir(tile):
    """SP_HSC_Z_DIR for `tile`.

    When HSC_Z_DIR is set at campaign level, every tile gets a non-empty path
    so ngmix writes the uniform 26-column HSC z schema for final_cat_merge.
    Tiles without 'z' in TILE_BANDS point to a non-existent per-tile path so
    ngmix fits r alone without opening a cached z coadd from a shared directory.
    """
    if not HSC_Z_DIR:
        return ""
    return HSC_Z_DIR if tile_has_z(tile) else f"{tile_dir(tile)}/no_hsc_z"


# Detection and shapes on each metacalibrated image, in chunks of the tile's sky, from the
# exposures themselves. Each chunk writes a directory of its own, and merge_sep_cats finds
# chunks 2 to N from the path of the first.
rule tile_ngmix:
    input:
        vignets  = rules.tile_vignets.output.manifest,
        sx       = rules.tile_detect.output.manifest,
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
                 "SP_HSC_Z_DIR": tile_hsc_z_dir(wc.tile),
                 "SP_NGMIX_BACKEND": NGMIX_BACKEND,
                 # numba caches compiled kernels beside its source,
                 # read-only in the container: one cache per run.
                 "NUMBA_CACHE_DIR": f"{RUN_DIR}/.numba-cache"}),
    priority: 20
    threads: 1
    retries: 2
    resources:
        # Peaks: numba 1.3 GB, 2.3 GB with z, whose coadd each chunk reads.
        mem_mb = lambda wc, attempt: attempt * (
            {"numba": 1600, "jax": 4000}[NGMIX_BACKEND]
            + (1000 if tile_has_z(wc.tile) else 0))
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
        **PHOTOMETRY_INPUTS,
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
                "tile_aperture", wc.tile, env=photometry_env(wc.tile)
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
