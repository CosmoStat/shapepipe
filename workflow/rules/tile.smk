"""One tile, from its exposures to its catalogue:

    tile_exp_forest -> tile_merge_headers -> tile_detect -> tile_tractor
                                                         -> tile_vignets -> tile_ngmix x N
                       -> tile_merge_cats -> tile_make_cat -> tile_aperture

tile_gaia_stars runs on real data, tile_tractor when tractor.bands is named, tile_aperture
with aperture_photometry (config.yaml).

A tile waits for the manifests of its exposures. ShapePipe finds their files through the
"forest", a directory of links per tile (build_forest.py), which is $SP_EXP.

ShapePipe makes no masks for tiles. Sky-fixed masks reach the tile as catalogue columns:
tile_make_cat queries the configured HealSparse maps at every object's (RA, Dec).
"""

from build_gaia_binaries import TILE_PAD_DEG

# The rows of the tile's catalogue, or the patches of its sky, that each ngmix chunk
# measures: tile_vignets writes them once, so that the chunks share one partition.
NGMIX_RANGES = "$SP_RUN/ngmix_ranges.json"
# Per-image detection splits the patches of the tile's grid, not its catalogue.
_NGMIX_ROWS = "--patches" if PER_IMAGE_DETECTION else '--run-dir "$SP_RUN"'
TILE_NGMIX_RANGES = (
    f'python {SCRIPTS}/ngmix_range.py {_NGMIX_ROWS} '
    f'--n-chunks {NGMIX_CHUNKS} --write "{NGMIX_RANGES}" || exit 1'
)


def tile_exp_split(wc):
    return [exp_manifest(e, "exp_split") for e in TILE_EXP[wc.tile]]


def tile_exp_psf(wc):
    return [exp_manifest(e, "exp_psf") for e in TILE_EXP[wc.tile]]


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

# The Gaia DR3 stars around the tile, for MASK_NATIVE's star halo and body bits
# and STAR_FLAG's binary veto: one query of ESA's archive (~20 s, ~100 kB), or
# the file `sp stage` put in inputs.gaia. No ShapePipe stage: no manifest.
if FETCH_GAIA:

    rule tile_gaia_stars:
        output:
            stars = f"{TILE_DIR}/gaia_stars.npz"
        params:
            staged = lambda wc: f"{INPUTS.get('gaia') or ''}/gaia-{wc.tile}.npz",
        priority: 60
        threads: 1
        retries: 3
        resources:
            mem_mb = 2000,
        shell:
            "if [ -f '{params.staged}' ]; then cp '{params.staged}' {output.stars}; else "
            f"python {SCRIPTS}/build_gaia_binaries.py --tile-list <(echo {{wildcards.tile}})"
            f" --pad-deg {TILE_PAD_DEG} --include-stars --output {{output.stars}}; fi"


DETECT_INPUTS = {"uz": f"{TILE_DIR}/manifests/tile_uncompress.json",
                 "mh": rules.tile_merge_headers.output.manifest,
                 "fe": f"{TILE_DIR}/manifests/tile_find_exposures.json"}
if FETCH_GAIA:
    DETECT_INPUTS["gaia"] = rules.tile_gaia_stars.output.stars
# The filters are made from the exposures' fitted PSFs.
if PSF_MODEL == "psfex":
    DETECT_INPUTS["forest"] = rules.tile_exp_forest.output.forest
    DETECT_INPUTS["psf"] = tile_exp_psf


def detect_env(tile):
    """tile_detect's exports: which PSF models to read, the Gaia stars and, for
    image simulations (their trimmed CCDs), the epoch-membership CCD bounds."""
    env = {"NUMBA_CACHE_DIR": f"{RUN_DIR}/.numba-cache"}
    if INPUT_TYPE == "image_sims":
        env["SP_CCD_SIZE"] = config["ccd_size"]
    if PSF_MODEL == "psfex" and STAR_TEST_RATIO != 20:
        env["SP_STAR_TRAIN_RATIO"] = str(STAR_TRAIN_RATIO)
    if GAIA_STAR_CAT or FETCH_GAIA:
        env["SP_GAIA_STAR_CAT"] = GAIA_STAR_CAT or f"{tile_dir(tile)}/gaia_stars.npz"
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
            "tile_detect", wc.tile, env=detect_env(wc.tile),
            forest=forest_dir(wc.tile) if PSF_MODEL == "psfex" else None),
    priority: 240
    threads: 4
    retries: 1
    resources:
        mem_mb = lambda wc, attempt: 9000 * attempt,
    shell:
        sp_shell("tile_detect", "config_tile_Sx.ini")


if TRACTOR_PHOTOMETRY:

    def tractor_env():
        """Environment exports for config_tile_Tr.ini."""
        def commas(value):
            return value if isinstance(value, str) else ",".join(value)

        env = {
            "SP_TRACTOR_BAND_DIRS": commas(TRACTOR_CFG["band_dirs"]),
            "SP_TRACTOR_BANDS": commas(TRACTOR_CFG["bands"]),
            "SP_TRACTOR_DUST_MAP": str(TRACTOR_CFG.get("dust_map") or ""),
            "SP_TRACTOR_BACKEND": str(TRACTOR_CFG.get("backend", "auto")),
        }
        if FROSTZ_PHOTOZ:
            env["SP_FROSTZ_BUNDLE"] = str(FROSTZ_CFG["bundle"])
            env["SP_FROSTZ_BACKEND"] = str(FROSTZ_CFG.get("backend", "auto"))
        return env

    # On a GPU the JAX server fits the tile, and two threads load its bands.
    TRACTOR_THREADS = (2 if JAX_SERVER and TRACTOR_CFG.get("backend", "auto") != "cpu"
                       else int(TRACTOR_CFG["n_workers"]))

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
                "tile_tractor", wc.tile, env=tractor_env()
            ),
            parquet = lambda wc: tractor_phot(wc.tile),
            frostz_pq = lambda wc: frostz_sed(wc.tile) if FROSTZ_PHOTOZ else "",
        priority: 40 * TRACTOR_THREADS
        threads: TRACTOR_THREADS
        resources:
            # 23 to 26 GB with eight processes.
            mem_mb = lambda wc, attempt: 28000 * attempt,
        shell:
            sp_shell("tile_tractor", "config_tile_Tr.ini",
                     pre="export SP_TRACTOR_N_WORKERS={threads}\n", batch="1",
                     post="if [ $rc -eq 0 ]; then\n"
                          '  cp -f "{params.parquet}" "{output.phot}"\n'
                          + ('  cp -f "{params.frostz_pq}" "{output.sed}"\n'
                             if FROSTZ_PHOTOZ else "")
                          + "fi\n")


# The tables tile_make_cat joins to the catalogue. tile_vignets reads the galaxies' colours
# in them, where the PSF has a colour term.
PHOTOMETRY_INPUTS = {
    **({"tractor": rules.tile_tractor.output.manifest}
       if TRACTOR_PHOTOMETRY else {}),
}


def _exposure_reader_env(tile):
    """What a stage exports to read the exposures' images and PSF models."""
    env = {}
    if PSF_GALAXIES_HELD_OUT:
        env["SP_PSF_GALAXIES_HELD_OUT"] = "True"
    if PSF_MODEL == "psfex" and STAR_TEST_RATIO != 20:
        env["SP_STAR_TRAIN_RATIO"] = str(STAR_TRAIN_RATIO)
    if BPZ_DIR:
        env["SP_BPZ_DIR"] = BPZ_DIR
    if BPZ_TABLE:
        env["SP_BPZ_TABLE"] = BPZ_TABLE
    if FROSTZ_PHOTOZ and CHROMATIC_PSF and tile is not None:
        env["SP_FROSTZ_SED"] = frostz_sed(tile)
    if EXPOSURE_MASKING == "weightmask":
        env["SP_EXP_MASK_RUNNER"] = "weightmask_runner"
    return env


def _tile_vignets_env(tile):
    env = _exposure_reader_env(tile)
    if PER_IMAGE_DETECTION:
        env["SP_TILE_VIGNETS_MODULES"] = f"{PSF_MODEL}_interp_runner"
        env["SP_PER_IMAGE_DETECTION"] = "True"
    elif NGMIX_WEIGHT_SOURCE == "exposure_weight":
        env["SP_VIGNET_SKIP_BKG_RMS"] = "1"
    return env


# The PSF of each exposure at each galaxy, and without per_image_detection the galaxies'
# postage stamps, which tile_ngmix otherwise cuts from the exposures itself.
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
            env=_tile_vignets_env(wc.tile),
            pre_run=[TILE_NGMIX_RANGES]),
    priority: 240
    threads: 8
    resources:
        mem_mb = lambda wc, attempt: 8000 * attempt,
    shell:
        sp_shell("tile_vignets", f"config_tile_PiViVi_{PSF_MODEL}.ini")

# Shapes, in chunks of the tile. Each writes a directory of its own, and merge_sep_cats
# finds chunks 2 to N from the path of the first.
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
            forest=forest_dir(wc.tile) if PER_IMAGE_DETECTION else None,
            env={**(_exposure_reader_env(wc.tile) if PER_IMAGE_DETECTION else {}),
                 "SP_NGMIX_CHUNK": wc.chunk, "NGMIX_N_CHUNKS": NGMIX_CHUNKS,
                 "SP_NGMIX_WEIGHT_SOURCE": NGMIX_WEIGHT_SOURCE,
                 "SP_HSC_Z_DIR": HSC_Z_DIR,
                 "SP_NGMIX_BACKEND": NGMIX_BACKEND,
                 # numba caches compiled kernels beside its source,
                 # read-only in the container: one cache per run.
                 "NUMBA_CACHE_DIR": f"{RUN_DIR}/.numba-cache"},
            # In two steps, since eval would hide the script's failure.
            pre_run=[f'ngmix_range_out=$(python {SCRIPTS}/ngmix_range.py '
                     f'--read "{NGMIX_RANGES}" --chunk {wc.chunk}) || exit 1',
                     'eval "$ngmix_range_out"']),
    priority: 20
    threads: 1
    retries: 2
    resources:
        # Peaks: numba 1.3 GB, 2.5 with z, whose coadd each chunk reads.
        mem_mb = lambda wc, attempt: attempt * (
            {"numba": 2000, "jax": 4000}[NGMIX_BACKEND] + (1500 if HSC_Z_DIR else 0))
    shell:
        sp_shell("tile_ngmix",
                 "config_tile_Ng_per_image.ini" if PER_IMAGE_DETECTION
                 else "config_tile_Ng_template.ini")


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
                 **({"SP_TRACTOR_PHOT": tractor_phot(wc.tile)}
                    if TRACTOR_PHOTOMETRY else {}),
                 **({"SP_FROSTZ_SED": frostz_sed(wc.tile)} if FROSTZ_PHOTOZ else {}),
                 **({"SP_CHROMATIC_PSF": "True"} if CHROMATIC_PSF else {}),
                 **({"SP_BPZ_DIR": BPZ_DIR, "SP_BPZ_TABLE": BPZ_TABLE}
                    if BPZ_DIR and BPZ_TABLE else {})},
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
                      "fi\n")


# --- photometry of each image -------------------------------------------------
# Fluxes and photo-z of every row of the catalogue on its own five images.
if APERTURE_CFG:

    def aperture_env():
        def commas(value):
            return value if isinstance(value, str) else ",".join(value)

        return {
            "SP_APERTURE_BAND_DIRS": commas(APERTURE_CFG["band_dirs"]),
            "SP_APERTURE_BANDS": commas(APERTURE_CFG["bands"]),
            "SP_APERTURE_DUST_MAP": str(APERTURE_CFG["dust_map"]),
            "SP_APERTURE_BUNDLE": str(APERTURE_CFG["bundle"]),
        }

    rule tile_aperture:
        input:
            cat = lambda wc: final_cat(wc.tile),
        output:
            table = f"{PROD_TILE_DIR}/aperture_phot-{{tile}}.parquet",
        params:
            pre = lambda wc: unit_pre(
                "tile_aperture", wc.tile, env=aperture_env()
            ),
        priority: 70 * int(APERTURE_CFG.get("n_workers", 1))
        threads: int(APERTURE_CFG.get("n_workers", 1))
        resources:
            mem_mb = lambda wc, attempt: 8000 * attempt,
        shell:
            THREADS_ENV
            + "{params.pre}\n"
            "set -euo pipefail\n"
            "export SP_APERTURE_N_WORKERS={threads}\n"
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
        lambda wc: [aperture_phot(wc.tile)] if APERTURE_CFG else []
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
        + (f" --aperture-param '{APERTURE_PARAM}'" if APERTURE_CFG else "") +
        f" --snapshot-json '{SNAPSHOT_JSON}'"
