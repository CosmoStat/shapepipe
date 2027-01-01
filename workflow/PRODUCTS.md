# What a run writes

Everything is under the run config's `outputs.products_dir`, in each shard's `products/`. Beside
it are `COMPLETE.json`, `STATUS.json` and, for every exposure, the headers of its PSF fit and
its verdict (`psf_headers.json`, `psf_gate.json`).

| file | what it holds |
|---|---|
| `final_cat_<run>.hdf5` | the galaxies: one dataset per tile, in the group `patches/<run>` |
| `full_starcat_<run>.hdf5` | the PSF at its validation stars, one dataset per exposure in `exposures/`; the fitted stars in `psfex_stars/` |
| `npoint_`, `ntaken_`, `nexp_`, `nflagged_<run>.hsp` | maps of the exposures |
| `tiles/<prefix>/<tile>/` | each tile's own catalogue, `tractor_phot` and `frostz_sed` tables, `tile_make_cat.json`, and `tile_logs-<tile>.tar.gz` (logs and manifests of every tile step) |
| `exp/<prefix>/<exposure>/psf/<exposure>.tar` | with `shards.publish_exp: true`, the PSF models and validation catalogues of its CCDs (`scripts/persist_exp.py`) |
| `index/run_report.json` | what succeeded and what failed |

## Galaxies

The columns are those of `config/cfis/final_cat.param`; each optional stage of the run appends its own list, `final_cat_<stage>.param`.
**sp_validation's redshift bins read these columns by name, so their names and
meanings are fixed:**

| column | meaning |
|---|---|
| `OBJECT_ID` | the tile detection, 10¹² + TILE_ID·10⁶ + NUMBER |
| `FLUX_SW_<band>` | Tractor's shape-weighted flux [µJy, AB], corrected for Galactic extinction unless `photometry.dust_map` is empty; `<band>` is `u`, `g`, `r`, `i`, `z` (HSC) or `z2` (Pan-STARRS); NaN where `OK_<band>` is false |
| `FLUXERR_SW_<band>` | its 1σ error, in the same units and with the same correction: pixel noise, and the scatter that the tile's PSF leaves in its own stars' fluxes |
| `OK_<band>` | whether the band was measured for the object: at most half of the galaxy's light, by its model profile, falls on pixels without data |
| `Z_PHOT` | frostz's photo-z, the posterior median; NaN with fewer than two bands |
| `B_LN`, `V_DCR` | intrinsic r-band spectral moments of the galaxy above the Milky Way (dereddened), from frostz's posterior for three or more bands (or `{r, i}`) and from the calibrated 2D `(r_0, u - r)` lookup table for `{u, r}`-only detections; the chromatic PSF reddens them by line-of-sight `E(B-V)` when evaluating the galaxy's PSF |
| `N_POINT` | number of contributing exposures whose main-array pointing hull (CCDs 0–35, gaps filled, `exp_maps.py`) covers the row's sky position |

Each tile's `final_cat-<ID>.hdf5` also has the attributes `PHOTOMETRY_BANDS`,
the bands measured, and `PHOTOMETRY_PSF_STARS`, the stars Tractor's PSFs were
made from: a tile with none has no photometry. The columns describe the tile detection. A detection has one
row per `NGMIX_SLOT`, which repeats them, so `OBJECT_ID` alone is not unique:
`NGMIX_SLOT == 0` keeps each detection once, and (`OBJECT_ID`, `NGMIX_SLOT`)
names a row.

Galaxies are detected again on each metacalibrated image, on the whole
sky of the tile, whatever the tile detection found, which adds
(`<TYPE>` is `NOSHEAR`, `1P`, `1M`, `2P` or `2M`; the full list is
`config/cfis/final_cat_per_image.param`):

| column | meaning |
|---|---|
| `NGMIX_SLOT` | the row's place among those that share a tile object, from 0; a tile object with no galaxy nearest to it keeps one row, which no image detected |
| `RA`, `DEC` | the row's own position [deg]; the `MASK_*` columns of the UNIONS sky maps and `PRIMARY` are read there |
| `NGMIX_DETECTED_<TYPE>` | whether this image has a galaxy in the row: select on it for the image whose shapes are averaged |
| `NGMIX_RA_<TYPE>`, `NGMIX_DEC_<TYPE>` | the centre fitted on this image, on the unsheared sky [deg] |
| `NGMIX_DET_STATUS_<TYPE>`, `NGMIX_DET_NU_<TYPE>`, `NGMIX_DET_AREA_<TYPE>` | how the PSF-filtered image found it (1 with an island of its own, 2 with one that covers several outlines, 3 with one closer than 5 pixels to its outline, 4 with one on empty sky, where the outline is a disc of 2.5 pixels' radius, and a pixel in two such discs belongs to the nearer centre; -1 not found), its peak significance, and its outline's area [pixels] |
| `TILE_OBJECT_DIST` | distance [arcsec] from (`RA`, `DEC`) to the tile object whose `NUMBER` the row carries; beyond 1″ the repeated tile-object columns (`Z_PHOT`, `FLUX_*`, `MAG_AUTO`, `B_LN`, `V_DCR`) belong to another galaxy, `PSF_COLOUR_OWN` is 0, and the PSF uses the sample mean colour |

With photo-z, the catalogue has each row's own photometry on every
image (`config/cfis/final_cat_aperture.param`): `FLUX_AP_<band>_<TYPE>` and `FLUXERR_AP_<band>_<TYPE>`
[uJy], NaN where the band has no data, and `Z_PHOT_<TYPE>`.

Joint multi-band fits carry each band's matched-filter S/N (`NGMIX_SNR_R_<TYPE>`,
`NGMIX_SNR_G_<TYPE>`, `NGMIX_SNR_Z_<TYPE>`) alongside the combined `NGMIX_SNR_<TYPE>` and
calibrated sky inverse variances (`NGMIX_IVAR_R`, `NGMIX_IVAR_G`, `NGMIX_IVAR_Z`), and the
calibrated shear sample exported by `sp_validation` exposes Subaru *g*'s share of squared
S/N directly as `G_SHARE`. Early shear diagnostics show a B-mode in galaxies whose shapes
come mostly from Subaru *g*; analyses should track or cut on `G_SHARE` (or the per-band
S/N share in the uncut catalogue) while its origin is investigated.

`TILE_OBJECT_DIST` is a diagnostic: **never cut or bin on it**. The rows far
from a tile object are the galaxies the tile's one detection missed, so
dropping them selects on that detection, which does not respond to shear, and
biases the shear.

`tile_make_cat.json` counts what ngmix left out, by reason, under `epoch_cuts`: epochs
considered, Subaru stamps with too many masked pixels, epochs left out by a defect or edge
at the object's centre, failed epochs, objects left with none, patches not searched,
detections dropped, and CCDs without a PSF. The counts are of vetoes in sequence, not of
independent cuts.

## Stars

Each row of `exposures/<exp>` is a validation star: one of the 10% held out of the PSF fit,
or one that Gaia DR4 does not show to be single: `GAIA_BINARY` is 0 for the stars held out as a test, 1 for a
binary, kept out of the fit, and 2 for a star Gaia is not sure of, which counts for the PSF's shape and not for its size.
Statistics of the PSF take 0.
`HSM_*_STAR` are the star's moments; `HSM_*_PSF` are those of the PSF model without this star
(the fit without the held-out reserve); `HSM_*_PSF_GAL` those of the PSF model galaxies receive, at the
magnitude `HSM_*_PSF` is evaluated at, so that `PSF_GAL` minus `PSF` is the
pull of the reserve alone; `HSM_*_PSF_GAL_ZEROFLUX` those of the
galaxies' model in the zero-flux limit of the brighter-fatter effect, as
galaxies receive it. All are at the star's position and colour. **Do not
correlate the fitted stars' leave-one-out residuals across star pairs as if
stars were independent:** each star pulls the model at its neighbours, giving
`rho_1` the wrong sign; compute pair-out residuals from `STAR_FIT` via
`shapepipe.modules.psfex_reg_package.star_fit.rebuild_exposure_precision`.
Galaxies receive the fit to every selected star, the reserve included. Under `psf_galaxies_held_out: true` galaxies receive the fit
without the held-out stars, so `PSF_GAL` equals `PSF`. With `SP_TRUE_PSF_DIR`
both `PSF_GAL` sets are the simulation's input model, and with
`SP_GIVEN_PSF_DIR` all sets are the given model's; one that depends on flux and was written without the
galaxies' model at the reference magnitude leaves `PSF_GAL` NaN with
`HSM_FLAG_PSF_GAL` 1. A validation file without the `PSF_GAL` columns gives
its stars NaN and flag 1 in them; the merge requires the `PSF` and `STAR`
columns.

Each `.psf` file carries a
`STAR_FIT` binary table (one row per fitted star on that CCD): pixel position
(`X`, `Y`), sky position (`RA`, `DEC`), `SNR`, `MAG`, final-solve values
(`Y_G1`, `Y_G2`, `Y_T`) and diagonal noise variances (`N_G1`, `N_G2`, `N_T`)
in the focal-plane frame, `SINGLE` (0 for a star that counted for the PSF's shape
alone; statistics take 1), and the leave-one-out model shifts (`DG1_LOO`,
`DG2_LOO`, `DT_LOO`, model without star minus model with star in the
focal-plane frame). Its header stores the CCD id (`SF_CCD`), kernel name
(`SF_KERN`), shape and size kernel hyperparameters (`SF_PS0`..`SF_PS6`,
`SF_PT0`..`SF_PT6`), whether a reserve was held out (`SF_RSV`), the total
fitted star count (`SF_NSTAR`), the star-noise scale (`SF_EPS`), and the
reference PSF size in arcsec² (`SF_TREF`).

Its `STAR_SKY` image (one row per star of the CCD, held-out ones included: `X`, `Y`,
leftover sky in ADU) is what the fit took off each star's stamp. The held-out stars'
shapes (`HSM_*_STAR`) are measured without the same sky.

The PSF fit has two stages, and pair-out residuals from
`STAR_FIT` leave the two stars out of the second only. Its rho statistics
therefore need a term for the first stage, measured once per version of the
PSF model on about 80 exposures:

```bash
python -m shapepipe.modules.jax_psf_package.first_stage \
    --prior stack5 --out DIR [--part K/N] EXPOSURE...
```

It refits each exposure ten times without a tenth of its stars (3 to 10
minutes per exposure on 4 cores) and writes `DIR/first_stage.npz`, whose
`difference` is what to add to `rho_1` to `rho_5` of pairs left out, for two
stars in one exposure and in different exposures.

The same HDF5 file holds every exposure's fitted stars at `psfex_stars/<exp>`:
`X`, `Y` (CCD pixels), `RA`, `DEC` (degrees), `SNR_PSF` (NaN but for PSFEx's
models), `SNR_WIN`, `MAG_AUTO`,
`Y_G1`, `Y_G2`, `Y_T`, `N_G1`, `N_G2`, `N_T`, `DG1_LOO`, `DG2_LOO`, `DT_LOO`,
`SINGLE` and `CCD_NB`, with the exposure's kernel parameters stored as `sf_*` dataset
attributes (`sf_kernel`, `sf_p_shape`, `sf_p_size`, `sf_has_reserve`,
`sf_n_stars`, `sf_eps`, `sf_t_ref`).

## Maps of the exposures

At nside 131072. `npoint` counts the pointings that cover a pixel, gaps between CCDs filled and
the four outer CCDs 36 to 39 left out. `ntaken` counts exposures with any CCD there. `nexp`
counts those whose CCD has a validated PSF, so that `ntaken - nexp` is what the PSF cost.
`nflagged` counts flagged CCD pixels, of about 74 in a sky pixel. `tile_make_cat` queries
each tile's per-exposure fragments for bit 0 to populate the catalogue's `N_POINT` column;
nothing else in the workflow reads the merged maps.

## Publishing the survey, pixel by pixel

`workflow/scripts/publish_pixel.py` builds one order-5 pixel's galaxy and star catalogues, per-pixel exposure metadata slice, and four maps, uploads each file, and rebuilds the catalogue partition lists from VOSpace.
For local builds on a cluster without uploading to VOSpace, `workflow/scripts/build_catalog.py` runs in three stages over either a flat `products/` directory or a sharded survey run (`shard_*/COMPLETE.json`): `plan` scans completed shards once into `plan/product_index.json` and the pixel/source CSVs; `build` writes order-5 galaxy and star HATS partitions, coverage maps, and `exposure_metadata.parquet` in parallel (`--workers N`, with optional `--part K/M` sharding across Slurm jobs); and `finalize` writes `partition_info.csv`, `hats.properties` (with `source_manifest_sha256`), `dataset/_common_metadata`, `dataset/_metadata`, and `MANIFEST.json`.
Every galaxy row is keyed by `OBJECT_ID` (int64) and carries a boolean `PRIMARY` column computed by `tile_universe.primary_mask` from the tile ID and the row's position alone (`RA`, `DEC`): true when the object falls inside the tile's half-open declination band `[dec0 - 0.25°, dec0 + 0.25°)` (`dec0 = y/2 - 90`) and the circularly wrapped RA midpoint interval between grid neighbours `x - 1` and `x + 1` (pairing `x = 0` across RA 0°/360° with the row's last included tile `x_max = ceil(720 cos(dec0)) - 1`).
Every star row matches within 0.5" on the unit sphere against pre-slice `PRIMARY == True` tile detections for the pixel to carry the same nullable `int64` `OBJECT_ID` across exposures and tile overlaps (Parquet `NULL` when unmatched), while keeping `(EXP_ID, CCD_NB, SOURCE_ORDINAL)` as its per-row key.
`persist_exp.py` captures FITS header telemetry (`MJD_OBS`, `AIRMASS`, `EXPTIME`, `QRUNID`, `CRUNID`, `RUNID`, `PHOTZP`, `SPOZPMED`, weather telemetry) under `exposure_header` in `exp_persist.json` ; exposures without that key carry null header columns.
`build_hats_pixel.py` combines `exposure_header` with sky-coordinate validation-star HSM seeing (`FWHM_STAR_MEDIAN`/`P16`/`P84`/`IQR` and `FWHM_PSF_MEDIAN` in arcsec, `T_STAR_MEDIAN`/`T_PSF_MEDIAN` in arcsec², ratio-of-sums `DT_FRAC`, reduced-shear `G1_STAR_MEDIAN`/`G2_STAR_MEDIAN`/`DG1_MEAN`/`DG2_MEAN`, `N_STARS_CLEAN`, `N_CCDS_VALID`) into a write-once per-pixel slice `exposures/by_pixel/Npix=<p>.parquet`.
All overlap rows remain in the catalogue; downstream consumers select `PRIMARY == True` instead of recomputing tile overlaps from whichever tiles happen to be present.
Because `PRIMARY` is fixed by the tile grid rather than by processed neighbours, an unprocessed or abandoned tile's half of the overlap strip stays empty rather than being filled by its neighbour.
Run it with `--help` for the explicit planning lists, product paths, masks, code SHA, and VOSpace root.
Supply `--galaxy-schema-from` or `--star-schema-from` when all sources for that catalogue are abandoned and an empty pixel needs a schema.
The root and CADC credentials must already be available; publish each pixel from one place only.
`partition_info.csv` is rebuilt on every publish, and concurrent rebuilds can temporarily omit a newly uploaded pixel until the next rebuild.
Run `python workflow/scripts/index_vos.py <catalogue-root>` to rebuild `partition_info.csv`, and run `python workflow/scripts/index_vos.py --exposures <release-root>` once at release time to concatenate and deduplicate `exposures/by_pixel/Npix=*.parquet` into `<release-root>/exposure_metadata.parquet`.
The uploader checks CADC's size and MD5 before and after the temporary-node move, re-reading lagging properties with up to 60 seconds of retry waits.
A persistent mismatch fails rather than treating the file as published.
A failed publication can leave local outputs or remote temporary nodes and must be inspected before retrying; the build and upload steps refuse existing final paths.

A collaborator with a CADC proxy certificate can open a catalogue over HTTPS using lsdb and a serializable client factory:

```python
import ssl
import aiohttp
import lsdb
from upath import UPath

async def cadc_client(loop=None, certfile=None, **kwargs):
    context = ssl.create_default_context()
    context.load_cert_chain(certfile)
    return aiohttp.ClientSession(connector=aiohttp.TCPConnector(ssl=context), **kwargs)

root = UPath(
    'https://ws-cadc.canfar.net/vault/files/cfis/weak_lensing/ShapePipe/v2.0/galaxies',
    get_client=cadc_client,
    client_kwargs={'certfile': '/path/to/cadcproxy.pem'},
)
cat = lsdb.read_hats(root, columns=['XWIN_WORLD', 'YWIN_WORLD'])
```

Use the deployed CADC files endpoint for the release if it differs from this example.
The proxy needs access to the catalogue, and distributed workers need access to the certificate and client factory.
The catalogue omits an aggregate row count while it grows, so `len(cat)` is unavailable.
