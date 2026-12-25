# Review guidelines

## Always important
- **Science-pipeline correctness**: silent regressions in object detection, masking, star selection, PSF fitting/interpolation, ngmix metacalibration, flag semantics, or coordinate/WCS registration.
- **Blinding integrity**: never read, print, commit, or expose `*.blind.json` files or unblinded real-data science quantities.
- **ASTRA `@sc` contract compliance**: changes to scientific defaults or pinned `Values:` literals must update `astra.yaml` / `analyses/<stage>/astra.yaml` and the `committed` universe; verify `@sc` tags sit on module/class/function docstrings or module-level statements (never inside function bodies) and do not break config file formats (e.g., SExtractor `.conv` line 1).
- **Known regression hotspots**:
  - `workflow/scripts/completeness.py` `expect` counts kept in sync with stage outputs (and `tile_photometry` single `sexcat*.fits` assumption).
  - `workflow/bin/sp` safety (no destructive in-place patterns; preserve atomic replacement assumptions) and `scripts/sh/*v2.0.bash` compatibility with `sp_validation` image simulations.
  - PSF hold-out star semantics (`validation_psf-*` / `full_starcat_<run>.hdf5` 20% hold-out vs 80% fit stars).
- **Real verification**: science or workflow PRs should state what ran (container `pytest`, `sp run` + `workflow/scripts/compare_runs.py` on real tiles, and plots when a scientific quantity changes).

## How to report findings
- Cite exact `file:line` evidence and explain the concrete pipeline, scientific, or workflow failure mode.
- When the same bug or pattern appears in multiple places, call out the pattern once with all locations.
- Skip `uv.lock`, generated docs/artifacts, and style/lint nits already enforced by CI.
- Cap minor/style nits at 5 per review; prioritize scientific correctness, blinding safety, and workflow reliability.
