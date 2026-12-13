# The run kit

Takes CFIS r-band tiles from CADC pixels to ShapePipe final catalogues under one
locked stack, the same way on any Alliance cluster. Everything a cluster differs
in is in `clusters/<cluster>.env`; everything a catalogue row depends on is in
`stacks/<stack>.yaml`. One entry point:

```bash
kit/v210 <cluster> [--stack stack-1] <verb> [args]
```

| verb | where | what |
|---|---|---|
| `setup` | login node | builds the Snakemake venv, fetches the stack's container, wheels and masks from the CADC vault and checks each sha256, checks out every repo at its pinned commit, writes `code/<stack>/STACK.json` |
| `stage <patch>` | login node | fetches `patches/<patch>/tiles.txt`'s tiles, then each tile's exposures (read from its header), with `V210_STAGE_STREAMS` parallel HTTPS streams; resumes from whatever exists; writes `patches/<patch>/exposures.json` |
| `submit <patch> [--shards s,..] [--dry-run]` | login node | splits the patch into shards of `V210_SHARD_TILES` contiguous tiles and submits every shard that is staged, unfinished and not queued; rerun it to pick up shards staged since |
| `report <patch> [-v]` | anywhere | per-shard state, core-hours, CPU-hours and peak memory from `sacct`; writes `results/<stack>/<patch>/cost-<cluster>.json` |
| `collect <patch>` | login node | copies the compact products of complete shards into `collected/<stack>/<patch>/` with `MANIFEST.sha256` and `manifest.json` |
| `parity summarize\|compare` | login node | the cross-cluster check below |

Everything is written under `V210_ROOT`:

```
V210_ROOT/
  venv/                         Snakemake environment (`sp run` runs on the host)
  assets/                       the container SIF, wheels, masks/ (sha256-checked)
  code/<stack>/                 shapepipe, sp_validation, shear_psf_leakage, cs_util, metacal, weightmask
                                at the pinned commits; extra_site/ (wheels + metacal, put on PYTHONPATH);
                                STACK.json (what setup verified)
  inputs/{tiles,catalogues,exposures}/   staged pixels, shared by all patches
  runs/<stack>/<patch>/shard_NNN/        one shard's run record and compact products
  collected/<stack>/<patch>/             what leaves the cluster
```

Each shard directory records what it ran: `STACK.json` (stack id, commits and
dirty flags, asset hashes, config), `COMMIT`, `GIT_STATUS`, `config.yaml`,
`STATUS.json` (exit code, seconds, cores, memory, node, job), `COMPLETE.json`
when every tile produced a final catalogue, `logs/pipeline.log`. Nothing is
refused: a mismatch shows up in the record.

## Bringing up a new cluster

1. **CADC proxy** at `~/.ssl/cadcproxy.pem`, valid (`openssl x509 -in ~/.ssl/cadcproxy.pem -noout -enddate`). Cail makes it with the CADC login; never copy one between machines.
2. **`clusters/<cluster>.env`**: copy `clusters/fir.env` and change what differs: `V210_ROOT` (scratch, or project if scratch is full; inputs for a 215-tile patch are ~250 GB and ~2k files), `V210_GROUP`, `V210_ACCOUNTS` (full account names as `sbatch -A` takes them), the shard shape, `V210_MODULES` (an `apptainer` module), `V210_PYTHON_MODULE`. On a whole-node cluster set `V210_SHARD_MEM_GB=` (empty) and `V210_SHARDS_PER_JOB` so the shards fill a node; where `$SLURM_TMPDIR` is a RAM disk (Trillium), `V210_TMP_RESERVE_GB` keeps that much memory per shard back from the pipeline; put flags like `--nodes=1` in `V210_SBATCH_EXTRA`.
3. **`kit/v210 <cluster> setup`**. It needs internet from the login node (GitHub over HTTPS, PyPI or the wheelhouse, and the CADC vault). A container or mask you already have with the pinned sha256 can be placed in `V210_ROOT/assets/` (masks in `assets/masks/`) beforehand: setup hashes it instead of downloading. The vault copies are at `vos:cfis/weak_lensing/ShapePipe/containers/` (SIF, wheels) and `vos:cfis/weak_lensing/ShapePipe/masks/` (masks).
4. **Parity**: `kit/v210 <cluster> stage parity`, `submit parity`, wait, `collect parity`, `parity summarize`, `parity compare`. The verdict is `bitwise-identical`, `statistically identical` (columns differ but every shape statistic's mean agrees within 3σ per tile), or `DIFFERENT`; the list of differing columns says where to look. A `DIFFERENT` verdict stops the cluster until it is understood.
5. **A patch**: `stage <patch>` (hours; run it under `nohup` or `tmux`, it resumes), `submit <patch>` as soon as some shards are staged and again when staging ends, `report <patch>`, then `collect <patch>` and ship `collected/<stack>/<patch>/` to Fir's `/scratch/cdaley/v2-1-0-edge/collected/<stack>/<patch>/` (Globus, scratch VOSpace, or rsync over the tailnet where it runs unattended).

Commit `clusters/<cluster>.env`, `patches/<patch>/exposures.json` and `results/` to this repository as they change.

## Shards

A shard is `V210_SHARD_TILES` tiles, contiguous on the sky (ordered by Dec index, then RA index), run on node-local disk in one `sp run`. The exposure steps (PSFEx, the focal-plane regulariser, star selection) are per exposure, so a tile's catalogue does not depend on which shard it is in. On Fir, a 3-tile shard took 2.0 ± 0.3 h on 28 cores with ~240 GB peak memory in the blitz (about 21 allocated core-hours and 9 CPU-hours per tile); ngmix's memory, not cores, sets the shape. Exposure steps repeat for exposures shared between shards, so bigger shards waste less.

The job copies the shard's inputs and unpacks the container onto `$SLURM_TMPDIR`, runs `sp run --executor local`, and syncs back `products/` (minus raw per-exposure products), `single_epoch/` and `psf_headers.json`, also on the TERM Slurm sends 3 minutes before the walltime. A failed or timed-out shard is resubmitted from scratch by the next `submit`.

## The parity reference

`patches/parity` is the blitz's `shard_00` (tiles 202.273 203.273 204.272 204.273 205.272 206.272). `results/<stack>/parity/reference.json` is Fir's summary of it: per tile, the row count and a hash of every final-catalogue and single-epoch column, shape-column statistics, and the PSF header values per exposure-CCD (`kit/parity.py` says exactly what). `compare-<cluster>.json` beside it is each cluster's comparison.
