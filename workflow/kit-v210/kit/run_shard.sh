#!/bin/bash
# Run one shard of a patch through a stack on node-local disk, inside a Slurm job.
#   run_shard.sh <stack> <patch> <shard>
# Reads V210_* from the cluster env (exported by kit/v210 submit). Copies the
# shard's tiles and exposures to $SLURM_TMPDIR, unpacks the container there, runs
# `sp run`, and syncs the compact products back to runs/<stack>/<patch>/<shard>/,
# also on Slurm's TERM before the walltime. Records exactly what it ran.
set -euo pipefail
KIT=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
stack=$1 patch=$2 shard=$3

CODE_ROOT=$V210_ROOT/code/$stack
CODE=$CODE_ROOT/shapepipe
PY=$V210_ROOT/venv/bin/python
out=$V210_ROOT/runs/$stack/$patch/$shard
SIF=$V210_ROOT/assets/$("$PY" -c "import yaml,sys;print(yaml.safe_load(open(sys.argv[1]))['container']['file'])" "$V210_REPO/stacks/$stack.yaml")
MASKS=$V210_ROOT/assets/masks
export SP_SNAKEMAKE_ENV=$V210_ROOT/venv

[[ -f "$out/COMPLETE.json" ]] && { echo "$stack/$patch/$shard already complete"; exit 0; }
mkdir -p "$out/logs"
rm -f "$out/STATUS.json"

local_root=${SLURM_TMPDIR:-/tmp}/v210_${patch}_${shard}_$$
rm -rf "$local_root"
mkdir -p "$local_root"/{tmp,cache,state,tile-store,exp-store,single_epoch,inputs}
SIF_LOCAL=$local_root/sif_sandbox

extract_psf_headers() {
    apptainer exec --cleanenv --env LR="$local_root" --env OUT="$out" --bind "$local_root" --bind "$out" "$SIF_LOCAL" python3 - <<'PY' 2>/dev/null || true
import glob, json, os
from astropy.io import fits
meta, seen = {}, set()
for pat in (os.environ["LR"] + "/products/exp/*/*/psf/*.psf",
            os.environ["LR"] + "/work/exp/*/*/output/*/psfex*runner/output/*.psf"):
    for p in sorted(glob.glob(pat)):
        parts = os.path.basename(p).replace(".psf", "").split("-")
        if len(parts) < 2:
            continue
        key = f"{parts[-2]}-{parts[-1]}"
        if key in seen:
            continue
        seen.add(key)
        with fits.open(p) as h:
            hdr = h[1].header
            meta[key] = {k: hdr.get(k) for k in (
                "POLDEG1", "ACCEPTED", "CHI2", "PSF_FWHM", "FPEB_DEG", "FPEB_NL", "FPEB_NQ",
                "FPEB_W1", "FPEB_W2", "FPEB_NCC", "REG_MODE", "REG_LAM", "REG_FP",
                "RSV_N", "RSV_DG", "RSV_DT", "RSV_OK") if hdr.get(k) is not None}
if meta:
    with open(os.environ["OUT"] + "/psf_headers.json", "w") as f:
        json.dump(meta, f)
PY
}

sync_back() {
    mkdir -p "$out/single_epoch" "$out/products"
    rsync -rlt --no-p --no-g --chmod=Dug+rwx,Do-rwx,Fug+rw,Fo-rwx \
        "$local_root/single_epoch/" "$out/single_epoch/" 2>/dev/null || true
    # Raw per-exposure products (products/exp/, ~1 GB per shard) stay behind.
    rsync -rlt --no-p --no-g --chmod=Dug+rwx,Do-rwx,Fug+rw,Fo-rwx --exclude 'exp/' \
        "$local_root/products/" "$out/products/" 2>/dev/null || true
    [[ -d "$SIF_LOCAL" ]] && extract_psf_headers
    [[ -n "${V210_GROUP:-}" ]] && chgrp -R "$V210_GROUP" "$out" 2>/dev/null || true
}

status() {  # status <exit code> <partial: true|false>
    local nfinal n1ep nexpected
    nfinal=$(find "$out/products/tiles" -name 'final_cat-*.hdf5' 2>/dev/null | wc -l)
    n1ep=$(find "$out/single_epoch" -name '*.fits' 2>/dev/null | wc -l)
    nexpected=$(grep -c . "$out/tiles.txt")
    printf '{"exit_code": %d, "partial": %s, "seconds": %d, "cores": %d, "mem_mb": %d, "n_final_tiles": %d, "n_expected_tiles": %d, "n_1ep_files": %d, "node": "%s", "job": "%s", "cluster": "%s"}\n' \
        "$1" "$2" $(($(date +%s) - start)) "$ncores" "$mem_mb" "$nfinal" "$nexpected" "$n1ep" \
        "$(hostname -s)" "${SLURM_JOB_ID:-}" "$V210_CLUSTER" > "$out/STATUS.json"
    if [[ "$1" -eq 0 && "$nfinal" -eq "$nexpected" ]]; then cp "$out/STATUS.json" "$out/COMPLETE.json"; fi
}

SP_PID=""
on_signal() {
    echo "[$shard] caught signal at $(date), stopping sp and syncing partial outputs" >&2
    if [[ -n "$SP_PID" ]] && kill -0 "$SP_PID" 2>/dev/null; then
        kill -TERM "$SP_PID" 2>/dev/null || true
        for _ in $(seq 1 30); do kill -0 "$SP_PID" 2>/dev/null || break; sleep 1; done
        kill -KILL "$SP_PID" 2>/dev/null || true
    fi
    sync_back
    status 143 true
    rm -rf "$local_root"
    exit 143
}
trap on_signal TERM INT

set +u
type module >/dev/null 2>&1 || source /cvmfs/soft.computecanada.ca/config/profile/bash.sh
module load $V210_MODULES
set -u
export TMPDIR=$local_root/tmp APPTAINER_TMPDIR=$local_root/tmp APPTAINER_CACHEDIR=$local_root/cache XDG_CACHE_HOME=$local_root/cache
export SP_STATE_DIR=$local_root/state SP_MISSING_THRESHOLD=0
ncores=${V210_SHARD_CPUS:-${SLURM_CPUS_PER_TASK:-32}}
if [[ -n "${V210_SHARD_MEM_GB:-}" ]]; then
    mem_mb=$((V210_SHARD_MEM_GB * 1024))
else
    mem_mb=$(($(awk '/MemTotal/ {print int($2/1024)}' /proc/meminfo) * 90 / 100 / ${V210_SHARDS_PER_JOB:-1} - ${V210_TMP_RESERVE_GB:-0} * 1024))
fi
start=$(date +%s)

cp "$out/tiles.txt" "$local_root/tiles.txt"
"$PY" "$KIT/kit.py" localize "$out/tiles.txt" "$local_root/inputs"
apptainer build --sandbox "$SIF_LOCAL" "$SIF" > "$out/logs/unpack.log" 2>&1

# What this shard ran: the stack record from setup, plus the live code state.
cp "$CODE_ROOT/STACK.json" "$out/STACK.json"
git -C "$CODE" rev-parse HEAD > "$out/COMMIT"
git -C "$CODE" status --short > "$out/GIT_STATUS"

# `machine: nibi` names the workflow's executor profile, not the cluster.
cat > "$out/config.yaml" <<YAML
run: ${stack}_${patch}_${shard}
machine: nibi
input_type: data
retrieve: symlink
container: $SIF_LOCAL
tile_list: $local_root/tiles.txt
inputs: {tiles: $local_root/inputs/tiles, exposures: $local_root/inputs/exposures, catalogues: $local_root/inputs/catalogues, masks: $MASKS}
outputs: {run_dir: $local_root/work, products_dir: $local_root/products, index_db: $local_root/products/index/run_index.sqlite}
tile_store_root: $local_root/tile-store
persist_exp: [star_selection, star_train, star_test, star_stats, psf_model, psfex_cat]
clean: false
clean_tiles: false
YAML
"$PY" -c "import yaml,sys;print(yaml.safe_dump(yaml.safe_load(open(sys.argv[1]))['config'], sort_keys=False), end='')" \
    "$V210_REPO/stacks/$stack.yaml" >> "$out/config.yaml"

binds="--cleanenv --env OMP_NUM_THREADS=1 --env OPENBLAS_NUM_THREADS=1 --env MKL_NUM_THREADS=1 --env MALLOC_ARENA_MAX=2"
binds+=" --env PYTHONPATH=$SP_STATE_DIR/code/src:$CODE_ROOT/extra_site"
binds+=" --env SP_EXP_STORE=$local_root/exp-store --env SP_SINGLE_EPOCH_DIR=$local_root/single_epoch"
binds+=" --home $HOME --bind $CODE_ROOT --bind $MASKS --bind $local_root --bind $local_root/tile-store:/local/scratch"

rc=0
SP_CONTAINER=$SIF_LOCAL "$CODE/workflow/bin/sp" run -c "$out/config.yaml" \
    --executor local --cores "$ncores" --local-cores "$ncores" --resources "mem_mb=$((mem_mb * 88 / 100))" \
    --apptainer-args "$binds" \
    --set-threads exp_split=4 exp_psf=2 tile_merge_headers=1 \
    --set-resources 'exp_psf:mem_mb=8000*attempt' "tile_ngmix:mem_mb=${V210_NGMIX_MEM_MB:-14000}*attempt" \
    > "$out/logs/pipeline.log" 2>&1 &
SP_PID=$!
wait "$SP_PID" || rc=$?
SP_PID=""

sync_back
status "$rc" false
# V210_KEEP_WORK=1 keeps the shard's work tree and tile store (ngmix-stage inputs:
# vignette stores, tile catalogues, headers) under $out/work_keep/ for reruns of a stage.
if [[ -n "${V210_KEEP_WORK:-}" ]]; then
    mkdir -p "$out/work_keep"
    rsync -rlt --no-p --no-g "$local_root/work" "$local_root/tile-store" "$local_root/inputs" "$out/work_keep/" 2>/dev/null || true
fi
rm -rf "$local_root"
echo "[$shard] finished rc=$rc in $(($(date +%s) - start))s: $(cat "$out/STATUS.json")"
exit "$rc"
