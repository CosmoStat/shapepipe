#!/bin/bash
# One Slurm job: run its shards side by side and forward Slurm's TERM to each.
#   run_job.sh <stack> <patch> <shard> [<shard> ...]
set -uo pipefail
# Slurm runs a copy of this script from its spool, so the kit is found from the repo.
KIT=$V210_REPO/kit
stack=$1 patch=$2
shift 2
pids=()
for shard in "$@"; do
    bash "$KIT/run_shard.sh" "$stack" "$patch" "$shard" &
    pids+=($!)
done
trap 'kill -TERM "${pids[@]}" 2>/dev/null; wait' TERM INT
rc=0
for p in "${pids[@]}"; do
    wait "$p" || rc=$?
done
exit "$rc"
