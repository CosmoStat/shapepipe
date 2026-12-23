#!/bin/bash
# Portability check of the JAX engines on one GPU:
#   ngmix_gpu_check.sh <shapepipe checkout> <container> <CUDA jaxsite>
# nvidia-smi, every engine on the GPU against the CPU, ngmix's JAX engine
# against stock, then its device rate.
module load apptainer/1.4.5 2>/dev/null || module load apptainer
W=$1 SIF=$2 JAX=$3
nvidia-smi -L
run() {
  apptainer exec --nv --cleanenv --env OMP_NUM_THREADS=1 --env OPENBLAS_NUM_THREADS=1 \
    --env PYTHONPATH=$W/src:$JAX --env XLA_PYTHON_CLIENT_PREALLOCATE=false \
    --bind $W --bind $JAX $SIF bash -c "cd $W && $*"
}
run python -m pytest tests/module/test_jax_cpu_gpu_parity.py \
    tests/module/test_ngmix_jax_backend.py -o addopts= -q -p no:cacheprovider
run python scripts/python/ngmix_jax_bench.py 4096 512 &
sleep 60; nvidia-smi --query-gpu=name,utilization.gpu,memory.used --format=csv
wait
