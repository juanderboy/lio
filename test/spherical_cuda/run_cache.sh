#!/usr/bin/env bash
# Run in a fresh directory with CPU and ARCH set as for run.sh.
set -eo pipefail
SRC=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$SRC/../.." && pwd)
bash "$SRC/run.sh"
source "$CPU/liohome.sh"
export LD_LIBRARY_PATH="$CPU/g2g:$CPU/lioamber:${LD_LIBRARY_PATH:-}"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE
mkdir original shifted
cp water.xyz original/water.xyz
awk 'NR==2 {$2+=0.01} 1' water.xyz >shifted/water.xyz
for frame in original shifted; do
    cp basis "$frame/"
    (cd "$frame" && ../reference tiles <water.xyz >cpu.log)
done
nvcc -O3 -std=c++17 -DGPU_KERNELS=1 -I"$ROOT/g2g" -I"$ROOT/g2g/cuda/kernels" \
    -gencode "arch=compute_${ARCH},code=sm_${ARCH}" \
    -gencode "arch=compute_${ARCH},code=compute_${ARCH}" \
    "$SRC/cache.cu" "$ROOT/g2g/global_memory_pool.cpp" -lcuda -o cache
/usr/bin/time -v -o cache.time ./cache | tee cache.log
