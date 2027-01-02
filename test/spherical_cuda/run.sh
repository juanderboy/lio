#!/usr/bin/env bash
# Run from a fresh scratch directory with CPU pointing to a spherical CPU build.
set -eo pipefail
: "${CPU:?Set CPU to the absolute root of a built spherical LIO tree}"
: "${ARCH:?Set ARCH to the GPU compute capability, e.g. 120}"
SRC=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$SRC/../.." && pwd)
if [ -n "$(ls -A .)" ]; then echo 'Use an empty scratch directory.' >&2; exit 1; fi
source "$CPU/liohome.sh"
export LD_LIBRARY_PATH="$CPU/g2g:$CPU/lioamber:${LD_LIBRARY_PATH:-}"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE
head -3 "$ROOT/test/LIO_test/06_QMinPcharges/agua.xyz" >water.xyz
python3 "$ROOT/tools/def2_basis.py" --basis def2-tzvp H O -o basis
gfortran -O3 -fopenmp -fcheck=all -I"$CPU/lioamber/obj" "$SRC/reference.f90" -L"$CPU/lioamber" -llio-g2g -o reference
/usr/bin/time -v -o cpu.time ./reference <water.xyz | tee cpu.log
nvcc -O3 -std=c++17 -Xptxas=-v -I"$ROOT/g2g/cuda/kernels" \
    -gencode "arch=compute_${ARCH},code=sm_${ARCH}" \
    -gencode "arch=compute_${ARCH},code=compute_${ARCH}" "$SRC/probe.cu" -o probe
/usr/bin/time -v -o gpu.time ./probe | tee gpu.log
python3 "$SRC/check.py" | tee check.log
