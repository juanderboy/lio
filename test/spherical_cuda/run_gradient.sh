#!/usr/bin/env bash
# Run in a new folder with the same environment as run_density.sh.
set -eo pipefail
SRC=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$SRC/../.." && pwd)
bash "$SRC/run_density.sh"
source "$CPU/liohome.sh"
export LD_LIBRARY_PATH="$CPU/g2g:$CPU/lioamber:${LD_LIBRARY_PATH:-}"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE
# Build the current reference module in the scratch directory so the optional
# Becke diagnostic is available even with an older spherical CPU build.
gfortran -O3 -fopenmp -I"$CPU/lioamber/obj" "$ROOT/lioamber/spherical/shell_gradient.f90" \
    "$SRC/gradient_reference.f90" -L"$CPU/lioamber" -llio-g2g -o gradient_reference
nvcc -O3 -std=c++17 -DGPU_KERNELS=1 -DFULL_DOUBLE=0 -I"$ROOT/g2g" -I"$ROOT/g2g/cuda/kernels" \
    -gencode "arch=compute_${ARCH},code=sm_${ARCH}" \
    -gencode "arch=compute_${ARCH},code=compute_${ARCH}" \
    "$SRC/gradient.cu" "$ROOT/g2g/global_memory_pool.cpp" -lcuda -lcublas -o gradient
for system in water s4 sh57; do
    if [ ! -d "$system" ]; then continue; fi
    (
        cd "$system"
        mode=density
        if [ "$system" = sh57 ]; then mode=dzvp; fi
        ../gradient_reference "$mode" <geometry | tee gradient_cpu.log
        for policy in 2 1 0; do
            ../gradient "$policy" | tee "gradient_$policy.log"
            cp gpu_gradient.bin "policy_$policy.bin"
        done
        ../gradient 2 direct | tee gradient_direct.log
        cp gpu_gradient.bin direct.bin
        python3 "$SRC/check_gradient.py" | tee gradient_check.log
    )
done
