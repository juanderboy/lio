#!/usr/bin/env bash
# As for run_cache.sh, start in a fresh directory with CPU and ARCH set.
set -eo pipefail
: "${CPU:?Set CPU to a built spherical CPU tree}"
: "${ARCH:?Set ARCH to the compute capability without a decimal point}"
SRC=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$SRC/../.." && pwd)
if [ -n "$(ls -A .)" ]; then echo 'Use an empty scratch directory.' >&2; exit 1; fi
source "$CPU/liohome.sh"
export LD_LIBRARY_PATH="$CPU/g2g:$CPU/lioamber:${LD_LIBRARY_PATH:-}"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE
gfortran -O3 -fopenmp -fcheck=all -I"$CPU/lioamber/obj" "$SRC/reference.f90" \
    -L"$CPU/lioamber" -llio-g2g -o reference
nvcc -O3 -std=c++17 -DGPU_KERNELS=1 -DFULL_DOUBLE=0 -I"$ROOT/g2g" -I"$ROOT/g2g/cuda/kernels" \
    -gencode "arch=compute_${ARCH},code=sm_${ARCH}" \
    -gencode "arch=compute_${ARCH},code=compute_${ARCH}" \
    "$SRC/density.cu" "$ROOT/g2g/global_memory_pool.cpp" -lcuda -lcublas -o density
mkdir water s4
{ echo 3; head -3 "$ROOT/test/LIO_test/06_QMinPcharges/agua.xyz"; } >water/geometry
cat >s4/geometry <<'DATA'
4
16 1.393971 0.052292 -0.834259
16 0.878184 -1.750955 -0.042655
16 -1.393971 1.333984 0.834259
16 0.363456 1.750955 -0.014147
DATA
cases=(water s4)
if [ -n "${SH57_DIR:-}" ]; then
    mkdir sh57
    cp "$SH57_DIR/geometry" "$SH57_DIR/density.bin" sh57/
    cases+=(sh57)
fi
for system in "${cases[@]}"; do
    (
        cd "$system"
        if [ "$system" = sh57 ]; then
            mode=dzvp
        else
            mode=density
            python3 "$ROOT/tools/def2_basis.py" --basis def2-tzvp H O S -o basis
            python3 "$SRC/sap_density.py"
        fi
        ../reference "$mode" <geometry | tee cpu.log
        for policy in 2 1 0; do
            ../density "$policy" | tee "gpu_$policy.log"
            if [ "$policy" = 2 ]; then
                python3 "$SRC/check_density.py" | tee check.log
                cp gpu_vxc.bin default_vxc.bin
                cp gpu.bin default.bin
                cp gpu_projected.bin default_proj.bin
            else
                cmp default_vxc.bin gpu_vxc.bin
                cmp default.bin gpu.bin
                cmp default_proj.bin gpu_projected.bin
            fi
        done
    )
done
