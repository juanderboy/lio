#!/usr/bin/env bash
# Run from an empty scratch directory. Only the two scratch trees are edited.
set -eo pipefail
: "${ARCH:?Set ARCH to the compute capability without a decimal point}"
src=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$src/../../.." && pwd)
test -z "$(ls -A .)" || { echo "Use an empty directory" >&2; exit 1; }
extra=()
case "$*" in
    "") ;;
    --attraction) extra=("$src/attraction.cu") ;;
    --pair-gradient) extra=("$src/attraction.cu" -DSPHERICAL_PAIR_GRADIENT) ;;
    *) echo "Usage: bash run.sh [--attraction|--pair-gradient]" >&2; exit 2 ;;
esac
mkdir base pilot
git -C "$root" archive HEAD | tar -x -C base
for tree in base pilot; do
    if [ "$tree" = pilot ]; then
        cp -a base/. pilot/
        python3 "$src/overlay.py"
        if [ "${#extra[@]}" -gt 0 ]; then
            python3 "$src/attraction.py"
            if [ "$1" = --pair-gradient ]; then
                python3 "$src/pairs.py"
            fi
        fi
        echo 'LIBS += -L. -lpilot' >>pilot/lioamber/Makefile.options
        nvcc -O3 -std=c++17 -DGPU_KERNELS=1 -DFULL_DOUBLE=0 -Ipilot/g2g \
            -Ipilot/g2g/cuda/kernels -gencode "arch=compute_$ARCH,code=sm_$ARCH" \
            -gencode "arch=compute_$ARCH,code=compute_$ARCH" -Xcompiler -fPIC -shared \
            "$src/pilot.cu" "${extra[@]}" pilot/g2g/global_memory_pool.cpp -lcuda -lcublas \
            -o pilot/lioamber/libpilot.so >cuda.log 2>&1
    else
        sed -i '/nb=min(4096,size(weights))/i\      print *, "Effective thresholds",told,etold' base/lioamber/spherical/spherical_cpu.f90
    fi
    (
        source "$tree/liohome.sh"
        make -C "$tree" -j6 cpu=1 cuda=0 spherical=1 precision=1 cpu_precision=1 liosolo >"$tree.log" 2>&1
    )
done
python3 "$src/check.py" "$@"
if [ "${#extra[@]}" -gt 0 ]; then
    source pilot/liohome.sh
    export LD_LIBRARY_PATH="$LIOHOME/lioamber:$LIOHOME/g2g:${LD_LIBRARY_PATH:-}"
    export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1
    gfortran -O3 -fopenmp -fcheck=all -I"$LIOHOME/lioamber/obj" "$src/check_attraction.f90" \
        -L"$LIOHOME/lioamber" -llio-g2g -o check_attraction
    ./check_attraction
fi
if [ "${1:-}" = --pair-gradient ]; then
    bash "$src/check_pairs.sh"
fi
