#!/usr/bin/env bash
# Run from an empty scratch directory. Only the two scratch trees are edited.
set -eo pipefail
: "${ARCH:?Set ARCH to the compute capability without a decimal point}"
src=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$src/../../.." && pwd)
test -z "$(ls -A .)" || { echo "Use an empty directory" >&2; exit 1; }
mkdir base pilot
git -C "$root" archive HEAD | tar -x -C base
for tree in base pilot; do
    if [ "$tree" = pilot ]; then
        cp -a base/. pilot/
        python3 "$src/overlay.py"
        echo 'LIBS += -L. -lpilot' >>pilot/lioamber/Makefile.options
        nvcc -O3 -std=c++17 -DGPU_KERNELS=1 -DFULL_DOUBLE=0 -Ipilot/g2g \
            -Ipilot/g2g/cuda/kernels -gencode "arch=compute_$ARCH,code=sm_$ARCH" \
            -gencode "arch=compute_$ARCH,code=compute_$ARCH" -Xcompiler -fPIC -shared \
            "$src/pilot.cu" pilot/g2g/global_memory_pool.cpp -lcuda -lcublas \
            -o pilot/lioamber/libpilot.so >cuda.log 2>&1
    else
        sed -i '/nb=min(4096,size(weights))/i\      print *, "Effective thresholds",told,etold' base/lioamber/spherical/spherical_cpu.f90
    fi
    (
        source "$tree/liohome.sh"
        make -C "$tree" -j6 cpu=1 cuda=0 spherical=1 precision=1 cpu_precision=1 liosolo >"$tree.log" 2>&1
    )
done
python3 "$src/check.py"
