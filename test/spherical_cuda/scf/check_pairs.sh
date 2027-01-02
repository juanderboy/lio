#!/usr/bin/env bash
# Run from the scratch directory populated by run.sh --pair-gradient.
set -eo pipefail
src=$(cd "$(dirname "$0")" && pwd)
for tree in base pilot; do
    (
        source "$tree/liohome.sh"
        export LD_LIBRARY_PATH="$LIOHOME/lioamber:$LIOHOME/g2g:${LD_LIBRARY_PATH:-}"
        export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE
        mkdir "pairs_$tree"
        cd "pairs_$tree"
        cp ../basis .
        driver="$LIOHOME/lioamber/spherical/shell_gradient.f90"
        test "$(grep -c 'after_pairs=omp_get_wtime()' "$driver")" = 1
        sed '/after_pairs=omp_get_wtime()/a\      return' "$driver" >pairs.f90
        libs=()
        if [ "$tree" = pilot ]; then libs=(-lpilot); fi
        gfortran -O3 -fopenmp -fexternal-blas -fcheck=bounds -I"$LIOHOME/lioamber/obj" \
            pairs.f90 "$src/check_pairs.f90" -L"$LIOHOME/lioamber" -llio-g2g "${libs[@]}" -lopenblas -o check_pairs
        ./check_pairs >pairs.log
    )
done
grep -q "CUDA gradient pairs" pairs_pilot/pairs.log
python3 - <<'PY'
import numpy as np
a, b = [np.fromfile(f"pairs_{tree}/pairs.bin", dtype="f8") for tree in ("base", "pilot")]
counts = np.array([3, 4, 128, 129, 260])
assert a.size == b.size == 3 * counts.sum()
assert np.isfinite(a).all() and np.isfinite(b).all()
for g in np.split(abs(a-b).reshape(-1, 3), counts.cumsum()[:-1]):
    print("Sites", len(g), "max abs QM", g[:3].max(), "MM", g[3:].max(initial=0.))
np.testing.assert_allclose(a, b, rtol=0, atol=1e-10)
PY
