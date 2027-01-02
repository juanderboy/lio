"""Compare LIO and CUDA on the same water grid, including a shared d contraction."""
from pathlib import Path
import subprocess

import numpy as np
from pyscf import gto

with open("input.bin", "rb") as stream:
    n, nao, ns = map(int, np.fromfile(stream, "i4", 3))
    points = np.fromfile(stream, "f8", 3*n).reshape(n, 3)
    records = []
    for _ in range(ns):
        l, first, np_, nc = map(int, np.fromfile(stream, "i4", 4))
        rows = (l+1)*(l+2)//2
        records.append((l, first, np.fromfile(stream, "f8", 3),
                        np.fromfile(stream, "f8", np_),
                        np.fromfile(stream, "f8", nc*np_).reshape(nc, np_),
                        stream.read(rows*(12+8*(2*l+1)))))
    assert not stream.read()

assert {row[0] for row in records} == {0, 1, 2, 3}
xyz = np.loadtxt("water.xyz")
atoms = [(int(row[0]), row[1:]/0.529177210903) for row in xyz]
mol = gto.M(atom=atoms, unit="Bohr", basis="def2-tzvp", verbose=0, parse_arg=False)
cpu = np.fromfile("cpu.bin", "f8").reshape(10, nao, n)
independent = mol.eval_gto("GTOval_sph_deriv2", points).transpose(0, 2, 1)
np.testing.assert_allclose(cpu, independent, rtol=2e-11, atol=2e-11)
print("CPU vs PySCF maximum", np.max(abs(cpu-independent)))


def check(folder, ref, verbose=False):
    for name, dtype, tol in [("double", "f8", 2e-11), ("rounded", "f4", 1e-7),
                             ("mixed", "f4", 3e-6)]:
        values = np.fromfile(folder/(name+".bin"), dtype).reshape(ref.shape)
        assert np.isfinite(values).all() and np.isfinite(ref).all()
        np.testing.assert_allclose(values, ref, atol=tol, rtol=tol)
        if verbose:
            for key, group in [("value", slice(1)), ("gradient", slice(1, 4)),
                               ("hessian", slice(4, 10))]:
                err = abs(values[group]-ref[group])
                print(name, key, "max", err.max(), "rms", np.sqrt(np.mean(err**2)),
                      "scaled", (err/(1+abs(ref[group]))).max())


check(Path("."), cpu, True)
# Water has two separate oxygen d contractions. Pack both on a shared
# primitive list and add 1/4 of the first to the second by linearity.
i = next(i for i, row in enumerate(records) if row[0] == 2)
l, start, center, a, ca, transform = records[i]
lb, other, origin, b, cb, tr = records[i+1]
assert lb == l and other == start+5 and tr == transform
np.testing.assert_array_equal(center, origin)
coef = np.zeros((2, len(a)+len(b)))
coef[0, :len(a)] = ca[0]
coef[1, :len(a)] = ca[0]/4
coef[1, len(a):] = cb[0]
records[i:i+2] = [(l, start, center, np.r_[a, b], coef, transform)]
for count in (1, 128, 129):
    folder = Path(f"tail_{count}")
    folder.mkdir(exist_ok=True)
    with (folder/"input.bin").open("wb") as stream:
        np.array([count, nao, len(records)], "i4").tofile(stream)
        points[-count:].tofile(stream)
        for degree, first, center, alpha, weights, trans in records:
            np.array([degree, first, len(alpha), len(weights)], "i4").tofile(stream)
            for array in (center, alpha, weights):
                array.tofile(stream)
            stream.write(trans)
    subprocess.run([Path("probe").resolve()], cwd=folder, check=True, stdout=subprocess.DEVNULL)
    ref = cpu[:, :, -count:].copy()
    ref[:, other:other+5] += ref[:, start:start+5]/4
    check(folder, ref)
print("Shared contractions and 1, 128, 129 points passed.")
