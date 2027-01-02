"""Explicit XC gradient checks in Eh/bohr, with spin matrices held fixed."""
from pathlib import Path
import subprocess
import numpy as np

xyz = np.loadtxt("geometry", skiprows=1)
nat = len(xyz)


def read(name):
    result = np.fromfile(name, "f8").reshape(2, nat, 3)
    assert np.isfinite(result).all()
    return np.concatenate((result, result.sum(axis=0, keepdims=True)))


cpu = read("gradient.bin")
gpu = read("policy_2.bin")
for name, ref, test in zip(("basis+moving grid", "Becke", "XC"), cpu, gpu):
    delta = test - ref
    residual = abs(test.sum(axis=0)).max()
    print(name, "max", abs(delta).max(), "rms", np.sqrt(np.mean(delta**2)),
          "translation", residual)
    assert abs(delta).max() < 2e-6 and residual < 1e-10
for name in ("policy_1.bin", "policy_0.bin", "direct.bin"):
    candidate = read(name)
    print(name, "max vs auto", abs(candidate-gpu).max())
    np.testing.assert_allclose(candidate, gpu, rtol=0, atol=1e-10)

# Independent energy derivative. Regenerate the physical grid at +/- h, with
# the same AO density coefficients. No SCF, and no overwritten center fixture.
atom, axis = np.unravel_index(abs(cpu[2]).argmax(), cpu[2].shape)
mode = "density"
if nat == 57:
    mode = "dzvp"
    atom = np.flatnonzero(xyz[:, 0] == 26)[0]
    axis = abs(cpu[2, atom]).argmax()
folder = Path("displaced")
folder.mkdir(exist_ok=True)
for name in ("basis", "density.bin"):
    if Path(name).exists() and not (folder/name).exists():
        (folder/name).symlink_to(Path(name).resolve())
step = 1e-4
energies = []
for sign in (1, -1):
    coords = xyz.copy()
    coords[atom, axis+1] += sign*step*0.529177210903
    text = str(nat) + "\n" + "".join("%d %.17g %.17g %.17g\n" % tuple(r) for r in coords)
    result = subprocess.run([Path("../reference").resolve(), mode], cwd=folder,
                            input=text, capture_output=True, text=True, check=True)
    energies.append(float(result.stdout.split("CPU XC energy and seconds")[1].split()[0]))
fd = (energies[0]-energies[1])/(2*step)
print("central difference", atom+1, "xyz"[axis], fd, "CUDA", gpu[2, atom, axis])
assert abs(gpu[2, atom, axis]-fd) < 2e-6
