"""Run paired LIOsolo calculations in the scratch trees built by run.sh."""
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

import numpy as np

root = Path.cwd()
water = (root / "base/test/LIO_test/06_QMinPcharges/agua.xyz").read_text().splitlines()[:3]
s4 = """16 1.393971 0.052292 -0.834259
16 0.878184 -1.750955 -0.042655
16 -1.393971 1.333984 0.834259
16 0.363456 1.750955 -0.014147""".splitlines()
moved = water.copy()
moved[0] = "8 -0.409000 0.055500 -0.391000"
subprocess.run([sys.executable, "base/tools/def2_basis.py", "--basis", "def2-tzvp",
                "H", "O", "S", "-o", "basis"], check=True)


def run(tree, case, frames):
    home = root / tree
    path = root / f"{tree}_{case}"
    path.mkdir()
    shutil.copy("basis", path)
    spin = "charge=-1,open=t,nunp=1" if case == "s4" else "charge=0,open=f,nunp=0"
    extra = ""
    if case == "frames":
        extra = ",shell_frames=3,shell_save='last.bin'"
    if case == "restart":
        extra = ",shell_restart='last.bin'"
        shutil.copy(root / f"{tree}_frames/last.bin", path)
    (path / "lio.in").write_text(
        "&lio iexch=9,rmax=16,rmaxs=5,spherical=t,shell_local=t,int_basis=f,"
        f"basis_set='basis',natom={len(frames[0])},{spin},igrid=3,igrid2=3,"
        f"nmax=150,ndiis=15,told=1.d-6,etold=1.d-6,conver_method=2,writeforces=t{extra} /\n")
    with (path / "geom.xyz").open("w") as stream:
        for atoms in frames:
            if len(frames) > 1:
                print(len(atoms), "frame", sep="\n", file=stream)
            print(*atoms, sep="\n", file=stream)
    env = dict(os.environ, LIOHOME=str(home), OMP_NUM_THREADS="4", OPENBLAS_NUM_THREADS="1",
               OMP_DYNAMIC="FALSE", OMP_MAX_ACTIVE_LEVELS="1", LIO_SCF_PROFILE="1",
               LD_LIBRARY_PATH=f"{home}/g2g:{home}/lioamber:" + os.getenv("LD_LIBRARY_PATH", ""))
    with (path / "out").open("w") as out:
        subprocess.run(["/usr/bin/time", "-v", "-o", "time", home / "liosolo/liosolo",
                        "-i", "lio.in", "-c", "geom.xyz"], cwd=path, env=env,
                       stdout=out, stderr=subprocess.STDOUT, check=True)
    log = (path / "out").read_text()
    thresholds = [line.split()[-2:] for line in log.splitlines() if "Effective thresholds" in line]
    np.testing.assert_array_equal(np.asarray(thresholds, float), np.full((len(frames), 2), 1e-6))
    if tree == "pilot" and len(sys.argv) > 1:
        if log.count("CUDA attraction primitive pairs") != len(frames):
            raise RuntimeError("Missing CUDA attraction dispatch")
    if tree == "pilot" and "--pair-gradient" in sys.argv[1:]:
        if log.count("CUDA gradient pairs") != len(frames):
            raise RuntimeError("Missing CUDA gradient dispatch")
    if log.count("Pilot XC CUDA:") != (len(frames) if tree == "pilot" else 0):
        raise RuntimeError("Unexpected CUDA dispatch")
    if log.count("Spherical cold start") != int(case != "restart") or (
            case != "restart" and "cold start initial_guess=3" not in log):
        raise RuntimeError("Unexpected initial density")
    if case == "frames" and (log.count("Spherical ASPC order=") != 2 or
                             "repeated QM geometry" not in log):
        raise RuntimeError("Missing ASPC prediction")
    cycles = re.findall(r"SCF converged \((\w+)\) in (\d+) cycles", log)
    energy = np.array(re.findall(r"PBE energy \(Eh\)\s+(\S+)", log), float)
    grad = np.loadtxt(path / "forces")[:, 1:].reshape(len(frames), len(frames[0]), 3)
    if len(cycles) != len(frames) or len(energy) != len(frames) or not (
            np.isfinite(energy).all() and np.isfinite(grad).all()):
        raise RuntimeError(f"Invalid results in {path}")
    return energy, grad, cycles


for case, frames in [("water", [water]), ("s4", [s4]),
                     ("frames", [water, water, moved]), ("restart", [moved])]:
    e, g, cycles = run("base", case, frames)
    f, h, gpu_cycles = run("pilot", case, frames)
    print(case, cycles, gpu_cycles, "delta E (Eh)", f-e,
          "max abs delta gradient (Eh/bohr)", abs(h-g).max(axis=(1, 2)))
    np.testing.assert_allclose(g, h, rtol=0, atol=2e-6)
    if cycles != gpu_cycles:
        raise RuntimeError("SCF cycle or exit mode changed")
