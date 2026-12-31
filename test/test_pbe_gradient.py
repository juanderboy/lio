"""Regression for the default discrete PBE gradient. Run after sourcing liohome.sh."""
from pathlib import Path
import math
import os
import re
import subprocess
import tempfile


# Central differences of converged LIO energies (full_double=1, grid 3/3,
# TZVP, told=1e-8, h=0.001 angstrom), converted to Hartree/bohr.
# The unrestricted singlet is also the restricted limit.
WATER = """8 -0.272666666667 0.037000000000 -0.292333333333
1 -0.313666666667 -0.520000000000 0.491666666667
1 0.586333333333 0.483000000000 -0.199333333333
"""
WATER_FD = [-0.001716929, -0.0054674324, 0.0065864096,
            0.0028921347, 0.007607635, -0.008697056,
            -0.001175169, -0.0021402525, 0.0021106729]
OXYGEN = """8 0 0 0
8 0.4060015130689874 0.5044261222978328 1.0457614730564826
"""
OXYGEN_FD = [0.0023816025, 0.002678723, 0.0057975986,
             -0.0023813268, -0.002678723, -0.005798451]


def run_case(name, xyz, spin, reference, explicit=False, block_points=None):
    exe = Path(os.environ["LIOHOME"]).resolve() / "liosolo" / "liosolo"
    with tempfile.TemporaryDirectory(prefix="lio_pbe_") as work:
        path = Path(work)
        (path / "geom.xyz").write_text(xyz)
        (path / "lio.in").write_text(f"""&lio
 gpu_level=4, {"igrid=3, igrid2=3," if explicit else ""} told=1.d-6,
 natom={len(xyz.splitlines())}, charge=0, writeforces=t,
 Open={'t' if spin is not None else 'f'}, Nunp={spin or 0},
 int_basis=t, basis_set="TZVP", little_cube_size=15.5,
 sphere_radius=0.5, nmax=500,
&end
&lionml
 ndyn_steps=0, edyn_steps=0,
&end
""")
        env = os.environ.copy()
        env.pop("LIO_PBE_GRAD", None)
        env.pop("LIO_XC_BLOCK_POINTS", None)
        if block_points is not None:
            env["LIO_XC_BLOCK_POINTS"] = str(block_points)
        if explicit:
            env["LIO_PBE_GRAD"] = "1"
        result = subprocess.run(
            [exe, "-i", "lio.in", "-c", "geom.xyz", "-v"], cwd=work,
            env=env, text=True,
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=180)
        if result.returncode or "Convergence achieved" not in result.stdout:
            raise RuntimeError(f"{name} failed\n{result.stdout[-2000:]}")
        if block_points in (None, "auto"):
            counts = re.findall(r"XC auto: usable [0-9.]+ MiB, groups: (\d+) -> (\d+)",
                                result.stdout)
            if not counts or any(before != after for before, after in counts):
                raise AssertionError(f"{name} unexpected automatic partition")
        elif block_points == 0:
            if "XC auto:" in result.stdout or "XC point limit:" in result.stdout:
                raise AssertionError(f"{name} did not disable blocking")
        elif block_points:
            counts = re.findall(r"XC point limit: (\d+), groups: (\d+) -> (\d+)",
                                result.stdout)
            if not any(int(cap) == block_points and int(new) > int(old)
                       for cap, old, new in counts):
                raise AssertionError(f"{name} did not split any GPU groups")
        values = [float(x) for row in (path / "forces").read_text().splitlines()
                  for x in row.split()[1:]]
        if len(values) != len(reference) or not all(map(math.isfinite, values)):
            raise ValueError(f"{name} invalid gradient {values}")
        error = max(abs(a-b) for a, b in zip(values, reference))
        print(f"{name} max absolute error {error:.3e} Hartree/bohr")
        # Allows mixed precision and the standard six-decimal force file.
        if error > 1e-5:
            raise AssertionError(f"{name} exceeds tolerance")
        return values


if __name__ == "__main__":
    default = run_case("restricted water", WATER, None, WATER_FD)
    explicit = run_case("explicit water", WATER, None, WATER_FD, explicit=True)
    if max(abs(a-b) for a, b in zip(default, explicit)) > 2e-6:
        raise AssertionError("implicit and explicit defaults disagree")
    run_case("unrestricted water", WATER, 0, WATER_FD)
    run_case("triplet oxygen", OXYGEN, 2, OXYGEN_FD)
