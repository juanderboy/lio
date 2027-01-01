"""Compare spherical LIOsolo energy gradients to central differences in Eh/bohr."""
import argparse
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from check_shell_pbe import AUX, ORBITAL, block

BOHR = 0.529177210903
SOLO = Path(os.environ["LIOHOME"]) / "liosolo/liosolo"


def check(name, atoms, spin, components, mixed=False, sites=(), local=False):
    z = [atom[0] for atom in atoms]
    xyz = np.array([atom[1:] for atom in [*atoms,*sites]], dtype=float)
    labels = z + [site[0] for site in sites]
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        def orbital(i):
            return "def2-tzvp" if name == "tzvp" or i == 26 else ORBITAL
        basis = "".join("gaussian\n"+block(i, orbital(i))+block(i, AUX) for i in sorted(set(z)))
        (folder/"basis").write_text(basis+"endbasis\n")

        def run(coords, gradient=False):
            options = "rmaxs=5,rmax=16" if mixed else "rmaxs=24,rmax=24"
            if local:
                options += ",shell_local=t"
            (folder/"lio.in").write_text(
                f"&lio natom={len(z)}, nsol={len(sites)}, open={'.true.' if spin else '.false.'}, nunp={spin}, "
                f"igrid=3,igrid2=3,{options},writeforces={'.true.' if gradient else '.false.'} /\n")
            (folder/"geom.xyz").write_text("".join(
                f"{i} {x:.14f} {y:.14f} {w:.14f}\n" for i,(x,y,w) in zip(labels,coords)))
            result = subprocess.run([SOLO,"-spherical","-i","lio.in","-c","geom.xyz","-b","basis"],
                                    cwd=folder, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            if result.returncode:
                raise RuntimeError(result.stdout[-1500:])
            return float(result.stdout.split("Spherical PBE energy (Eh)")[1].split()[0])

        energy = run(xyz, True)
        grad = np.loadtxt(folder/"forces", ndmin=2)[:,1:]
        print(name, "mixed" if mixed else "double", energy, "gradient", grad, flush=True)
        assert grad.shape == xyz.shape and np.isfinite(grad).all()
        np.testing.assert_allclose(grad.sum(axis=0), 0, atol=1e-9)
        for atom, axis in components:
            for step in (0.001, 0.0005):
                shift = np.zeros_like(xyz)
                shift[atom,axis] = step
                fd = (run(xyz+shift)-run(xyz-shift))*BOHR/(2*step)
                error = abs(grad[atom,axis]-fd)
                print(name, atom+1, "xyz"[axis], step, fd, "error", error, flush=True)
                assert error < (2e-5 if mixed else 5e-6)


if __name__ == "__main__":
    from functools import partial
    parser = argparse.ArgumentParser()
    parser.add_argument("--feoh", action="store_true")
    parser.add_argument("--local", action="store_true", help="Test spatial XC tiles on the full grid")
    args = parser.parse_args()
    run_check = partial(check, local=args.local)
    water = [(8,0,0,0), (1,.05,-.757,.587), (1,0,.757,.587)]
    if args.feoh:
        run_check("FeOH", [(26,0,0,0),(8,1.8,0,0),(1,2.3,.83,0)], 5, [(0,0),(1,1),(2,0)])
    else:
        run_check("water", water, 0, list(np.ndindex(3,3)))
        run_check("embedding", water, 0, [(0,2),(1,0),(3,0),(4,1)],
              sites=[(.45,2.4,.3,.2),(-.32,.1,-2.1,.4)])
        run_check("triplet", [(8,0,0,0),(8,0,0,1.21)], 2, [(1,2)])
        run_check("tzvp", water, 0, [(0,2),(1,1)])
        run_check("water", water, 0, [(0,2),(1,1)], mixed=True)
