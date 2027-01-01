"""Exercise LIOsolo's CPU spherical single points and compare on the native grid."""
import argparse
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from pyscf import dft, gto
from check_shell_pbe import AUX, ORBITAL, block, setup


def check(solo, reference, name, atoms, spin, basis, unrestricted=False, charge=0):
    # Match read_coords, including its geometric recentering and bohr constant.
    z, xyz = zip(*atoms)
    xyz = np.asarray(xyz)
    centers = xyz / 0.529177210903
    centers -= centers.mean(axis=0)
    mol = gto.M(atom=list(zip(z, centers)), basis=basis, spin=spin, charge=charge, unit="Bohr",
                verbose=0, parse_arg=False)
    mf = dft.UKS(mol).density_fit(auxbasis=AUX, only_dfj=True)
    mf.xc = "PBE"
    mf.small_rho_cutoff = 0
    mf.conv_tol = 1e-10
    mf.max_cycle = 150
    dm = mf.get_init_guess(key="minao")
    if spin:
        idx = mol.search_ao_label("Fe 3d")
        for channel, scale, count in zip(dm, (1.25, 0.4), mol.nelec):
            channel[idx, :] *= scale
            channel[:, idx] *= scale
            channel *= count / np.sum(channel * mf.get_ovlp())
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        (folder/"geom.xyz").write_text("".join(
            f"{i} {x} {y} {w}\n" for i,(x,y,w) in atoms))
        options = f"natom={len(z)}, charge={charge}, open={'.true.' if spin or unrestricted else '.false.'}, nunp={spin}"
        inp = folder/"lio.in"
        inp.write_text(f"&lio {options} /\n")
        mixed = isinstance(basis, dict)
        setup(folder, mol, mf, dm, True, ORBITAL if mixed else basis)
        if mixed:
            path = folder/"basis"
            path.write_text(path.read_text().replace(block(26, ORBITAL), block(26, basis["Fe"])))
        # No validation-driver density or geometry should be needed by LIOsolo.
        for key in ("input.bin","geometry"):
            (folder/key).rename(folder/(key+".ref"))
        cmd = [solo, "-spherical", "-i", "lio.in", "-c", "geom.xyz", "-b", "basis"]
        output = subprocess.check_output(cmd, cwd=folder, text=True)
        energy = float(output.split("Spherical PBE energy (Eh)")[1].split()[0])
        stats = output.split("Spherical Nalpha Nbeta S2 ")[1].splitlines()[0]
        alpha, beta, s2 = map(float, stats.split())
        np.testing.assert_allclose([alpha, beta], mol.nelec, atol=1e-6, rtol=0)
        print(name, energy, "S2", s2, flush=True)
        if name == "water":
            for extra in ("writeforces=.true.,shell_screen=.true.", "nsol=1,shell_frames=2", "nunp=1", "nmax=2", "iexch=1"):
                inp.write_text(f"&lio {options}, {extra} /\n")
                trial = subprocess.run(cmd, cwd=folder, capture_output=True)
                assert trial.returncode and b"Spherical PBE energy" not in trial.stdout
            inp.write_text(f"&lio {options} /\n&lionml ndyn_steps=1 /\n")
            assert subprocess.run(cmd, cwd=folder, capture_output=True).returncode
        for key in ("input.bin","geometry"):
            (folder/(key+".ref")).rename(folder/key)
        subprocess.run([reference,"fixed","direct"], cwd=folder, check=True, stdout=subprocess.DEVNULL)
        raw = np.fromfile(folder/"grid.bin")
        ng = len(raw)//4
        mf.grids.coords = raw[:3*ng].reshape(ng,3)
        mf.grids.weights = raw[3*ng:]
        mf.grids.non0tab = mf.grids.make_mask(mol,mf.grids.coords)
        mf.kernel(dm0=dm)
        assert mf.converged
        print(name, "PySCF", mf.e_tot, "delta (Eh)", energy-mf.e_tot, flush=True)
        reference_s2 = mf.spin_square()[0]
        print(name, "PySCF S2", reference_s2, flush=True)
        np.testing.assert_allclose(s2, reference_s2, atol=1e-4, rtol=0)
        np.testing.assert_allclose(energy, mf.e_tot, atol=1e-5, rtol=0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("solo", type=Path)
    parser.add_argument("reference", type=Path)
    parser.add_argument("--hs6", type=Path, help="Seven-atom HS6- XYZ frame with atomic numbers")
    args = parser.parse_args()
    paths = args.solo.resolve(), args.reference.resolve()
    water = [(8,(0,0,0)), (1,(0,-.757,.587)), (1,(0,.757,.587))]
    check(*paths, "water", water, 0, ORBITAL)
    check(*paths, "water UKS", water, 0, ORBITAL, True)
    check(*paths, "water TZVP", water, 0, "def2-tzvp")
    check(*paths, "O2", [(8,(0,0,0)),(8,(0,0,1.21))], 2, ORBITAL)
    check(*paths, "FeOH", [(26,(0,0,0)),(8,(1.8,0,0)),(1,(2.3,.83,0))], 5,
          {"default": ORBITAL, "Fe":"def2-tzvp"})
    if args.hs6:
        frame = args.hs6.read_text().splitlines()
        atoms = [(int(z), tuple(map(float, coords))) for z, *coords in
                 (line.split() for line in frame[2:9])]
        if int(frame[0]) != 7 or sorted(z for z, _ in atoms) != [1] + [16]*6:
            parser.error("Expected an HS6- frame")
        check(*paths, "HS6-", atoms, 0, ORBITAL, charge=-1)
