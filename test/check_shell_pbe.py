"""Validate native CPU shell PBE on the same grid and initial spin densities as PySCF."""
import argparse
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from pyscf import dft, gto
from check_spherical import block

ORBITAL = "def2-svp"
AUX = "def2-universal-jfit"


def setup(folder, mol, mf, dm, native, orbital=ORBITAL):
    z = mol.atom_charges()
    basis = "".join("gaussian\n"+block(i, orbital)+block(i, AUX) for i in sorted(set(z)))
    (folder/"basis").write_text(basis+"endbasis\n")
    with (folder/"geometry").open("w") as f:
        print(mol.natm, 0 if native else len(mf.grids.weights), *mol.nelec, file=f)
        for i, coord in zip(z, mol.atom_coords()):
            print(i, *coord, file=f)
    with (folder/"input.bin").open("wb") as f:
        if not native:
            mf.grids.coords.tofile(f)
            mf.grids.weights.tofile(f)
        dm.transpose(0,2,1).tofile(f)


def execute(folder, exe, mode, n, ng, screen=False):
    result = subprocess.run([exe, mode] + (["screen"] if screen else []), cwd=folder, text=True, capture_output=True)
    if result.returncode:
        raise RuntimeError(result.stdout[-1500:]+result.stderr[-1500:])
    print(mode, result.stdout.splitlines()[-1], flush=True)
    if mode == "fixed" and ng == 0:
        ng = (folder/"grid.bin").stat().st_size // 32
    with (folder/"result.bin").open("rb") as f:
        def take(*shape):
            return np.fromfile(f, count=np.prod(shape)).reshape(shape, order="F")
        terms = take(7)
        dm = take(n,n,2).transpose(2,0,1)
        j = take(n,n)
        vx = take(n,n,2).transpose(2,0,1)
        if mode == "fixed":
            rho = take(4,ng,2).transpose(2,0,1)
            ao = take(ng,n,4).transpose(2,0,1)
            return terms, dm, j, vx, rho, ao
        return terms, dm, j, vx


def compare(label, a, b, tol):
    print(label, "max error", np.max(np.abs(a-b)), flush=True)
    np.testing.assert_allclose(a, b, rtol=0, atol=tol, equal_nan=False)


def check(exe, name, atoms, spin, native):
    mol = gto.M(atom=atoms, unit="Angstrom", basis=ORBITAL, spin=spin, verbose=0, parse_arg=False)
    mf = dft.UKS(mol).density_fit(auxbasis=AUX, only_dfj=True)
    mf.xc = "PBE"
    mf.grids.level = 1
    mf.small_rho_cutoff = 0
    if not native:
        mf.grids.build()
    mf.max_cycle = 150
    mf.diis_start_cycle = 0  # Include the initial commutator as in the native solver.
    mf.conv_tol = 1e-11
    mf.conv_tol_grad = 1e-7
    dm = mf.get_init_guess(key="minao")
    if spin:
        # Seed high-spin Fe without borrowing converged orbitals. Congruence
        # scaling preserves positive semidefiniteness in each spin channel.
        idx = mol.search_ao_label("Fe 3d")
        if len(idx) != 5:
            raise ValueError("Expected one spherical Fe 3d subshell")
        for channel, factor, occ in zip(dm, (1.25, 0.4), mol.nelec):
            channel[idx, :] *= factor
            channel[:, idx] *= factor
            channel *= occ/np.sum(channel*mf.get_ovlp())
    grid = mf.grids
    print(name, mol.nao, mol.nelec, "LIO 3" if native else "PySCF 1", flush=True)
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        setup(folder, mol, mf, dm, native)
        args = (mol.nao, 0 if native else len(grid.weights))
        terms, _, j, vx, rho, ao = execute(folder, exe, "fixed", *args)
        if native:
            raw = np.fromfile(folder/"grid.bin")
            ng = len(raw)//4
            grid.coords = raw[:3*ng].reshape(ng,3)
            grid.weights = raw[3*ng:]
            grid.non0tab = grid.make_mask(mol, grid.coords)
            print("native points", ng, flush=True)
        ao_ref = dft.numint.eval_ao(mol, grid.coords, deriv=1)
        compare("AO and derivatives", ao, ao_ref, 1e-10)
        rho_ref = np.array([dft.numint.eval_rho(mol, ao_ref, p, xctype="GGA", hermi=1) for p in dm])
        if native:
            # Independent check of quadrature against the analytic overlap.
            exact = np.einsum("sij,ji->s", dm, mf.get_ovlp())
            compare("integrated spin counts", rho[:,0] @ grid.weights, exact, 5e-3)
        compare("rho", rho[:,0], rho_ref[:,0], 1e-9)
        compare("grad rho", rho[:,1:], rho_ref[:,1:], 1e-8)
        ref = mf.get_veff(mol, dm)
        compare("J", j, ref.vj, 1e-8)
        compare("Vxc", vx, ref-ref.vj, 1e-5)
        compare("Exc", terms[4], ref.exc, 1e-5)
        terms, p, j, vx = execute(folder, exe, "scf", *args)
        mf.kernel(dm0=dm)
        if not mf.converged:
            raise RuntimeError(f"PySCF did not converge after {mf.cycles} cycles, E={mf.e_tot}")
        print("PySCF cycles", mf.cycles, "energy", mf.e_tot, flush=True)
        ref_dm = mf.make_rdm1()
        total = ref_dm.sum(axis=0)
        ref = mf.get_veff(mol, ref_dm)
        expected = np.array([mf.e_tot, np.sum(total*mol.intor("int1e_kin")),
                             np.sum(total*mol.intor("int1e_nuc")), ref.ecoul, ref.exc,
                             mol.energy_nuc(), mf.spin_square()[0]])
        print("E T V J XC Enn S2", terms, "delta", terms-expected, flush=True)
        compare("occupations", np.einsum("sij,ji->s", p, mf.get_ovlp()), np.array(mol.nelec), 1e-9)
        compare("energy", terms[0], expected[0], 1e-5)
        compare("components", terms[1:6], expected[1:6], 1e-4)
        compare("S2", terms[6], expected[6], 1e-5)
        compare("spin densities", p, ref_dm, 1e-5)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("exe", type=Path)
    parser.add_argument("--native", action="store_true")
    options = parser.parse_args()
    exe = options.exe.resolve()
    check(exe, "water", "O 0 0 0; H 0 -.757 .587; H 0 .757 .587", 0, options.native)
    check(exe, "FeF3", "Fe 0 0 0; F 1.8 0 0; F -.9 1.5588457268 0; F -.9 -1.5588457268 0", 5, options.native)
