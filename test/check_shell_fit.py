"""Validate direct and packed spherical Coulomb fitting, including mixed Fe/light bases."""
import argparse
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from pyscf import df, dft, gto

from check_shell_pbe import AUX, ORBITAL, block, compare, setup


def prepare(folder, mol, redundant=False):
    mf = dft.UKS(mol)
    dm = mf.get_init_guess(key="minao")
    for channel, occ in zip(dm, mol.nelec):
        channel *= occ / np.sum(channel * mf.get_ovlp())
    setup(folder, mol, mf, dm, True)
    basis = folder / "basis"
    text = basis.read_text()
    if 26 in mol.atom_charges():
        text = text.replace(block(26, ORBITAL), block(26, "def2-tzvp"))
    if redundant:
        # Duplicate the first hydrogen auxiliary contraction exactly.
        original = block(1, AUX)
        lines = original.splitlines()
        z, npair, ns = map(int, lines[0].split())
        n = int(lines[1].split()[0])
        lines[0] = f"{z} {npair+n} {ns+1}"
        for i in (1, 2):
            lines[i] += " " + lines[i].split()[0]
        lines.extend(lines[3:3+n])
        text = text.replace(original, "\n".join(lines)+"\n")
    basis.write_text(text)
    return dm.sum(axis=0)


def reference(mol, density):
    # Independent PySCF evaluation in packed auxiliary slabs, including
    # the same absolute eigenvalue threshold used by the Fortran solver.
    aux = df.addons.make_auxmol(mol, AUX)
    eigen, u = np.linalg.eigh(aux.intor("int2c2e"))
    keep = eigen > 1e-10
    loc = aux.ao_loc_nr()
    tri = np.tril_indices(mol.nao)
    p = density[tri] * np.where(tri[0] == tri[1], 1, 2)

    def blocks():
        for i in range(0, aux.nbas, 18):
            j = min(i+18, aux.nbas)
            yield slice(loc[i], loc[j]), df.incore.aux_e2(
                mol, aux, aosym="s2ij", shls_slice=(0, mol.nbas, 0, mol.nbas, i, j))

    rhs = np.zeros(aux.nao)
    for sl, b in blocks():
        rhs[sl] = p @ b
    x = u[:, keep] @ ((u[:, keep].T @ rhs) / eigen[keep])
    packed = np.zeros_like(p)
    for sl, b in blocks():
        packed += b @ x[sl]
    return keep.sum(), packed, 0.5 * (packed @ p)


def check(exe, mol, small):
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        density = prepare(folder, mol)
        rank, packed, energy = reference(mol, density)
        for redundant in ([False, True] if small and 1 in mol.atom_charges() else [False]):
            if redundant:
                prepare(folder, mol, True)
            output = subprocess.check_output([exe, "fit"], cwd=folder, text=True)
            print(output, flush=True)
            kept, total = map(int, output.split("Coulomb metric rank")[-1].split()[:2])
            assert kept == rank and (not redundant or total > kept)
            data = np.fromfile(folder / "result.bin")
            j = data[1:].reshape(mol.nao, mol.nao)
            np.testing.assert_array_equal(j, j.T)
            compare("PySCF J", j[np.tril_indices(mol.nao)], packed, 1e-8)
            compare("PySCF EJ", data[0], energy, 1e-7)
            output = subprocess.check_output([exe, "fit", "packed"], cwd=folder, text=True)
            print(output, flush=True)
            cached = np.fromfile(folder / "result.bin")
            cached_j = cached[1:].reshape(j.shape)
            np.testing.assert_array_equal(cached_j, cached_j.T)
            compare("packed J vs direct", cached_j, j, 1e-8)
            compare("packed EJ vs direct", cached[0], data[0], 1e-7)
            if small and 26 not in mol.atom_charges():
                # Water has contracted pairs contributing to both tables.
                for args in (["memo"], ["memo", "rmax=32"]):
                    log = subprocess.check_output([exe, "fit", *args], cwd=folder, text=True)
                    nd, ns = map(int, log.split("MEMO double and single pairs")[-1].split()[:2])
                    assert nd + ns > mol.nao * (mol.nao + 1) // 2
                    mixed = np.fromfile(folder / "result.bin")
                    compare("mixed J", mixed[1:], data[1:], 1e-8)
                    compare("mixed EJ", mixed[0], data[0], 1e-8)
            if small:
                for mode in ("fixed", "scf") if mol.natm == 3 and not redundant and 26 not in mol.atom_charges() else ("fixed",):
                    variants = [[], ["direct"], ["packed"]]
                    if 26 not in mol.atom_charges():
                        variants.append(["memo"])
                    for options in variants:
                        subprocess.run([exe, mode, *options], cwd=folder, check=True)
                        result = np.fromfile(folder / "result.bin", count=7+3*mol.nao**2)
                        if mode == "fixed":
                            compare("fit J", result[-mol.nao**2:], data[1:], 1e-8)
                            compare("fit EJ", result[3], data[0], 1e-8)
                        if not options:
                            dense = result
                        else:
                            compare(mode, result, dense, 1e-7)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("exe", type=Path)
    parser.add_argument("--heme", type=Path, help="First frame of a 57-center LIO qm.xyz in angstrom")
    args = parser.parse_args()
    if args.heme:
        lines = args.heme.read_text().splitlines()
        if int(lines[0]) != 57 or len(lines) < 59:
            parser.error("Expected a 57-center XYZ frame")
        atoms = [(int(z), list(map(float, xyz))) for z, *xyz in
                 (row.split() for row in lines[2:59])]
        cases = [(atoms, 1)]
    else:
        cases = [("O 0 0 0; H 0 -.757 .587; H 0 .757 .587", 0),
                 ("Fe 0 0 0; O 1.8 0 0; H 2.3 .83 0", 5)]
    for atoms, spin in cases:
        mol = gto.M(atom=atoms, spin=spin, basis={"default": ORBITAL, "Fe": "def2-tzvp"},
                    unit="Angstrom", verbose=0, parse_arg=False)
        check(args.exe.resolve(), mol, not args.heme)
