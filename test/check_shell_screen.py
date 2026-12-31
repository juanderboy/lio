"""Compare G2G shell screening to dense native quadrature (CPU double)."""
import argparse
from pathlib import Path
import tempfile

import numpy as np
from pyscf import dft, gto
import check_shell_pbe as ref


def check(exe, name, atoms, spin, basis):
    print(name, basis, flush=True)
    mol = gto.M(atom=atoms, basis=basis, spin=spin, verbose=0, parse_arg=False)
    mf = dft.UKS(mol).density_fit(auxbasis=ref.AUX, only_dfj=True)
    mf.xc = "PBE"
    dm = mf.get_init_guess(key="minao")
    if spin:
        idx = mol.search_ao_label("Fe 3d")
        for channel, factor, occ in zip(dm, (1.25, 0.4), mol.nelec):
            channel[idx, :] *= factor
            channel[:, idx] *= factor
            channel *= occ / np.sum(channel * mf.get_ovlp())
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        ref.setup(folder, mol, mf, dm, True, basis)
        for screen in (False, True):
            args = folder, exe
            t, _, j, vx, rho, ao = ref.execute(*args, "fixed", mol.nao, 0, screen)
            raw = np.fromfile(folder / "grid.bin")
            ng = len(raw) // 4
            pop = rho[:, 0] @ raw[3*ng:]
            print("screen", screen, "points", ng, "population", pop, flush=True)
            if screen:
                mask = np.fromfile(folder / "mask.bin", dtype=np.int8).reshape(ng, -1)
                coords = raw[:3*ng].reshape(ng, 3)
                col = 0
                removed = 0
                for i in range(mol.nbas):
                    l = mol.bas_angular(i)
                    for u in range(mol.bas_nctr(i)):
                        start = mol.ao_loc_nr()[i] + u*(2*l+1)
                        sl = slice(start, start+2*l+1)
                        off = mask[:, col] == 0
                        assert not np.any(ao[:, off, sl])
                        if l >= 3:
                            removed += off.sum()
                            assert np.any(~off)
                        col += 1
                assert col == mask.shape[1]
                print("omitted high-l shell-point pairs", removed, flush=True)
                if name == "FeF3":
                    assert removed > 0
                # Check the omitted values and derivatives independently in chunks.
                high = np.array([mol.bas_angular(i) for i in range(mol.nbas)
                                 for _ in range(mol.bas_nctr(i))]) >= 3
                widths = np.repeat(2*mol._bas[:, 1]+1, mol._bas[:, 3])
                for i in range(0, ng, 2048):
                    batch = slice(i, i+2048)
                    exact = dft.numint.eval_ao(mol, coords[batch], deriv=1)
                    active = np.repeat(mask[batch], widths, axis=1).astype(bool)
                    omitted = ~active & np.repeat(high, widths)
                    assert np.max(abs(exact[:, omitted]), initial=0.) <= np.exp(-16)
                    np.testing.assert_allclose(ao[:, batch], exact*active, atol=1e-9, rtol=1e-12)
            del ao, rho
            scf, p, _, _ = ref.execute(*args, "scf", mol.nao, 0, screen)
            values = pop, t[4], j, vx, scf[0], scf[6], p
            if not screen:
                dense = values
            else:
                labels = "population Exc J Vxc E S2 density".split()
                for label, x, y, tol in zip(labels, values, dense,
                                            (5e-5, 1e-5, 1e-9, 1e-5, 1e-5, 1e-5, 1e-4)):
                    ref.compare(label, x, y, tol)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("exe", type=Path)
    parser.add_argument("--basis", choices=["def2-svp", "def2-tzvp"], default="def2-svp")
    options = parser.parse_args()
    cases = [
        ("water", "O 0 0 0; H 0 -.757 .587; H 0 .757 .587", 0),
        ("FeF3", "Fe 0 0 0; F 1.8 0 0; F -.9 1.5588457268 0; F -.9 -1.5588457268 0", 5),
        ("H2S2", "S 0 0 0; S 2.05 0 0; H -.3 1.3 0; H 2.35 0 1.3", 0),
        ("FeOH", "Fe 0 0 0; O 1.8 0 0; H 2.3 .83 0", 5),
    ]
    for case in cases:
        check(options.exe.resolve(), *case, options.basis)
