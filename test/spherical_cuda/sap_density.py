"""Build a fixed SAP test matrix without iterating an SCF or using MM charges."""
import numpy as np
from pyscf import gto, scf

xyz = np.loadtxt("geometry", skiprows=1)
atoms = [(int(row[0]), row[1:] / 0.529177210903) for row in xyz]
numbers = sorted(z for z, _ in atoms)
if numbers not in ([1, 1, 8], [16]*4):
    raise ValueError("Expected water or S4 radical anion")
radical = len(atoms) == 4
mol = gto.M(atom=atoms, unit="Bohr", basis="def2-tzvp", verbose=0,
            charge=-int(radical), spin=int(radical), parse_arg=False)
sap = {symbol: np.asarray(gto.basis.load("sap_grasp_large", symbol)[0][1:])
       for symbol, _ in mol._atom}
overlap = scf.hf.get_ovlp(mol)
_, coeff = scf.hf.eig(scf.hf.get_hcore(mol) + scf.hf.make_sap(mol, sap), overlap)
p = np.stack([coeff[:, :n] @ coeff[:, :n].T for n in mol.nelec])
np.testing.assert_allclose(np.einsum("sij,ji->s", p, overlap), mol.nelec)
p.tofile("density.bin")
