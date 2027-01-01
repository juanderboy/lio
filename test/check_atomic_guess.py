"""Compare spherical atomic seeds to PySCF before molecular SCF iterations."""
from pathlib import Path
import os
import subprocess
import sys
import tempfile

import numpy as np
from pyscf import gto, scf

ROOT = Path(__file__).resolve().parents[1]
LIB = Path(os.environ['LIOHOME']) / 'lioamber'
DRIVER = """
program probe
   use shell_model, only: dp,atomic_seed
   implicit none
   integer :: n,na,u,occ(2)
   integer, allocatable :: z(:),offset(:)
   real(dp), allocatable :: s(:,:),p(:,:,:)
   open(newunit=u,file='probe.in',form='unformatted',access='stream',status='old')
   read(u) n,na,occ
   allocate(z(na),offset(na+1),s(n,n),p(n,n,2))
   read(u) z,offset,s
   close(u)
   open(newunit=u,file='result',form='unformatted',access='stream',status='replace')
   call atomic_seed('atomic.dat','basis',z,offset,s,occ,.true.,p)
   write(u) p
   call atomic_seed('atomic.dat','basis',z,offset,s,occ,.false.,p)
   write(u) p
   close(u)
end program
"""


def check(folder, mol):
    with (folder/'probe.in').open('wb') as f:
        offsets = [*mol.aoslice_by_atom()[:, 2], mol.nao]
        np.array([mol.nao, mol.natm, *mol.nelec, *mol.atom_charges(),
                  *(np.array(offsets)+1)], dtype=np.int32).tofile(f)
        mol.intor_symmetric('int1e_ovlp').tofile(f)
    subprocess.run(['./probe'], cwd=folder, check=True)
    huckel, neutral = np.fromfile(folder/'result').reshape(2, 2, mol.nao, mol.nao)
    ref = scf.uhf.init_guess_by_huckel(mol, breaksym=False)
    np.testing.assert_allclose(huckel, ref, atol=1e-8, rtol=0)
    sad = scf.hf.init_guess_by_atom(mol)
    np.testing.assert_allclose(neutral.sum(axis=0), sad, atol=1e-8, rtol=0)
    np.testing.assert_allclose(neutral[0], neutral[1], atol=1e-12, rtol=0)
    print(mol.nelec, 'max Huckel and neutral SAD errors',
          np.max(abs(huckel-ref)), np.max(abs(neutral.sum(axis=0)-sad)))


if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        (directory/'probe.f90').write_text(DRIVER)
        subprocess.run(['gfortran', '-I'+str(LIB/'obj'), 'probe.f90', '-L'+str(LIB),
                        '-llio-g2g', '-o', 'probe'], cwd=directory, check=True)
        subprocess.run([sys.executable, ROOT/'tools/def2_basis.py', 'H', 'O', 'Fe',
                        '--tzvp', 'Fe', '-o', 'basis'], cwd=directory, check=True)
        subprocess.run([sys.executable, ROOT/'tools/atomic_guess.py', 'basis',
                        '-o', 'atomic.dat'], cwd=directory, check=True)
        check(directory, gto.M(atom='O 0 0 0; H 0 -.757 .587; H 0 .757 .587',
                               basis='def2-svp', verbose=0))
        xyz = np.loadtxt(ROOT/'test/LIO_test/02_Fe3H2O6/fe3h2o.xyz')
        check(directory, gto.M(atom=[(int(a), r) for a,*r in xyz], spin=5, charge=3,
                               basis={'Fe':'def2-tzvp','H':'def2-svp','O':'def2-svp'}, verbose=0))
