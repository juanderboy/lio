"""Check CPU (P|Q), (ij|P) and fitted J. Run python3 test/check_coulomb_fit.py.

Requires gfortran, NumPy and PySCF. Coordinates are in bohr. The fixed
positive semidefinite density is synthetic, not an SCF solution.
"""
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from pyscf import df, gto
from test_basis_reader import MODULES, ROOT
from check_one_electron import cartesian_map

DRIVER = MODULES + """
#include "faint_cpu/hermite_integrals.f90"
#include "faint_cpu/coulomb_fit.f90"
program probe
  use basis_subs
  use coulomb_fit
  implicit none
  type(contracted_shell), allocatable :: sh(:)
  real(8), allocatable :: xyz(:,:), metric(:,:), value(:,:,:)
  integer :: n,nb,i,j,k,np,nc,stat,unit,mode
  read(*,*) nb,n
  allocate(sh(n),xyz(3,n))
  do i=1,n
    read(*,*) xyz(:,i),sh(i)%l,np,nc
    allocate(sh(i)%exponents(np),sh(i)%coefficients(np,nc))
    do k=1,np
      read(*,*) sh(i)%exponents(k),sh(i)%coefficients(k,:)
    enddo
  enddo
  open(newunit=unit,file="blocks",access="stream",form="unformatted",status="replace")
  do mode=0,1
    do k=nb+1,n
      do j=nb+1,n
        call metric_block(sh(j),sh(k),xyz(:,j),xyz(:,k),mode==1,metric,stat)
        if (stat /= 0) error stop "metric"
        write(unit) metric
      enddo
      do j=1,nb
        do i=1,nb
          call three_center_block(sh(i),sh(j),sh(k),xyz(:,i),xyz(:,j),xyz(:,k),mode==1,value,stat)
          if (stat /= 0) error stop "three centers"
          write(unit) value
        enddo
      enddo
    enddo
  enddo
  close(unit)
end program
"""


def shell_lines(mol):
    for i in range(mol.nbas):
        xyz = mol.atom_coord(mol.bas_atom(i))
        yield " ".join(map(str, [*xyz, mol.bas_angular(i), mol.bas_nprim(i), mol.bas_nctr(i)]))
        for a, row in zip(mol.bas_exp(i), mol.bas_ctr_coeff(i)):
            yield " ".join(map(str, [a, *row]))


def retained_space(metric, cutoff):
    eig, vec = np.linalg.eigh(metric)
    return vec[:, eig > cutoff]


def fitted_j(metric, eri, density, space):
    rhs = np.einsum("ijp,ij->p", eri, density)
    coeff = space @ np.linalg.solve(space.T @ metric @ space, space.T @ rhs)
    j = eri @ coeff
    return j, 0.5*np.sum(density*j)


def slices(mol):
    ao = mol.ao_loc_nr()
    return [slice(i, j) for i, j in zip(ao, ao[1:])]


def read_block(file, dest):
    flat = np.fromfile(file, count=dest.size)
    dest[:] = flat.reshape(dest.shape, order="F")


def check(tmp, label, atoms, basis, auxbasis):
    def molecule(name):
        return gto.M(atom=atoms, basis=name, unit="Bohr", verbose=0, parse_arg=False,
                     spin=sum(gto.charge(sym) for sym, _ in atoms) % 2)
    mol, aux = molecule(basis), molecule(auxbasis)
    lines = [f"{mol.nbas} {mol.nbas+aux.nbas}", *shell_lines(mol), *shell_lines(aux)]
    subprocess.run(["./probe"], cwd=tmp, input="\n".join(lines)+"\n", text=True, check=True)
    with open(tmp/"blocks", "rb") as file:
        for cart in (True, False):
            mol.cart = aux.cart = cart
            ref_m = aux.intor("int2c2e")
            ref_b = df.incore.aux_e2(mol, aux, intor="int3c2e", aosym="s1")
            if cart:
                o, scale = cartesian_map(mol)
                p, aux_scale = cartesian_map(aux)
                ref_m = ref_m[np.ix_(p, p)]*aux_scale
                ref_b = ref_b[np.ix_(o, o, p)]*scale[:, :, None]*np.sqrt(aux_scale.diagonal())
            m, b = np.empty_like(ref_m), np.empty_like(ref_b)
            orb, fit = slices(mol), slices(aux)
            for k in fit:
                for j in fit:
                    read_block(file, m[j,k])
                for j in orb:
                    for i in orb:
                        read_block(file, b[i,j,k])
            for actual, ref in ((m, ref_m), (b, ref_b)):
                np.testing.assert_allclose(actual, ref, atol=1e-10, rtol=1e-11, equal_nan=False)
            c = np.random.default_rng(83).normal(size=(mol.nao, 3))/np.sqrt(mol.nao)
            density = c @ c.T
            # Separate integral errors from sensitivity to eigenvectors
            # near the cutoff. Always report the independent 1e-10 result.
            for cutoff, shared in ((1e-10, True), (1e-10, False), (1e-9, False)):
                ref_space = retained_space(ref_m, cutoff)
                space = ref_space if shared else retained_space(m, cutoff)
                if space.shape != ref_space.shape:
                    raise AssertionError("Different retained metric ranks")
                j, e = fitted_j(m, b, density, space)
                jr, er = fitted_j(ref_m, ref_b, density, ref_space)
                print(label, "cart" if cart else "sph", b.shape, "rank", space.shape[1],
                      cutoff, "shared" if shared else "independent", "max errors metric 3c J E",
                      *(f"{x:.4e}" for x in (abs(m-ref_m).max(), abs(b-ref_b).max(),
                                             abs(j-jr).max(), abs(e-er))), flush=True)
                np.testing.assert_allclose(e, er, atol=1e-8, rtol=1e-10, equal_nan=False)
                np.testing.assert_allclose(j, jr, atol=1e-8, rtol=1e-10, equal_nan=False)
        if file.read(1):
            raise ValueError("Unexpected trailing data")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as folder:
        tmp = Path(folder)
        (tmp/"probe.F90").write_text(DRIVER)
        subprocess.run(["gfortran", "-O2", "-fcheck=all", "-I", str(ROOT/"lioamber"),
                        "probe.F90", "-o", "probe"], cwd=tmp, check=True)
        aux = "def2-universal-jfit"
        fe = [("Fe", (0., 0., 0.))]
        f = [s for s in gto.basis.load("def2-tzvp", "Fe") if s[0] == 3]
        g = [s for s in gto.basis.load(aux, "Fe") if s[0] == 4]
        check(tmp, "Fe (ff|g)", fe, {"Fe": f}, {"Fe": g})
        atoms = [("Fe", (0.2,-0.7,0.3)), ("O", (2.8,1.1,-0.6)), ("H", (3.4,2.6,0.1))]
        check(tmp, "FeOH SVP", atoms, "def2-svp", aux)
        check(tmp, "FeOH TZVP", atoms, "def2-tzvp", aux)
        check(tmp, "RuO TZVP", [("Ru", atoms[0][1]), atoms[1]], "def2-tzvp", aux)
        check(tmp, "water cc-pVDZ", [("H", atoms[0][1]), *atoms[1:]], "cc-pvdz", aux)
        # Two identical s functions give an exact null mode; the g shell
        # also tests multiple contractions sharing the same exponents.
        duplicate = [[0, [0.5, 1.]], [0, [0.5, 1.]], [4, [0.3, 1., 0.1], [1.2, -0.1, 0.9]]]
        check(tmp, "redundant auxiliary", fe, {"Fe": f}, {"Fe": duplicate})
