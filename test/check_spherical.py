"""Optional CPU reference checks. Run python3 test/check_spherical.py [geometry.xyz].

Requires PySCF, NumPy, SciPy and gfortran. The optional XYZ file contains
one frame with element symbols or atomic numbers and coordinates in angstrom.
No basis files are installed. The legacy reader accepts one column per block
contraction, so shared primitive lists are repeated for that interchange only.
"""
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from pyscf import gto
from pyscf.data.elements import ELEMENTS
from scipy.sparse import block_diag
from test_basis_reader import MODULES, ROOT

DRIVER = MODULES + """
program reference
  use basis_subs
  implicit none
  integer :: n, stat, l, j
  integer, allocatable :: z(:), powers(:,:)
  real(8), allocatable :: t(:,:)
  type(molecular_shells) :: model
  read(*,*) n
  allocate(z(n))
  read(*,*) z
  call inspect_basis("basis","",.false.,z,model,stat)
  if (stat /= 0) error stop "inspection"
  do l=0,4
    powers = cartesian_powers(l)
    t = cartesian_to_spherical(l)
    do j=1,size(t,1)
      print *, powers(:,j), t(j,:)
    enddo
  enddo
  call dump(model%orbital)
  call dump(model%auxiliary)
contains
  subroutine dump(space)
    type(shell_space), intent(in) :: space
    integer :: i, k, a, b, ierr
    real(8), allocatable :: w(:,:)
    print *, space%first
    print *, space%first_sph
    do i=1,size(z)
      associate (shells => space%elements(z(i))%shells)
        do k=1,size(shells)
          call normalized_contractions(shells(k),w,ierr)
          if (ierr /= 0) error stop "normalization"
          do a=1,size(w,2)
            print *, shells(k)%l, size(w,1)
            do b=1,size(w,1)
              print *, shells(k)%exponents(b), w(b,a)
            enddo
          enddo
        enddo
      end associate
    enddo
  end subroutine
end program
"""


def block(z, name):
    columns = []
    for l, *rows in gto.basis.load(name, ELEMENTS[z]):
        alpha, *coeff = zip(*rows)
        for c in coeff:
            columns.append((l, list(zip(alpha, c))))
    lines = [f"{z} {sum(len(c) for _, c in columns)} {len(columns)}",
             " ".join(str(len(c)) for _, c in columns),
             " ".join(str(l) for l, _ in columns)]
    lines.extend(f"{a:.17g} {c:.17g}" for _, col in columns for a, c in col)
    return "\n".join(lines) + "\n"


def transforms(lines):
    result = []
    for l in range(5):
        nc = (l+1)*(l+2)//2
        rows = np.array([next(lines).split() for _ in range(nc)], float)
        # libcint orders x powers first, then y, both descending.
        order = sorted(range(nc), key=lambda i: tuple(rows[i, :3]), reverse=True)
        # libcint already uses normalized s and p. For higher l its Cartesian
        # polynomials have unit radial norm instead of unit x**l norm.
        factor = 1 if l < 2 else np.sqrt((2*l+1)/(4*np.pi))
        t = rows[order, 3:]*factor
        np.testing.assert_allclose(t, gto.cart2sph(l, normalized="sp"), atol=2e-14, rtol=0)
        result.append(t)
    return result


def check_space(lines, atoms, name, transforms):
    mol = gto.M(atom=atoms, basis=name, spin=sum(gto.charge(a) for a, _ in atoms) % 2,
                verbose=0, parse_arg=False)
    for cart in (True, False):
        offsets = np.fromstring(next(lines), dtype=int, sep=" ") - 1
        slices = mol.aoslice_by_atom(ao_loc=mol.ao_loc_nr(cart=cart))
        np.testing.assert_array_equal(offsets, np.r_[slices[:, 2], slices[-1, 3]])
    blocks = []
    for i in range(mol.nbas):
        l = mol.bas_angular(i)
        radial = mol.bas_ctr_coeff(i) * gto.gto_norm(l, mol.bas_exp(i))[:, None]
        for col in radial.T:
            degree, n = map(int, next(lines).split())
            if (degree, n) != (l, mol.bas_nprim(i)):
                raise ValueError("Unexpected contraction order")
            rows = np.array([next(lines).split() for _ in range(n)], float)
            np.testing.assert_array_equal(rows[:, 0], mol.bas_exp(i))
            np.testing.assert_allclose(rows[:, 1], col*np.sqrt((2*l+1)/(4*np.pi)),
                                       atol=1e-12, rtol=1e-11)
            blocks.append(transforms[l])
    t = block_diag(blocks, format="csr")
    s = mol.intor("int1e_ovlp_cart")
    projected = (t.T @ s) @ t
    error = np.max(np.abs(projected - mol.intor("int1e_ovlp_sph")))
    print(name, t.shape, "max |delta S|", error)
    if not error < 1e-10:
        raise AssertionError("Overlap transformation failed")


def check(tmp, atoms, orbital, auxiliary):
    z = [gto.charge(a) for a, _ in atoms]
    data = "".join("gaussian\n" + block(i, orbital) + block(i, auxiliary)
                   for i in sorted(set(z)))
    (tmp / "basis").write_text(data + "endbasis\n")
    out = subprocess.check_output(["./probe"], cwd=tmp, text=True,
                                  input=f"{len(z)}\n" + " ".join(map(str, z)) + "\n")
    lines = iter(out.splitlines())
    t = transforms(lines)
    for name in (orbital, auxiliary):
        check_space(lines, atoms, name, t)
    if next(lines, None) is not None:
        raise ValueError("Extra shell data")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as folder:
        tmp = Path(folder)
        (tmp / "probe.F90").write_text(DRIVER)
        subprocess.run(["gfortran", "-O2", "-fcheck=all", "-I", str(ROOT / "lioamber"),
                        "probe.F90", "-o", "probe"], cwd=tmp, check=True)
        atoms = [("Fe", (0., 0., 0.)), ("O", (1.4, -0.8, 0.7)), ("H", (1.7, -0.2, 1.4))]
        check(tmp, atoms, "cc-pvdz", "def2-universal-jfit")
        if len(sys.argv) > 1:
            xyz = Path(sys.argv[1]).read_text().splitlines()
            count = int(xyz[0])
            atoms = []
            for line in xyz[2:2+count]:
                atom, x, y, z = line.split()
                atoms.append((ELEMENTS[int(atom)] if atom.isdigit() else atom,
                              tuple(map(float, (x, y, z)))))
            if len(atoms) != count:
                raise ValueError("Incomplete XYZ frame")
        for orbital in ("def2-svp", "def2-tzvp"):
            check(tmp, atoms, orbital, "def2-universal-jfit")
