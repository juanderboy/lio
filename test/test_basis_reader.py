"""Exercise the Fortran basis reader with bounds checks, without CUDA or Amber.

Run with python3 test/test_basis_reader.py from any build configuration.
The two stubs supply only the normalization constant and element label.
"""
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
FIT = "DZVP Coulomb Fitting"
MODULES = """
module constants_mod
  real(8), parameter :: PI32 = acos(-1.d0)**1.5d0
end module
module fileio
contains
  subroutine atom_name(z, name)
    integer, intent(in) :: z
    character(3), intent(out) :: name
    write(name,'(i3)') z
  end subroutine
end module
#include "basis_data.f90"
"""
DRIVER = MODULES + """
program reader_test
  use basis_subs
  use basis_data
  implicit none
  integer :: status, z(1), i, population(0:120), orbital_size, fit_size, nraw, width
  logical :: orbital_found(0:120), fit_found(0:120)
  character(512) :: orbital_file, fit_file
  character(64) :: arg
  type(molecular_shells) :: inspected
  call get_command_argument(1, basis_set)
  if (basis_set == "multi") then
    call test_multicenter()
    print *, "MULTICENTER"
    stop
  endif
  if (basis_set == "inspect") then
    call test_inspection()
    print *, "INSPECTED"
    stop
  endif
  call get_command_argument(2, fitting_set)
  call get_command_argument(3, arg)
  read(arg,*) z
  int_basis = fitting_set /= "external"
  call get_command_argument(4, arg)
  norm = arg /= "raw"
  if (z(1) == 26) then
    if (basis_set == "DZVP" .and. fitting_set == "DZVP Coulomb Fitting") then
      block
        type(molecular_shells) :: model
        call inspect_basis(basis_set,fitting_set,.true.,z,model,status)
        if (status /= 0) error stop "DZVP inspection"
        if (model%orbital%ncart /= 26 .or. model%auxiliary%ncart /= 55) error stop "DZVP dimensions"
      end block
    endif
    ! Simulate reusing storage from a successful read of a different table.
    orbital_found = .true.
    fit_found = .true.
    population = 0
    population(26) = 1
    orbital_file = basis_set
    fit_file = fitting_set
    call basis_set_size(orbital_size, fit_size, nraw, width, orbital_found, fit_found, &
                        orbital_file, fit_file, population, z, 1, int_basis, status)
    if (status /= 0) error stop "unexpected sizing error"
    if (orbital_found(26) .neqv. (orbital_size > 0)) error stop "stale orbital coverage"
    if (fit_found(26) .neqv. (fit_size > 0)) error stop "stale fitting coverage"
  endif
  call inspect_basis(basis_set,fitting_set,int_basis,z,inspected,status)
  do i=1,2
    nshell = 99
    nshelld = 99
    call basis_init(basis_set, fitting_set, 1, z, status)
    if (status /= 0) then
      print *, "REJECTED", status
      stop
    endif
    if (.not. allocated(inspected%atomic_numbers)) error stop "inspection failed"
    call check_tables(inspected%orbital,z(1),nuc,ncont,indexii,a,c,c_raw)
    call check_tables(inspected%auxiliary,z(1),nucd,ncontd,indexiid,ad,cd)
    if (sum(nshell) /= M .or. sum(nshelld) /= Md) error stop "bad shell counts"
    if (any(nuc /= 1) .or. any(nucd /= 1)) error stop "wrong center"
    print '(a,4(1x,i0))', "OK", M, Md, maxval(ncont), maxval(ncontd)
    if (.not. int_basis .and. M == 1 .and. Md == 1) then
      if (a(1,ncont(1)) /= ncont(1) .or. ad(1,ncontd(1)) /= ncontd(1)) error stop "lost primitive"
      if (c_raw(1,ncont(1)) /= 0.5d0) error stop "lost coefficient"
    endif
    call basis_deinit()
  enddo
contains
  ! Single-center reference expansion independent of reorder_basis.
  subroutine check_tables(space,element,centers,lengths,permutation,expo,coef,raw)
    use constants_mod, only: PI32
    type(shell_space), intent(in) :: space
    integer, intent(in) :: element,centers(:),lengths(:),permutation(:)
    real(8), intent(in) :: expo(:,:),coef(:,:)
    real(8), optional, intent(in) :: raw(:,:)
    integer :: l,j,k,row,original,n,width
    real(8) :: alpha,expected

    if (space%ncart /= size(centers)) error stop "table size"
    row = 0
    do l=0,2
      original = 0
      do j=1,size(space%elements(element)%shells)
        associate (sh => space%elements(element)%shells(j))
          width = size(cartesian_powers(sh%l),2)
          if (sh%l == l) then
            n = size(sh%exponents)
            do k=1,width
              row = row+1
              if (permutation(row) /= original+k) error stop "permutation"
              if (centers(row) /= 1 .or. lengths(row) /= n) error stop "metadata"
              if (any(expo(row,:n) /= sh%exponents)) error stop "table exponents"
              if (present(raw)) then
                if (any(raw(row,:n) /= sh%coefficients(:,1))) error stop "raw table"
              endif
              block
                integer :: prim
                do prim=1,n
                  alpha = sh%exponents(prim)
                  expected = sh%coefficients(prim,1)
                  if (norm) expected = expected * sqrt(sqrt(8.d0*alpha**3)*(4.d0*alpha)**l/PI32)
                  if (abs(coef(row,prim)-expected) > 1.d-13*max(1.d0,abs(expected))) error stop "coefficient"
                enddo
              end block
            enddo
          endif
          original = original+width
        end associate
      enddo
    enddo
    if (row /= space%ncart) error stop "incomplete expansion"
  end subroutine

  subroutine test_multicenter()
    integer :: pass, stat
    norm = .false.
    do pass=1,2
      int_basis = pass == 1
      if (int_basis) then
        call basis_init("orb","aux",3,[1,26,1],stat)
      else
        call basis_init("basis","",3,[1,26,1],stat)
      endif
      if (stat /= 0) error stop "multicenter read"
      if (M /= 6 .or. Md /= 7) error stop "multicenter dimensions"
      if (any(nuc /= [2,1,3,2,2,2])) error stop "orbital centers"
      if (any(indexii /= [4,5,6,1,2,3])) error stop "orbital permutation"
      if (any(a(:,1) /= [2,3,3,1,1,1])) error stop "orbital exponents"
      if (any(atmin /= 1.d0)) error stop "running minimum"
      if (any(nns /= 1) .or. any(nnp /= [0,3,0]) .or. any(nnd /= 0)) error stop "center counts"
      if (any(nucd /= [2,1,1,1,3,3,3])) error stop "auxiliary centers"
      if (int_basis) then
        if (any(indexiid /= [7,1,2,3,4,5,6])) error stop "internal auxiliary order"
      else
        if (any(indexiid /= [1,2,3,4,5,6,7])) error stop "external auxiliary order"
      endif
      call basis_deinit()
    enddo
  end subroutine

  subroutine test_inspection()
    type(molecular_shells) :: inside, outside
    integer, parameter :: atoms(3) = [1,26,1]
    integer :: l, j, k, stat
    integer, allocatable :: powers(:,:)

    block
      type(contracted_shell) :: sh
      real(8), allocatable :: t(:,:), w(:,:)
      t = cartesian_to_spherical(2)
      if (any(shape(t) /= [6,5])) error stop "d dimensions"
      if (abs(t(2,1)-sqrt(3.d0)) > 1.d-14 .or. abs(t(6,3)-1.d0) > 1.d-14) error stop "d phases"
      if (size(cartesian_to_spherical(5)) /= 0) error stop "unsupported l"
      sh%l = 0
      sh%exponents = [1.d0,2.d0]
      sh%coefficients = reshape([1.d0,0.d0,0.d0,-2.d0],[2,2])
      call normalized_contractions(sh,w,stat)
      if (stat /= 0) error stop "general contraction"
      if (abs(w(2,2)+(4.d0/acos(-1.d0))**0.75d0) > 1.d-14) error stop "sign"
      sh%coefficients(:,1) = 0
      call normalized_contractions(sh,w,stat)
      if (stat == 0 .or. allocated(w)) error stop "null contraction"
    end block
    do l=0,4
      powers = cartesian_powers(l)
      if (size(powers,2) /= (l+1)*(l+2)/2) error stop "component count"
      if (any(powers < 0) .or. any(sum(powers,dim=1) /= l)) error stop "invalid powers"
      do j=1,size(powers,2)
        do k=1,j-1
          if (all(powers(:,j) == powers(:,k))) error stop "duplicate component"
        enddo
      enddo
      if (l == 2) then
        if (any(powers /= reshape([2,0,0, 1,1,0, 0,2,0, 1,0,1, 0,1,1, 0,0,2],[3,6]))) error stop "d order"
      endif
    enddo
    call inspect_basis("orb","aux",.true.,atoms,inside,stat)
    if (stat /= 0) error stop "internal"
    call inspect_basis("basis","",.false.,atoms,outside,stat)
    if (stat /= 0) error stop "external"
    if (any(inside%atomic_numbers /= atoms) .or. any(outside%atomic_numbers /= atoms)) error stop "centers"
    call compare(inside%orbital,outside%orbital,[1,2,18,19])
    call compare(inside%auxiliary,outside%auxiliary,[1,4,19,22])
    associate (fe => inside%orbital%elements(26)%shells)
      if (size(fe) /= 2 .or. any(fe%l /= [2,3])) error stop "Fe shells"
      if (any(fe(1)%exponents /= [8.d0,2.d0])) error stop "exponents"
      if (any(fe(1)%coefficients(:,1) /= [-0.25d0,0.75d0])) error stop "raw coefficients"
      if (fe(2)%coefficients(1,1) /= 0.125d0) error stop "shell boundary"
    end associate
    if (inside%auxiliary%elements(26)%shells(1)%l /= 4) error stop "g auxiliary"
    call inspect_basis("basis","",.false.,[1,8],outside,stat)
    if (stat == 0 .or. allocated(outside%orbital%elements(1)%shells)) error stop "partial result"
    call inspect_basis("bad","",.false.,[1],outside,stat)
    if (stat == 0 .or. allocated(outside%atomic_numbers)) error stop "unsupported l"
    call inspect_basis("basis","",.false.,[26],outside,stat)
    if (stat /= 0 .or. outside%orbital%ncart /= 16) error stop "reuse"
    if (allocated(outside%orbital%elements(1)%shells)) error stop "unused element"
  end subroutine

  subroutine compare(left,right,offsets)
    type(shell_space), intent(in) :: left,right
    integer, intent(in) :: offsets(:)
    integer :: element,j
    if (left%ncart /= offsets(size(offsets))-1 .or. right%ncart /= left%ncart) error stop "dimension"
    if (any(left%first /= offsets) .or. any(right%first /= offsets)) error stop "offsets"
    do element=1,118
      if (element /= 1 .and. element /= 26) cycle
      associate (x => left%elements(element)%shells, y => right%elements(element)%shells)
        if (size(x) /= size(y)) error stop "shell count"
        do j=1,size(x)
          if (x(j)%l /= y(j)%l) error stop "momentum"
          if (any(shape(x(j)%coefficients) /= shape(y(j)%coefficients))) error stop "shape"
          if (any(x(j)%exponents /= y(j)%exponents)) error stop "exponents differ"
          if (any(x(j)%coefficients /= y(j)%coefficients)) error stop "coefficients differ"
        enddo
      end associate
    enddo
  end subroutine
end program
"""


def block(l=0, n=1, z=1):
    rows = "".join(f"{i}.0 0.5\n" for i in range(1, n+1))
    return f"{z} {n} 1\n{n}\n{l}\n{rows}"


class BasisReader(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.work = Path(tmp.name)
        cls.basis = cls.work / "dat" / "basis"
        (cls.basis / "fitting").mkdir(parents=True)
        (cls.work / "driver.F90").write_text(DRIVER)
        subprocess.run(["gfortran", "-fcheck=all", "-O0", "-I", str(ROOT / "lioamber"),
                        "driver.F90", "-o", "probe"], cwd=cls.work, check=True)

    def probe(self, orbital, fit, z, home=ROOT, raw=False):
        result = subprocess.run(["./probe", orbital, fit, str(z), "raw" if raw else "norm"],
                                cwd=self.work, env=dict(os.environ, LIOHOME=str(home)),
                                text=True, capture_output=True, timeout=15)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        return " ".join(result.stdout.split())

    def external(self, orbital, fit, raw=False):
        (self.work / "basis").write_text("gaussian\n"+orbital+fit+"endbasis\n")
        return self.probe("basis", "external", 1, raw=raw)

    def internal(self, orbital, fit, raw=False):
        for path, data in [(self.basis / "orb", orbital), (self.basis / "fitting" / "aux", fit)]:
            path.write_text("# comment\n\ngaussian\n"+data+"endbasis\n")
        return self.probe("orb", "aux", 1, self.work, raw)

    def test_shell_inspection(self):
        iron = "26 3 2\n2 1\n2 3\n8 -0.25\n2 0.75\n1 0.125\n"
        fit = block(4, z=26)
        (self.basis / "orb").write_text("# orbital\ngaussian\n"+iron+"gaussian\n"+block()+"endbasis\n")
        (self.basis / "fitting" / "aux").write_text("gaussian\n"+block(1)+"gaussian\n"+fit+"endbasis\n")
        (self.work / "basis").write_text("gaussian\n"+block()+block(1)+"gaussian\n"+iron+fit+"endbasis\n")
        (self.work / "bad").write_text("gaussian\n"+block()+block(5)+"endbasis\n")
        self.assertIn("INSPECTED", self.probe("inspect", "", 1, self.work))

    def test_iron_coverage(self):
        self.assertEqual(self.probe("DZVP", FIT, 26).count("OK 26 55 "), 2)
        for orb, fit in [("TZVP", FIT), ("DZVP", "TZVP Coulomb Fitting"),
                         ("TZVP", "TZVP Coulomb Fitting")]:
            out = self.probe(orb, fit, 26)
            self.assertIn("REJECTED", out)
            self.assertIn("TZVP", out)
            self.assertIn("center= 1", out)
            for role, name in [("orbital", orb), ("auxiliary", fit)]:
                self.assertEqual("Missing "+role in out, name.startswith("TZVP"))

    def test_multicenter_order(self):
        iron = "26 2 2\n1 1\n1 0\n1 0.5\n2 -0.25\n"
        hydrogen = block().replace("1.0 0.5", "3.0 0.5")
        fit_fe, fit_h = block(z=26), block(1)
        (self.basis / "orb").write_text("gaussian\n"+iron+"gaussian\n"+hydrogen+"endbasis\n")
        (self.basis / "fitting" / "aux").write_text("gaussian\n"+fit_h+"gaussian\n"+fit_fe+"endbasis\n")
        (self.work / "basis").write_text("gaussian\n"+iron+fit_fe+"gaussian\n"+hydrogen+fit_h+"endbasis\n")
        self.assertIn("MULTICENTER", self.probe("multi", "", 1, self.work))

    def test_spd_tables(self):
        orbital = "1 4 3\n2 1 1\n2 0 1\n2 -0.25\n1 0.75\n3 0.125\n4 -0.5\n"
        fit = "1 3 3\n1 1 1\n1 2 0\n5 0.5\n6 -0.25\n7 0.75\n"
        for read in (self.internal, self.external):
            for raw in (False, True):
                out = read(orbital, fit, raw)
                self.assertEqual(out.count("OK 10 10 2 1"), 2, out)

    def test_contractions(self):
        for read in (self.external, self.internal):
            for raw in (False, True):
                for n, m in [(2, 1), (1, 2), (13, 13)]:
                    with self.subTest(read=read.__name__, raw=raw, n=n, m=m):
                        out = read(block(n=n), block(n=m), raw)
                        self.assertEqual(out.count(f"OK 1 1 {n} {m}"), 2, out)

    def test_unsupported_shells(self):
        for read in (self.internal, self.external):
            for raw in (False, True):
                for bad, msg in [(block(3), "angular momentum"), (block(4), "angular momentum"),
                                 (block(-1), "angular momentum"), (block(n=14), "Too many primitives")]:
                    for role, args in [("orbital", (bad, block())), ("auxiliary", (block(), bad))]:
                        with self.subTest(read=read.__name__, raw=raw, role=role, bad=bad):
                            out = read(*args, raw=raw)
                            self.assertIn("REJECTED", out)
                            self.assertIn(msg, out)
                            self.assertIn(role, out)

    def test_invalid_input(self):
        for data in [block(z=121), block().replace("1 1 1", "1 2 1"),
                     block().replace("1.0", "-1.0"), block().replace("0.5", "NaN")]:
            self.assertIn("REJECTED", self.external(data, block()))

    def test_unused_high_shell(self):
        self.assertIn("OK 1 1", self.internal(block()+"gaussian\n"+block(4, z=26), block()))


if __name__ == "__main__":
    unittest.main()
