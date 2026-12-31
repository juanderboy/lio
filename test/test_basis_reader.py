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
DRIVER = """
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
program reader_test
  use basis_subs
  use basis_data
  implicit none
  integer :: status, z(1), i, population(0:120), orbital_size, fit_size, nraw, width
  logical :: orbital_found(0:120), fit_found(0:120)
  character(512) :: orbital_file, fit_file
  character(64) :: arg
  call get_command_argument(1, basis_set)
  call get_command_argument(2, fitting_set)
  call get_command_argument(3, arg)
  read(arg,*) z
  int_basis = fitting_set /= "external"
  call get_command_argument(4, arg)
  norm = arg /= "raw"
  if (z(1) == 26) then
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
  do i=1,2
    nshell = 99
    nshelld = 99
    call basis_init(basis_set, fitting_set, 1, z, status)
    if (status /= 0) then
      print *, "REJECTED", status
      stop
    endif
    if (sum(nshell) /= M .or. sum(nshelld) /= Md) error stop "bad shell counts"
    if (any(nuc /= 1) .or. any(nucd /= 1)) error stop "wrong center"
    print '(a,4(1x,i0))', "OK", M, Md, maxval(ncont), maxval(ncontd)
    if (.not. int_basis .and. M == 1 .and. Md == 1) then
      if (a(1,ncont(1)) /= ncont(1) .or. ad(1,ncontd(1)) /= ncontd(1)) error stop "lost primitive"
      if (c_raw(1,ncont(1)) /= 0.5d0) error stop "lost coefficient"
    endif
    call basis_deinit()
  enddo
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
