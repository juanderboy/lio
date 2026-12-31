"""Check the standalone LIO coordinate routine without Amber or CUDA."""
from pathlib import Path
import subprocess
import tempfile
import unittest

SRC = Path(__file__).resolve().parents[1] / "lioamber"
DRIVER = """
program check_center
  implicit none
  real(8) :: qm(2,3), shift(3)
  real(8), allocatable :: all_atoms(:,:)
  integer :: i, nmm

  do i = 1, 4
    nmm = merge(0, 1, i == 3)
    allocate(all_atoms(2+nmm,3))
    shift = [4.d0, -6.d0, 2.d0]
    if (i > 2) shift = [-10.d0, 5.d0, 3.d0]
    qm(1,:) = shift + [1.d0, 2.d0, -3.d0]
    qm(2,:) = shift - [1.d0, 2.d0, -3.d0]
    all_atoms(1:2,:) = qm
    if (nmm == 1) all_atoms(3,:) = shift + [7.d0, -2.d0, 1.d0]
    call recenter_coords(qm, all_atoms, 2, nmm)
    if (any(qm(1,:) /= [1.d0, 2.d0, -3.d0])) error stop "QM center"
    if (any(qm(2,:) /= -qm(1,:))) error stop "QM symmetry"
    if (any(all_atoms(1:2,:) /= qm)) error stop "inconsistent QM arrays"
    if (nmm == 1) then
      if (any(all_atoms(3,:) /= [7.d0, -2.d0, 1.d0])) error stop "MM shift"
    end if
    deallocate(all_atoms)
  end do
end program
"""


class RecenterTest(unittest.TestCase):
    def test_repeated_and_translated_frames(self):
        source = (SRC / "input_read.f90").read_text()
        start = source.index("subroutine recenter_coords(")
        end = source.index("end subroutine recenter_coords", start)
        with tempfile.TemporaryDirectory() as tmp:
            driver = Path(tmp) / "check.F90"
            driver.write_text('#include "datatypes/datatypes.fh"\n' +
                              source[start:end] + "end subroutine recenter_coords\n" + DRIVER)
            subprocess.run(["gfortran", "-O2", "-fcheck=all", "-I", str(SRC),
                            str(driver), "-o", "check"], cwd=tmp, check=True)
            subprocess.run(["./check"], cwd=tmp, check=True)


if __name__ == "__main__":
    unittest.main()
