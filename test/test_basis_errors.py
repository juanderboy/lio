"""LIOsolo integration tests for fatal basis and pseudopotential errors."""
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

IRON = Path(__file__).resolve().parent / "LIO_test" / "04_2_ECP"
INPUT = (IRON / "fe3h2o.in").read_text()


@unittest.skipUnless(os.environ.get("LIOHOME"), "source the LIO build environment first")
class BasisErrors(unittest.TestCase):
    def check_rejection(self, text, message, ecp=None):
        binary = Path(os.environ["LIOHOME"]).resolve() / "liosolo" / "liosolo"
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)
            (path / "lio.in").write_text(text)
            (path / "geom.xyz").write_bytes((IRON / "fe3h2o.xyz").read_bytes())
            if ecp is not None:
                (path / "ECPPARAM").write_text(ecp)
            result = subprocess.run([binary, "-i", "lio.in", "-c", "geom.xyz", "-v"],
                                    cwd=path, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                    text=True, timeout=60)
        self.assertGreater(result.returncode, 0, result.stdout[-1200:])
        self.assertIn(message, result.stdout)
        self.assertNotIn("Starting SCF cycles", result.stdout)

    def test_missing_iron(self):
        self.check_rejection(INPUT.replace('basis_set = "SBKJC"', 'basis_set = "TZVP"'),
                             "Missing orbital basis for FE")
        self.check_rejection(INPUT.replace("&lio", '&lio\n fitting_set="TZVP Coulomb Fitting"', 1),
                             "Missing auxiliary basis for FE")

    def test_ecp_table(self):
        custom = INPUT.replace('tipeecp            = "SBKJC"', 'tipeecp = "USSERDEF"')
        self.check_rejection(custom, "Missing ECP parameter file")
        self.check_rejection(custom, "Missing ECP element", "END\n")
        self.check_rejection(custom, "Invalid ECP angular momentum", "O 0\nO-ECP 6 2\n")
        self.check_rejection(custom, "Invalid ECP term count", "O 0\nO-ECP 2 2\nlocal\n11\n")


if __name__ == "__main__":
    unittest.main()
