"""Check the built-in Fe quadrature without requiring CUDA or SciPy."""
from itertools import product
from math import fsum, isclose, pi, prod
from pathlib import Path
import unittest


def odd_factorial(n):
    return prod(range(1, n + 1, 2))


class IronQuadrature(unittest.TestCase):
    def test_degree_41(self):
        table = Path(__file__).resolve().parents[1] / "g2g" / "lebedev_590.h"
        rows = [tuple(map(float, line.strip()[1:-2].split(",")))
                for line in table.read_text().splitlines()
                if line.strip().startswith("{")]
        self.assertEqual(len(rows), 590)
        points = set(rows)
        self.assertEqual(len(points), 590)
        for x, y, z, w in rows:
            self.assertGreater(w, 0)
            self.assertAlmostEqual(x*x + y*y + z*z, 1, places=14)
            # Sign symmetry makes every moment with an odd exponent zero.
            for a, b, c in product((-1, 1), repeat=3):
                self.assertIn((a*x, b*y, c*z, w), points)
        for i in range(21):
            for j in range(21 - i):
                for k in range(21 - i - j):
                    exact = (4*pi * prod(odd_factorial(2*n-1) for n in (i, j, k))
                             / odd_factorial(2*(i+j+k)+1))
                    actual = fsum(w*x**(2*i)*y**(2*j)*z**(2*k)
                                  for x, y, z, w in rows)
                    self.assertTrue(isclose(actual, exact, rel_tol=1e-12),
                                    (i, j, k, actual, exact))


if __name__ == "__main__":
    unittest.main()
