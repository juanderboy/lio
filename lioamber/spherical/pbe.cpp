// Dense reference grid, Fortran layout (rho, dx, dy, dz) x points x spins.
#include <cmath>
#define __forceinline__ inline
#include "pointxc/pbeCS.h"
#include "pointxc/pbe_partials.h"

extern "C" void shell_pbe_points(int n, const double* rho, const double* weights,
                                 double* deriv, double* energy, double* local) {
  *energy = 0;
  for (int i = 0; i < n; ++i) {
    auto spin = [&](int s) {
      const double* p = rho + 4 * (s * n + i);
      return G2G::SpinPoint{p[1], p[2], p[3], std::fmax(0., p[0])};
    };
    auto v = G2G::open_partials(spin(0), spin(1));
    if (local) local[i] = v.energy;
    *energy += weights[i] * v.energy;
    for (int s = 0; s < 2; ++s) {
      double* p = deriv + 4 * (s * n + i);
      p[0] = weights[i] * v.d[s].r;
      p[1] = weights[i] * v.d[s].x;
      p[2] = weights[i] * v.d[s].y;
      p[3] = weights[i] * v.d[s].z;
    }
  }
}
