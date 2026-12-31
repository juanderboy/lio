// Dense reference for G2G level 3. Keep all centers in the Becke partition.
#include <cmath>
#include <vector>
#include "cpu/cpu_kernels.h"
#include "lebedev_590.h"

extern "C" void shell_grid3(int n, const int* z, const double* xyz,
                            const int* nr, const double* rm, const double* e50,
                            const double* w50, const double* e194, const double* w194,
                            int capacity, double* points, double* weights, int* count) {
  std::vector<unsigned> ids(n);
  std::vector<double> x(n), y(n), zz(n), radius(n), distances(n * n);
  for (int i = 0; i < n; ++i) {
    ids[i] = i;
    x[i] = xyz[3 * i];
    y[i] = xyz[3 * i + 1];
    zz[i] = xyz[3 * i + 2];
    radius[i] = 0.5 * rm[z[i]];
    for (int j = 0; j < i; ++j) {
      double dx = x[i] - x[j], dy = y[i] - y[j], dz = zz[i] - zz[j];
      double d = std::sqrt(dx * dx + dy * dy + dz * dz);
      if (d < 1e-10) {
        *count = -1;
        return;
      }
      distances[i * n + j] = distances[j * n + i] = d;
    }
  }
  int k = 0;
  for (int i = 0; i < n; ++i) {
    const int shells = 2 * nr[z[i]];
    const double dt = std::acos(-1.) / (shells + 1);
    for (int s = 1; s <= shells; ++s) {
      const double t = dt * s, u = std::cos(t);
      const double r = radius[i] * (1 + u) / (1 - u);
      const double wr = dt * std::sin(t) * r * r * radius[i] * 2 / ((1 - u) * (1 - u));
      const int size = r * 0.529177210903 < 0.20 ? 50 : (z[i] == 26 ? 590 : 194);
      const double* dirs = size == 50 ? e50 : e194;
      const double* w = size == 50 ? w50 : w194;
      for (int j = 0; j < size; ++j) {
        auto direction = [&](int axis) {
          return size == 590 ? G2G::kLebedev590[j][axis] : dirs[j + size * axis];
        };
        double px = x[i] + r * direction(0), py = y[i] + r * direction(1);
        double pz = zz[i] + r * direction(2);
        double becke = G2G::cpu_becke_weight_for_point(
            px, py, pz, i, ids.data(), n, x.data(), y.data(), zz.data(),
            radius.data(), distances.data(), n, true);
        double weight = wr * (size == 590 ? G2G::kLebedev590[j][3] : w[j]) * becke;
        if (weight == 0.) continue;
        if (k >= capacity) {
          *count = -1;
          return;
        }
        points[3 * k] = px;
        points[3 * k + 1] = py;
        points[3 * k + 2] = pz;
        weights[k++] = weight;
      }
    }
  }
  *count = k;
}
