#include <algorithm>
#include "shell_screen.h"
#include <cmath>
#include <vector>
#include "cpu/cpu_kernels.h"
#include "lebedev_590.h"

extern "C" void shell_grid3(int n, const int* z, const double* xyz,
                            const int* nr, const double* rm, const double* e50,
                            const double* w50, const double* e194, const double* w194,
                            int capacity, double* points, double* weights, int* count,
                            int ns, const int* atom, const int* ell,
                            const double* bounds, signed char* mask, int* owner, double* raw) {
  G2G::ShellScreen screen(n, xyz, ns, atom, ell, bounds);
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
  std::vector<int> homes;
  for (int i = 0; i < n; ++i) {
    const int shells = 2 * nr[z[i]];
    const double dt = std::acos(-1.) / (shells + 1);
    const int first = shells - int(std::ceil(0.6 * shells)) + 1;
    const double u0 = std::cos(dt * first);
    const double sphere_radius = radius[i] * (1 + u0) / (1 - u0);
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
        const auto* group = ns ? screen.select({px, py, pz}, s >= first ? i : -1,
                                               sphere_radius) : nullptr;
        if (ns && (!group || group->centers.empty())) continue;
        const auto& local = ns ? group->centers : ids;
        const bool home = !ns || std::binary_search(local.begin(), local.end(), i);
        double becke = ns ? G2G::cpu_becke_weight_for_point(
            px, py, pz, i, local.data(), local.size(), x.data(), y.data(), zz.data(),
            radius.data(), distances.data(), n, home) : 1.;
        double weight = wr * (size == 590 ? G2G::kLebedev590[j][3] : w[j]) * becke;
        if (weight == 0.) continue;
        if (k >= capacity) {
          *count = -1;
          return;
        }
        if (ns) std::copy(group->active.begin(), group->active.end(), mask + size_t(k)*ns);
        points[3 * k] = px;
        points[3 * k + 1] = py;
        points[3 * k + 2] = pz;
        if (owner) owner[k] = i + 1;
        if (raw) raw[k] = wr * (size == 590 ? G2G::kLebedev590[j][3] : w[j]);
        if (!ns) homes.push_back(i);
        weights[k++] = weight;
      }
    }
  }
  // Screened groups use mutable selection state. Only distribute full-grid points.
  if (!ns) {
#pragma omp parallel for schedule(static) if(n > 4)
    for (int h = 0; h < k; ++h)
      weights[h] *= G2G::cpu_becke_weight_for_point(
          points[3*h], points[3*h+1], points[3*h+2], homes[h], ids.data(), n,
          x.data(), y.data(), zz.data(), radius.data(), distances.data(), n, true);
    int kept = 0;
    for (int h = 0; h < k; ++h) {
      if (weights[h] == 0.) continue;
      if (kept != h) {
        std::copy_n(points + 3*h, 3, points + 3*kept);
        weights[kept] = weights[h];
        if (owner) owner[kept] = owner[h];
        if (raw) raw[kept] = raw[h];
      }
      ++kept;
    }
    k = kept;
  }
  *count = k;
}

// Keep the full quadrature. Only permute point indices, splitting on the
// longest axis at tile boundaries. Break ties by the original point index.
namespace {
void split_points(const double* xyz, int* ids, int n, int tile) {
  if (n <= tile) return;
  double low[3], high[3];
  for (int d = 0; d < 3; ++d) {
    low[d] = high[d] = xyz[3 * (ids[0] - 1) + d];
    for (int i = 1; i < n; ++i) {
      double x = xyz[3 * (ids[i] - 1) + d];
      low[d] = std::min(low[d], x);
      high[d] = std::max(high[d], x);
    }
  }
  int axis = 0;
  for (int d = 1; d < 3; ++d)
    if (high[d] - low[d] > high[axis] - low[axis]) axis = d;
  int mid = ((n + tile - 1) / tile / 2) * tile;
  std::nth_element(ids, ids + mid, ids + n, [=](int a, int b) {
    double x = xyz[3 * (a - 1) + axis], y = xyz[3 * (b - 1) + axis];
    return x == y ? a < b : x < y;
  });
  split_points(xyz, ids, mid, tile);
  split_points(xyz, ids + mid, n - mid, tile);
}
}

extern "C" void shell_point_order(int n, int tile, const double* xyz, int* ids) {
  for (int i = 0; i < n; ++i) ids[i] = i + 1;
  split_points(xyz, ids, n, tile);
}
