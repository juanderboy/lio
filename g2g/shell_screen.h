#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <vector>

namespace G2G {
// Preserve the Cartesian production criterion for l=0,1,2.
inline bool spd_significant(int type, double exponent, double d2, double cutoff) {
  using std::abs;
  using std::log;
  using std::pow;
  using std::sqrt;
  switch (type) {
    case 0:
      return (exponent * d2 <
              cutoff - log(pow((2. * exponent / M_PI), 3)) / 4);
      break;
    default: {
      double x = 1;
      double delta;
      double e = 0.1;
      double factor = pow((2.0 * exponent / M_PI), 3);
      factor = sqrt(factor * 4.0 * exponent);
      double norm = (type == 1 ? sqrt(factor) : abs(factor));
      int iters = 0;
      do {
        double div = (type == 1 ? log(x) : 2 * log(x));
        double x1 = sqrt((cutoff - log(norm) + div) / exponent);
        delta = abs(x - x1);
        x = x1;
        // Cap iterations: the fixed-point normally converges in a few steps;
        // the bound only guards a pathological non-converging input.
      } while (delta > e && ++iters < 1000);
      return (sqrt(d2) < x);
    } break;
  }
}

// For each normalized spherical component, C bounds the sum of absolute
// polynomial/primitive coefficients. For r >= 1 the value and each first
// derivative are bounded by C*(1+l+2*amax)*r^(l+1)*exp(-amin*r^2).
// Find an outer radius on the decreasing branch; do not screen at nodes.
inline double outer_radius(int l, double amin, double amax, double c) {
  double r = std::max(1., std::sqrt((l + 1) / (2 * amin)));
  const double scale = std::log(c) + std::log(1 + l + 2 * amax);
  auto significant = [&](double x) {
    return scale + (l + 1) * std::log(x) - amin * x * x > -16.;
  };
  if (!significant(r)) return r;
  double hi = r * 2;
  while (significant(hi)) hi *= 2;
  for (int i = 0; i < 48; ++i) {
    double mid = (r + hi) / 2;
    if (significant(mid)) r = mid;
    else hi = mid;
  }
  return hi;
}

struct ShellGroup {
  std::vector<unsigned> centers;
  std::vector<signed char> active;
};

// Shell indices are independent of Cartesian multiplicities. One decision
// covers every contraction, magnetic component and spatial derivative.
class ShellScreen {
  using Key = std::array<int, 4>;
  const double* xyz;
  const int *atom, *ell;
  const double* alpha;
  std::vector<double> radius;
  std::array<double, 3> lo{}, hi{};
  std::map<Key, ShellGroup> groups;
  static constexpr double side = 8.;
 public:
  ShellScreen(int n, const double* positions, int ns, const int* centers,
              const int* angular, const double* bounds)
      : xyz(positions), atom(centers), ell(angular), alpha(bounds), radius(ns) {
    if (!ns) return;
    std::vector<double> extent(n);
    for (int s = 0; s < ns; ++s) {
      double a = alpha[3*s];
      if (ell[s] >= 3)
        radius[s] = outer_radius(ell[s], a, alpha[3*s+1], alpha[3*s+2]);
      extent[atom[s]] = std::max({extent[atom[s]], 2*std::sqrt(10./a), radius[s]});
    }
    for (int d = 0; d < 3; ++d) {
      lo[d] = xyz[d] - extent[0];
      hi[d] = xyz[d] + extent[0];
      for (int i = 1; i < n; ++i) {
        lo[d] = std::min(lo[d], xyz[3*i+d] - extent[i]);
        hi[d] = std::max(hi[d], xyz[3*i+d] + extent[i]);
      }
    }
  }

  const ShellGroup* select(const std::array<double,3>& p, int sphere, double r) {
    Key key{{sphere,0,0,0}};
    for (int d = 0; d < 3; ++d) {
      if (p[d] < lo[d] || p[d] > hi[d]) return nullptr;
      if (sphere < 0) key[d+1] = std::floor((p[d]-lo[d])/side);
    }
    auto entry = groups.emplace(key, ShellGroup{});
    auto& group = entry.first->second;
    if (!entry.second) return &group;
    for (size_t s = 0; s < radius.size(); ++s) {
      int i = atom[s];
      double d2 = 0;
      for (int d = 0; d < 3; ++d) {
        double x = xyz[3*i+d];
        double edge = lo[d] + side*key[d+1];
        double delta = sphere < 0 ? std::max({0., edge-x, x-edge-side})
                                  : x-xyz[3*sphere+d];
        d2 += delta*delta;
      }
      if (sphere >= 0) {
        double delta = std::max(0., std::sqrt(d2)-r);
        d2 = delta*delta;
      }
      bool keep = ell[s] < 3 ? spd_significant(ell[s], alpha[3*s], d2, 10.)
                             : d2 <= radius[s]*radius[s];
      group.active.push_back(keep);
      if (keep && (group.centers.empty() || group.centers.back() != unsigned(i)))
        group.centers.push_back(i);
    }
    return &group;
  }
};
}  // namespace G2G
