#pragma once
#include <algorithm>
#include <cstddef>

namespace G2G {
// Conservative policy for the experimental, opt-in automatic path.
// A parent must exceed 60% before splitting. Once triggered, aim for
// <=25% per tile, leaving room for live scratch and persistent data.
template<class Estimate>
unsigned xc_auto_limit(unsigned points, std::size_t available, Estimate bytes) {
  if (!points) return 0;
  const std::size_t trigger = available / 5 * 3 + available % 5 * 3 / 5;
  if (bytes(points) <= trigger) return points;
  const std::size_t target = available / 4;
  // Avoid an explosion of tiny groups if fixed map storage alone is large.
  unsigned limit = std::min(256u, points);
  if (bytes(limit) > trigger) return 0;
  // Quantize down to avoid changing the partition for small changes in
  // free memory between successive evaluations of the same geometry.
  while (limit <= points / 2 && bytes(2 * limit) <= target) limit *= 2;
  return limit;
}
}  // namespace G2G
