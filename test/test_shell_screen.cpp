#include "../g2g/shell_screen.h"
#include <cassert>

int main() {
  // A diffuse f shell alone must keep atom zero in the neighboring sphere,
  // even though its tight s shell is already outside the cutoff.
  const double xyz[] = {0, 0, 0, 8, 0, 0, 30, 0, 0};
  const int atom[] = {0, 0, 1, 2}, ell[] = {0, 3, 0, 0};
  const double bounds[] = {3, 3, 1, .2, .4, 1, 1, 1, 1, 1, 1, 1};
  G2G::ShellScreen screen(3, xyz, 4, atom, ell, bounds);
  auto near = screen.select({8, 0, 0}, 1, 1.);
  assert(near && !near->active[0] && near->active[1]);
  assert((near->centers == std::vector<unsigned>{0, 1}));
  auto far = screen.select({30, 0, 0}, 2, 1.);
  assert(far && !far->active[1] && far->centers.size() == 1);
  auto cube = screen.select({0, 0, 0}, -1, 0.);
  assert(cube && cube->active[0] && cube->active[1]);
  assert(std::count(cube->centers.begin(), cube->centers.end(), 0) == 1);
  assert(!screen.select({100, 0, 0}, -1, 0.));
}
