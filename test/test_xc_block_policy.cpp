// Standalone host test. Compile with a C++11 or later compiler.
#include "../g2g/xc_block_policy.h"
#include <cassert>
int main() {
  using G2G::xc_auto_limit;
  auto small = [](unsigned n) { return 2ull * n; };
  auto large = [](unsigned n) { return 8ull * n; };
  // Identical point counts, different local bases or available memory.
  assert(xc_auto_limit(3000, 10000, small) == 3000);
  assert(xc_auto_limit(3001, 10000, small) == 1024);
  assert(xc_auto_limit(3000, 10000, large) == 256);
  assert(xc_auto_limit(3000, 40000, large) == 3000);
  assert(xc_auto_limit(3000, 10200, large) == 256);
  assert(xc_auto_limit(3000, 0, large) == 0);
  // A padded pitch is monotone with plateaus.
  auto padded = [](unsigned n) { return (n / 32 + 1) * 32ull; };
  assert(xc_auto_limit(3000, 4096, padded) == 512);
  // If even a small tile exceeds the trigger, report insufficient room.
  assert(xc_auto_limit(3000, 1000, large) == 0);
  assert(xc_auto_limit(3000, 5000, large) == 256);
}
