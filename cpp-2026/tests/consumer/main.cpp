// Built by the ctest `consumer` as a project of its own (see CMakeLists.txt next to this file).
#include "lmis/estimators.hpp"

#include <cmath>
#include <iostream>

// The unused parameter is a warning under -Wextra: this program's business, not the library's.
double twice(double value, int unused) { return 2.0 * value; }

int main() {
  const lmis::LinearGaussian linear(4, 0.8);
  lmis::Rng rng(1);
  const auto e = lmis::layered_mis(linear.model(), {200, 20, 20}, lmis::Target::focused, {}, rng);
  std::cout << twice(e.eig, 0) << ' ' << linear.eig_focused() << '\n';
  return std::isfinite(e.eig) ? 0 : 1;
}
