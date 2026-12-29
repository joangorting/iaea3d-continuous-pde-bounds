#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>
namespace independent {
void demand(bool good, const char *label) {
  if (!good) {
    std::fprintf(stderr, "%s\n", label);
    std::exit(2);
  }
}
// Widths in 10 cm steps, from the three nested profiles of Fig. 1.
int region(int i, int j, int k, int r, int t) {
  if (i < 0 || j < 0 || k < 0 || i >= 17 * r || j >= 17 * r || k >= 19 * t)
    return 0;
  int x = i / r, y = j / r, z = k / t;
  int shell = x < 7 ? 17 : x < 11 ? 15 : x < 13 ? 13 : x < 15 ? 11 : 7;
  if (y >= shell)
    return 0;
  if (!z)
    return 4;
  bool rod = (x == 0 || x == 7 || x == 8) && (y == 0 || y == 7 || y == 8);
  rod |= x >= 3 && x <= 4 && y >= 3 && y <= 4 && z >= 14;
  if (z == 18)
    return rod ? 5 : 4;
  if (rod)
    return 3;
  if (y >= (x < 5    ? 15
            : x < 9  ? 13
            : x < 11 ? 11
            : x < 13 ? 9
            : x < 15 ? 5
                     : 0))
    return 4;
  return y < (x < 3    ? 13
              : x < 7  ? 11
              : x < 9  ? 9
              : x < 11 ? 7
              : x < 13 ? 3
                       : 0)
             ? 2
             : 1;
}
} // namespace independent
