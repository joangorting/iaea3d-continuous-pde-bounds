#pragma once
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;
auto start = chrono::steady_clock::now();
double elapsed() {
  return chrono::duration<double>(chrono::steady_clock::now() - start).count();
}
const char *mapxy[] = {"322232214", "222222214", "222222114",
                       "222222144", "32223114.", "22221144.",
                       "2211144..", "111444...", "4444....."};
int mat(int i, int j, int k, int n, int nz) { // n per 10, nz per 20
  if (min({i, j, k}) < 0 || max(i, j) >= 17 * n || k >= 19 * nz)
    return 0;
  int x = (i / n + 1) / 2, y = (j / n + 1) / 2, q = mapxy[y][x] - '0';
  if (q <= 0)
    return 0;
  if (k < nz)
    return 4;
  if (x == 2 && y == 2 && k >= 14 * nz)
    q = 3;
  if (k >= 18 * nz)
    return q == 3 ? 5 : 4;
  return q;
}
struct Phys {
  double d1, d2, a, b, s, f;
};
Phys ph[6] = {{},
              {1.5, .4, .03, .08, .02, .135},
              {1.5, .4, .03, .085, .02, .135},
              {1.5, .4, .03, .13, .02, .135},
              {2, .3, .04, .01, .04, 0},
              {2, .3, .04, .055, .04, 0}};
