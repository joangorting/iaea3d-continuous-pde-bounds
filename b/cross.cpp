#include "geometry.h"
#include <fstream>
#include <iostream>
using namespace independent;
using namespace std;
using Long = int64_t;
using Big = __int128;
using Quad = array<Long, 4>;
struct Reader {
  int n, m, law;
  ifstream file;
  vector<Quad> planes[3];
  Reader(int n_, int law_) : n(n_), m(17 * n_), law(law_) {
    int N = 2 * m + 1;
    for (auto &p : planes)
      p.resize(N * N);
  }
  Quad nextValue() {
    unsigned char bytes[20];
    demand(bool(file.read((char *)bytes, 20)), "short");
    Quad result;
    for (int f = 0; f < 4; f++) {
      Long a = bytes[5 * f + 4] >= 128 ? -1 : 0;
      for (int j = 4; j >= 0; j--)
        a = a * 256 + bytes[5 * f + j];
      result[f] = a;
    }
    return result;
  }
  void plane(int h) {
    int N = 2 * m + 1;
    if (h % 16 == 0)
      file.open("witness/" + to_string(n) + "_" + to_string(law) + "_" +
                    to_string(h / 16) + ".i40",
                ios::binary);
    demand(file.is_open(), "open");
    for (int j = 0; j < N; j++)
      for (int i = j; i < N; i++) {
        if (!region(max(0, i - 1) / 2, max(0, j - 1) / 2, 1, n, n))
          break;
        Quad x = nextValue();
        planes[h % 3][i * N + j] = x;
        planes[h % 3][j * N + i] = x;
      }
    if (h % 2)
      for (int j = 0; j < m; j++)
        for (int i = j; i < m; i++) {
          if (!region(i, j, 0, n, n))
            break;
          (void)nextValue();
        }
    if (h % 16 == 15 || h == 38 * n) {
      demand(file.peek() == EOF && !file.bad(), "long");
      file.close();
    }
  }
};
string decimal(Big a) {
  if (a < 0)
    return "-" + decimal(-a);
  if (a < 10)
    return string(1, char(48 + a));
  return decimal(a / 10) + char(48 + a % 10);
}
int main(int argc, char **argv) {
  demand(argc == 2 && string(argv[1]) == "16", "case");
  int n = 16, m = 17 * n, N = 2 * m + 1;
  Reader r4(n, 4692), r5(n, 5000);
  r4.plane(0);
  r5.plane(0);
  constexpr int M1[3][3] = {{4, 2, -1}, {2, 16, 2}, {-1, 2, 4}};
  Big nodal[6][6][3] = {};
  int counts[2] = {};
  for (int k = 0; k < 19 * n; k++) {
    r4.plane(2 * k + 1);
    r4.plane(2 * k + 2);
    r5.plane(2 * k + 1);
    r5.plane(2 * k + 2);
    int zidx[3] = {(2 * k) % 3, (2 * k + 1) % 3, (2 * k + 2) % 3};
    for (int i = 0; i < m; i++)
      for (int j = 0; j < m; j++) {
        int q = region(i, j, k, n, n);
        if (!q)
          break;
        for (int side = 0; side < 6; side++) {
          int dim = side / 2, sgn = (side % 2) * 2 - 1;
          bool mirror = (side == 0 && i == 0) || (side == 2 && j == 0);
          if (mirror)
            continue;
          if (region(i + sgn * (dim == 0), j + sgn * (dim == 1),
                     k + sgn * (dim == 2), n, n))
            continue;
          int t = dim == 2 ? 5 : 4;
          counts[dim == 2]++;
          Long u5[3][3], u4[3][3];
          if (dim == 0) {
            int ix = 2 * i + (side % 2 ? 2 : 0);
            for (int a = 0; a < 3; a++)
              for (int b = 0; b < 3; b++) {
                int pos = ix * N + (2 * j + a);
                u5[a][b] = r5.planes[zidx[b]][pos][0];
                u4[a][b] = r4.planes[zidx[b]][pos][1];
              }
          } else if (dim == 1) {
            int iy = 2 * j + (side % 2 ? 2 : 0);
            for (int a = 0; a < 3; a++)
              for (int b = 0; b < 3; b++) {
                int pos = (2 * i + a) * N + iy;
                u5[a][b] = r5.planes[zidx[b]][pos][0];
                u4[a][b] = r4.planes[zidx[b]][pos][1];
              }
          } else {
            int p = zidx[side % 2 ? 2 : 0];
            for (int a = 0; a < 3; a++)
              for (int b = 0; b < 3; b++) {
                int pos = (2 * i + a) * N + (2 * j + b);
                u5[a][b] = r5.planes[p][pos][0];
                u4[a][b] = r4.planes[p][pos][1];
              }
          }
          for (int a = 0; a < 3; a++)
            for (int b = 0; b < 3; b++)
              for (int c = 0; c < 3; c++)
                for (int d = 0; d < 3; d++) {
                  Long w = M1[a][b] * M1[c][d];
                  nodal[q][t][0] += Big(w) * u5[a][c] * u4[b][d];
                  nodal[q][t][1] += Big(w) * u5[a][c] * u5[b][d];
                  nodal[q][t][2] += Big(w) * u4[a][c] * u4[b][d];
                }
        }
      }
  }
  cout << "cross B 1021 4692 5000 " << n
       << " d51684349e1fa0bf3e7945a547bc17b80a407a157fd77e66df440e000aef1d9e\n"
       << "counts " << counts[0] << " " << counts[1] << "\n";
  for (int q = 1; q <= 5; q++)
    for (int t = 4; t <= 5; t++)
      if (nodal[q][t][0] || nodal[q][t][1] || nodal[q][t][2])
        cout << "row " << q << " " << t << " " << decimal(nodal[q][t][0]) << " "
             << decimal(nodal[q][t][1]) << " " << decimal(nodal[q][t][2])
             << "\n";
  cout << "end\n";
}
