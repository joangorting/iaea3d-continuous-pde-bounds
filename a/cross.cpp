#include "core.hpp"
#include <cstdio>
#include <cstring>
#include <string>
using I = __int128;
using L = long long;
void check(bool b, const char *label) {
  if (!b) {
    fprintf(stderr, "%s\n", label);
    exit(1);
  }
}
void put(I x) {
  if (x < 0) {
    putchar('-');
    x = -x;
  }
  if (x >= 10)
    put(x / 10);
  putchar('0' + int(x % 10));
}
struct Four {
  L f[4];
};
void symmetry(Four x, Four y) {
  for (int g = 0; g < 4; g++)
    check(x.f[g] == y.f[g], "asymmetric-field");
}
struct Stream {
  int n, gt, M, X;
  FILE *fp = nullptr;
  vector<Four> node[3];
  Stream(int n_, int gt_) : n(n_), gt(gt_), M(17 * n_), X(2 * M + 1) {
    for (auto &a : node)
      a.resize(X * X);
  }
  Four read4() {
    unsigned char raw[20];
    check(fread(raw, 1, 20, fp) == 20, "witness-short");
    Four x;
    for (int g = 0; g < 4; g++) {
      unsigned long long v = 0;
      memcpy(&v, raw + 5 * g, 5);
      x.f[g] = L(v ^ (1LL << 39)) - (1LL << 39);
    }
    return x;
  }
  void readPlane(int z, vector<Four> &dest) {
    if (z % 16 == 0) {
      string path = "witness/" + to_string(n) + "_" + to_string(gt) + "_" +
                    to_string(z / 16) + ".i40";
      fp = fopen(path.c_str(), "rb");
      check(fp, "chunk-open");
    }
    for (int y = 0; y < X; y++)
      for (int x = y; x < X; x++)
        if (mat((x - 1) / 2, (y - 1) / 2, 0, n, n)) {
          Four t = read4();
          dest[x + X * y] = dest[y + X * x] = t;
        }
    for (int y = 0; y < X; y++)
      for (int x = y + 1; x < X; x++)
        symmetry(dest[x + X * y], dest[y + X * x]);
    if (z & 1)
      for (int y = 0; y < M; y++)
        for (int x = y; x < M; x++)
          if (mat(x, y, 0, n, n))
            (void)read4();
    if (z % 16 == 15 || z == 38 * n)
      check(fgetc(fp) == EOF && !ferror(fp) && !fclose(fp), "chunk-size");
  }
};
int main(int argc, char **argv) {
  check(argc == 2 && string(argv[1]) == "16", "case");
  int n = 16, M = 17 * n, X = 2 * M + 1;
  Stream s4692(n, 4692), s5000(n, 5000);
  s4692.readPlane(0, s4692.node[0]);
  s5000.readPlane(0, s5000.node[0]);
  I modal[6][6][26][3] = {};
  int face_counts[2] = {};
  for (int k = 0; k < 19 * n; k++) {
    s4692.readPlane(2 * k + 1, s4692.node[1]);
    s4692.readPlane(2 * k + 2, s4692.node[2]);
    s5000.readPlane(2 * k + 1, s5000.node[1]);
    s5000.readPlane(2 * k + 2, s5000.node[2]);
    for (int y = 0; y < M; y++)
      for (int x = 0; x < M; x++) {
        int q = mat(x, y, k, n, n);
        if (!q)
          continue;
        for (int l = 0; l < 6; l++) {
          int ax = l / 2, sign = l % 2 ? 1 : -1;
          bool axis = (l == 0 && !x) || (l == 2 && !y);
          if (axis)
            continue;
          if (mat(x + (ax == 0) * sign, y + (ax == 1) * sign,
                  k + (ax == 2) * sign, n, n))
            continue;
          int t = 4 + (ax == 2);
          face_counts[ax == 2]++;
          L m5[9], m4[9];
          int idx = 0;
          if (ax == 0) {
            int ix = 2 * x + (l % 2 ? 2 : 0);
            for (int dz = 0; dz < 3; dz++)
              for (int dy = 0; dy < 3; dy++, idx++) {
                int off = ix + X * (2 * y + dy);
                m5[idx] = s5000.node[dz][off].f[0];
                m4[idx] = s4692.node[dz][off].f[1];
              }
          } else if (ax == 1) {
            int iy = 2 * y + (l % 2 ? 2 : 0);
            for (int dz = 0; dz < 3; dz++)
              for (int dx = 0; dx < 3; dx++, idx++) {
                int off = (2 * x + dx) + X * iy;
                m5[idx] = s5000.node[dz][off].f[0];
                m4[idx] = s4692.node[dz][off].f[1];
              }
          } else {
            int dz = l % 2 ? 2 : 0;
            for (int dy = 0; dy < 3; dy++)
              for (int dx = 0; dx < 3; dx++, idx++) {
                int off = (2 * x + dx) + X * (2 * y + dy);
                m5[idx] = s5000.node[dz][off].f[0];
                m4[idx] = s4692.node[dz][off].f[1];
              }
          }
          auto xform = [](L m[9]) {
            for (int s : {1, 3})
              for (int u = 0; u < 3; u++) {
                int r = s == 1 ? 3 * u : u;
                L a = m[r], b = m[r + s], c = m[r + 2 * s];
                m[r] = a + 4 * b + c;
                m[r + s] = 3 * (c - a);
                m[r + 2 * s] = 2 * (a + c) - 4 * b;
              }
          };
          xform(m5);
          xform(m4);
          for (int i = 0; i < 9; i++) {
            int w = (2 * (i % 3) + 1) * (2 * (i / 3) + 1);
            modal[q][t][w][0] += I(m5[i]) * m4[i];
            modal[q][t][w][1] += I(m5[i]) * m5[i];
            modal[q][t][w][2] += I(m4[i]) * m4[i];
          }
        }
      }
    s4692.node[0].swap(s4692.node[2]);
    s5000.node[0].swap(s5000.node[2]);
  }
  printf("cross A 1021 4692 5000 %d "
         "d51684349e1fa0bf3e7945a547bc17b80a407a157fd77e66df440e000aef1d9e\n"
         "counts %d %d\n",
         n, face_counts[0], face_counts[1]);
  for (int q = 1; q <= 5; q++)
    for (int t = 4; t <= 5; t++)
      for (int w = 1; w <= 25; w++) {
        auto z = modal[q][t][w];
        if (z[0] || z[1] || z[2]) {
          printf("row %d %d %d", q, t, w);
          for (int u = 0; u < 3; u++) {
            putchar(' ');
            put(z[u]);
          }
          puts("");
        }
      }
  puts("end");
  return 0;
}
