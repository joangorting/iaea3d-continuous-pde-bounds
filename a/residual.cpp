#include "common.hpp"
#include <cstring>
int n, M, X, ds[] = {1, 3, 9}, off[3][9], w[27];
void check(bool b, const char *label) {
  if (!b) {
    fprintf(stderr, "%s\n", label);
    exit(1);
  }
}
using I = __int128;
using L = long long;
constexpr L W = 216LL << 36, T = 100000000000000LL;
L ct, gt;
void put(I x) {
  if (x < 0) {
    putchar('-');
    x = -x;
  }
  if (x >= 10)
    put(x / 10);
  putchar('0' + int(x % 10));
}
struct Bucket {
  I a[6][11][176][6] = {};
  void prod(int q, int type, int w, L *v) {
    auto z = a[q][type][w];
    z[0] += I(v[0]) * v[0];
    z[1] += I(v[1]) * v[1];
    z[2] += I(v[0]) * v[1];
    z[3] += I(v[2]) * v[3];
    z[4] += I(v[0]) * v[3];
    z[5] += I(v[1]) * v[2];
  }
  void dump() {
    for (int q = 1; q <= 5; q++)
      for (int t = 0; t < 11; t++)
        for (int j = 0; j < 176; j++) {
          auto z = a[q][t][j];
          bool used = false;
          for (int u = 0; u < 6; u++)
            used |= z[u] != 0;
          if (!used)
            continue;
          printf("row %d %d %d", q, t, j);
          for (int u = 0; u < 6; u++) {
            putchar(' ');
            put(z[u]);
          }
          puts("");
        }
  }
};
Bucket buckets[4];

struct Four {
  L f[4];
};
struct Cell {
  int q;
  Four pot;
  L v[27][4];
};
struct Side {
  L normal[9][4];
};
vector<Side> xface, yface, zlow, zhigh;
vector<Cell> bottom, top;
vector<Four> node[3];
int totals[11]; // five zones, interior, side, end, axis, partial tip, full tips
int diffusion(int q, int g) {
  return g < 2 ? (q <= 3 ? 15 : 20) : (q <= 3 ? 4 : 3);
}
void joinFace(const Cell &a, const Cell &b, int ax, Side &face) {
  int d = ds[ax], ell = ax == 2 ? 20 : 10;
  L den = 100000000000LL * ell;
  for (int m = 0; m < 9; m++)
    for (int g = 0; g < 4; g++) {
      int r = off[ax][m];
      auto A = a.v, B = b.v;
      check(A[r][g] + A[r + d][g] + A[r + 2 * d][g] ==
                B[r][g] - B[r + d][g] + B[r + 2 * d][g],
            "face-trace");
      L slope = diffusion(a.q, g) * (A[r + d][g] + 3 * A[r + 2 * d][g]) +
                diffusion(b.q, g) * (B[r + d][g] - 3 * B[r + 2 * d][g]);
      I val = I(slope) * (g < 2 ? ct : 10000000000LL) * n;
      if (!m)
        val += I(a.pot.f[g] - b.pot.f[g]) * 27 * ell *
               (den / (32 * n * (ax == 2 ? 4 : 1)));
      I z = (val + (val < 0 ? -den / 2 : den / 2)) / den;
      check(z > -10 * W && z < 10 * W, "flux-range");
      face.normal[m][g] = L(z);
    }
}
template <int bits> inline I sq(I x) {
  I y = ((x < 0 ? -x : x) + (I(1) << bits) - 1) >> bits;
  check(y < (I(1) << 62), "square");
  return I(L(y)) * L(y);
}
void validateFlux(bool axis, I actual, I required) {
  check(axis ? actual == 0 : actual == required,
        axis ? "axis-flux" : "interior-flux");
}
void symmetry(Four x, Four y) {
  for (int g = 0; g < 4; g++)
    check(x.f[g] == y.f[g], "asymmetric-field");
}
void exact(int a, int k, Bucket &res) {
  const int q = bottom[a].q;
  auto v = bottom[a].v;
  if (q < 4)
    for (int g = 0; g < 2; g++)
      res.a[q][0][0][g] += v[0][g];
  for (int i = 0; i < 27; i++)
    res.prod(q, 1, w[i], v[i]);
  const int btab[] = {0, 80, 85, 130, 10, 55};
  int Dm[4] = {q < 4 ? 15 : 20, q < 4 ? 15 : 20, q < 4 ? 4 : 3, q < 4 ? 4 : 3};
  int am[4] = {q < 4 ? 30 : 40, q < 4 ? 30 : 40, btab[q], btab[q]};
  int F = q < 4 ? 135 : 0, S0 = q < 4 ? 20 : 40, cm[4] = {F, S0, S0, F};
  L al[4] = {ct, ct, 10000000000LL, 10000000000LL};
  I flux[3][2][9][4], R[27][4];
  for (int i = 0; i < 27; i++)
    for (int g = 0; g < 4; g++)
      R[i][g] = (I(al[g]) * am[g] * v[i][g] -
                 I(10000000000LL) * cm[g] * v[i][g ^ 2]) *
                200;

  for (int l = 0; l < 6; l++) {
    int ax = l / 2, d = ds[ax], sign = l % 2 ? 1 : -1;
    int x = a % M, y = a / M;
    int b = mat(x + (ax == 0) * sign, y + (ax == 1) * sign,
                k + (ax == 2) * sign, n, n);
    bool axis = (l == 0 && !x) || (l == 2 && !y);
    for (int m = 0; m < 9; m++) {
      int r = off[ax][m];
      I *out = flux[ax][l % 2][m];
      if (b) {
        auto &side = ax == 2 ? (sign > 0 ? zhigh[a] : zlow[a])
                             : (ax == 0 ? xface[a - (sign < 0)]
                                        : yface[a - M * (sign < 0)]);
        for (int g = 0; g < 4; g++)
          out[g] = I(side.normal[m][g]) * T;
      } else if (!axis) {
        L tr[4];
        for (int g = 0; g < 4; g++) {
          tr[g] = v[r][g] + sign * v[r + d][g] + v[r + 2 * d][g];
          out[g] = -I(sign) * gt * al[g] * tr[g];
        }
        res.prod(q, 4 + (ax == 2), w[r], tr);
      } else
        for (int g = 0; g < 4; g++)
          out[g] = 0;
      if (axis)
        for (int g = 0; g < 4; g++)
          validateFlux(true, out[g], 0);
      for (int g = 0; g < 4; g++)
        R[r][g] -= sign * out[g] * (ax == 2 ? 1 : 2) * n;
    }
  }
  for (int g = 0; g < 4; g++)
    res.a[q][6][1][g] += sq<48>(R[0][g]);
  int Z0 = 20 * n * 30 * 360;
  auto split = [](int i) {
    return (i % 3 ? 4 : 0) + (i / 3 % 3 ? 4 : 0) + (i / 9 ? 1 : 0);
  };
  for (int ax = 0; ax < 3; ax++)
    for (int m = 0; m < 9; m++) {
      int r = off[ax][m], d = ds[ax], L0 = ax == 2 ? 20 : 10,
          share = ax == 2 ? 1 : 4;
      res.prod(q, 2 + (ax == 2), w[r],
               v[r + d]); // store separately below for degree 2
      res.prod(q, 8, w[r] * (ax == 2 ? 2 : 1), v[r + 2 * d]);
      int s2 = 5 * 360 * L0 * share / split(r + d),
          s3 = 3 * 360 * L0 * share / split(r + 2 * d);
      I df[4][4];
      for (int g = 0; g < 4; g++) {
        I l = flux[ax][0][m][g], h = flux[ax][1][m][g];
        I q2 = R[r + d][g] * s2, q3 = R[r + 2 * d][g] * s3;
        // Reconstruct the two endpoint traces from the four modal coefficients.
        I q0 = (h + l) * (Z0 / 2) - q2, q1 = (h - l) * (Z0 / 2) - q3;
        validateFlux(false, q0 - q1 + q2 - q3, l * Z0);
        validateFlux(false, q0 + q1 + q2 + q3, h * Z0);
        I scale = I(al[g]) * 1000 * Dm[g] * n * (Z0 / L0);
        I err0 = scale * 2 * v[r + d][g] - (h + l) * (Z0 / 2) + q2;
        I err1 = scale * 6 * v[r + 2 * d][g] - (h - l) * (Z0 / 2) + q3;
        df[0][g] = err0;
        df[1][g] = err1;
        df[2][g] = q2;
        df[3][g] = q3;
        res.a[q][7][w[r]][g] += sq<66>(err0);
        res.a[q][7][3 * w[r]][g] += sq<66>(err1);
        res.a[q][7][5 * w[r]][g] += sq<66>(q2);
        res.a[q][7][7 * w[r]][g] += sq<66>(q3);
      }
      for (int j = 0; j < 4; j++)
        for (int s : {-1, 1}) {
          int ww = w[r] * (2 * j + 1), t = s > 0 ? 9 : 10;
          res.a[q][t][ww][0] += sq<66>(df[j][0] + s * df[j][1]);
          res.a[q][t][ww][1] += sq<71>(27 * df[j][2] + s * 4 * df[j][3]);
        }
    }
}
FILE *stream;
Four read4() {
  unsigned char raw[20];
  check(fread(raw, 1, 20, stream) == 20, "witness-short");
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
    stream = fopen(path.c_str(), "rb");
    check(stream, "chunk-open");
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
        if (mat(x, y, 0, n, n)) {
          Four t = read4();
          top[x + M * y].pot = top[y + M * x].pot = t;
        }
  if (z % 16 == 15 || z == 38 * n)
    check(fgetc(stream) == EOF && !ferror(stream) && !fclose(stream),
          "chunk-size");
}
void load(int k) {
  readPlane(2 * k + 1, node[1]);
  readPlane(2 * k + 2, node[2]);
  for (int a = 0; a < M * M; a++) {
    int x = a % M, y = a / M, q = mat(x, y, k, n, n);
    top[a].q = q;
    if (!q)
      continue;
    totals[q - 1]++;
    auto v = top[a].v;
    for (int t = 0; t < 27; t++)
      for (int g = 0; g < 4; g++)
        v[t][g] = node[t / 9][2 * x + t % 3 + X * (2 * y + t / 3 % 3)].f[g];
    for (int j = 0; j < 3; j++)
      for (int t = 0; t < 9; t++)
        for (int g = 0; g < 4; g++) {
          int r = off[j][t], d = ds[j];
          L l = v[r][g], m = v[r + d][g], h = v[r + 2 * d][g];
          v[r][g] = l + 4 * m + h;
          v[r + d][g] = 3 * (h - l);
          v[r + 2 * d][g] = 2 * (l + h) - 4 * m;
        }
  }
  node[0].swap(node[2]);
}
int main(int argc, char **argv) {
  check(argc == 3, "args");
  check((string(argv[1]) == "8" || string(argv[1]) == "16") &&
            (string(argv[2]) == "4692" || string(argv[2]) == "5000"),
        "case");
  n = atoi(argv[1]);
  gt = atoi(argv[2]);
  check((n == 8 || n == 16) && (gt == 4692 || gt == 5000), "case");
  ct = gt == 4692 ? (n == 8 ? 10290737930LL : 10290737371LL)
                  : (n == 8 ? 10290695323LL : 10290694771LL);
  M = 17 * n;
  X = 2 * M + 1;
  for (auto &a : node)
    a.resize(X * X);
  for (auto t : {&xface, &yface, &zlow, &zhigh})
    t->resize(M * M);
  top.resize(M * M);
  bottom.resize(M * M);
  for (int i = 0; i < 27; i++)
    w[i] = (2 * (i % 3) + 1) * (2 * (i / 3 % 3) + 1) * (2 * (i / 9) + 1);
  for (int j = 0; j < 3; j++)
    for (int t = 0; t < 9; t++)
      off[j][t] = ds[(j + 1) % 3] * (t % 3) + ds[(j + 2) % 3] * (t / 3);
  readPlane(0, node[0]);
  load(0);
  for (int k = 0; k < 19 * n; k++) {
    bottom.swap(top);
    if (k + 1 < 19 * n)
      load(k + 1);
    for (int a = 0; a < M * M; a++)
      if (bottom[a].q) {
        int x = a % M, y = a / M;
        totals[8] += (!x) + (!y);
        for (int ax = 0; ax < 3; ax++) {
          int q = mat(x + (ax == 0), y + (ax == 1), k + (ax == 2), n, n);
          if (!q) {
            totals[6 + (ax == 2)]++;
            continue;
          }
          totals[5]++;
          if (ax == 2 && q == 3 && bottom[a].q != 3)
            totals[9 + (k + 1 == n)]++;
          joinFace(bottom[a], ax == 2 ? top[a] : bottom[a + (ax == 0 ? 1 : M)],
                   ax,
                   ax == 0   ? xface[a]
                   : ax == 1 ? yface[a]
                             : zhigh[a]);
        }
      }
    if (k == 0)
      totals[7] += 241 * n * n;
    parallel_for(4, [&](int t) {
      for (int a = t * M * M / 4; a < (t + 1) * M * M / 4; a++)
        if (bottom[a].q)
          exact(a, k, buckets[t]);
    });
    zlow.swap(zhigh);
  }
  printf("residual A 1021 %lld %d %lld "
         "d51684349e1fa0bf3e7945a547bc17b80a407a157fd77e66df440e000aef1d9e\ncou"
         "nts",
         gt, n, ct);
  for (int c : totals)
    printf(" %d", c);
  puts("");
  for (int q = 1; q <= 5; q++)
    for (int t = 0; t < 11; t++)
      for (int w = 0; w < 176; w++)
        for (int h = 0; h < 6; h++)
          for (int b = 1; b < 4; b++)
            buckets[0].a[q][t][w][h] += buckets[b].a[q][t][w][h];
  buckets[0].dump();
  puts("end");
  return 0;
}
