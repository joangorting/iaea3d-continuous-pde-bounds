#include "../a/common.hpp"
#include <numeric>
int n, N, X, Z, NC, stride[3], ds[3] = {1, 3, 9}, off[3][9], uoff[27], w[27];
double ga, c, len[3], vol;
V alpha;
Field U;
struct Box {
  int node, q, near[6];
};
vector<Box> cells;
V D(int q) { return V{ph[q].d1, ph[q].d1, ph[q].d2, ph[q].d2}; }
V S(int q, V v) {
  auto p = ph[q];
  return V{p.a, p.a, p.b, p.b} * alpha * v - V{p.f, p.s, p.s, p.f} * v.zwxy;
}
void setup() {
  X = 34 * n + 1;
  Z = 38 * n + 1;
  N = X * X * Z;
  U.resize(N);
  FILE *f = fopen(name(n, ga).c_str(), "rb");
  if (!(f && fread(&c, 8, 1, f) == 1 && fread(U.data(), sizeof(V), N, f) == N))
    abort();
  fclose(f);
  c = round(c * 1.e10) / 1.e10;
  alpha = V{c, c, 1, 1};
  int M = 17 * n;
  vector<int> idx(M * M * 19 * n, -1);
  for (int k = 0; k < 19 * n; k++)
    for (int j = 0; j < M; j++)
      for (int i = 0; i < M; i++) {
        int q = mat(i, j, k, n, n);
        if (!q)
          continue;
        idx[i + M * (j + M * k)] = cells.size();
        cells.push_back({2 * (i + X * (j + X * k)), q, {}});
      }
  NC = cells.size();
  if (!(NC == 241 * n * n * 19 * n))
    abort();
  for (int k = 0; k < 19 * n; k++)
    for (int j = 0; j < M; j++)
      for (int i = 0; i < M; i++) {
        int a = idx[i + M * (j + M * k)];
        if (a < 0)
          continue;
        for (int l = 0; l < 6; l++) {
          int z = i + (l == 1) - (l == 0), y = j + (l == 3) - (l == 2),
              x = k + (l == 5) - (l == 4);
          cells[a].near[l] = (z < 0 || y < 0) ? -2
                             : (z >= M || y >= M || x < 0 || x >= 19 * n)
                                 ? -1
                                 : idx[z + M * (y + M * x)];
        }
      }
  for (int j = 0; j < 3; j++) {
    len[j] = (j == 2 ? 20. : 10.) / n;
    for (int t = 0; t < 9; t++)
      off[j][t] = ds[(j + 1) % 3] * (t % 3) + ds[(j + 2) % 3] * (t / 3);
  }
  vol = len[0] * len[1] * len[2];
  for (int i = 0; i < 27; i++) {
    uoff[i] = i % 3 + X * (i / 3 % 3 + X * (i / 9));
    w[i] = (2 * (i % 3) + 1) * (2 * (i / 3 % 3) + 1) * (2 * (i / 9) + 1);
  }
  for (auto &v : U)
    for (int j = 0; j < 4; j++) {
      if (!(abs(v[j]) < 4))
        abort();
      v[j] = nearbyint(v[j] * 0x1p36);
    }
  printf("n %d c %.10f gamma %.6f cells %d t %.2f\n", n, c, ga, NC, elapsed());
}
void modal(int a, V *v) {
  for (int i = 0; i < 27; i++)
    v[i] = U[cells[a].node + uoff[i]];
  for (int j = 0; j < 3; j++)
    for (int t = 0; t < 9; t++) {
      V *r = v + off[j][t];
      int d = ds[j];
      V l = r[0], m = r[d], h = r[2 * d];
      r[0] = (l + h) + 4. * m;
      r[d] = 3. * (h - l);
      r[2 * d] = 2. * (l + h) - 4. * m;
    }
  for (int i = 0; i < 27; i++)
    v[i] /= 216. * 0x1p36;
}
V face(const V *v, int d, int s) { return v[0] + s * v[d] + v[2 * d]; }
V raw(int a, const V *v, int ax, int s) {
  int d = ds[ax];
  return D(cells[a].q) * alpha * (2. * v[d] + (6. * s) * v[2 * d]) / len[ax];
}
V trace(int a, const V *v, int ax, int s, int b) {
  if (b == -2)
    return V{};
  if (b < 0)
    return (-s * ga) * alpha * face(v, ds[ax], s);
  return raw(a, v, ax, s);
}
Field phi;
vector<array<V, 6>> means;
V dot(const Field &x, const Field &y) {
  V a[4] = {};
  parallel_for(4, [&](int t) {
    V s = {};
    for (int i = t * NC / 4; i < (t + 1) * NC / 4; i++)
      s += x[i] * y[i];
    a[t] = s;
  });
  return a[0] + a[1] + a[2] + a[3];
}
void printV(const char *l, V v) {
  printf("%s %.14g %.14g %.14g %.14g\n", l, v[0], v[1], v[2], v[3]);
}
void balance(int steps) {
  phi.resize(NC);
  means.resize(NC);
  Field r(NC), p(NC), z(NC);
  parallel_for(NC, [&](int a) {
    V u[27];
    modal(a, u);
    for (int l = 0; l < 6; l++)
      means[a][l] = trace(a, u, l / 2, l % 2 ? 1 : -1, cells[a].near[l]);
    r[a] = S(cells[a].q, u[0]);
  });
  parallel_for(NC, [&](int a) {
    for (int l = 0; l < 6; l++) {
      int b = cells[a].near[l];
      V f = means[a][l];
      if (b >= 0)
        f = .5 * (f + means[b][l ^ 1]);
      r[a] -= (l % 2 ? 1. : -1.) * f / len[l / 2];
    }
  });
  V mean = {};
  for (auto x : r)
    mean += x;
  mean /= double(NC);
  printV("mean", mean);
  for (int i = 0; i < NC; i++)
    r[i] -= mean;
  p = r;
  V rho = dot(r, r);
  printV("init", rho);
  for (int j = 0; j < steps; j++) {
    parallel_for(NC, [&](int i) {
      V s = {};
      for (int l = 0; l < 6; l++) {
        int b = cells[i].near[l];
        if (b >= 0)
          s += (p[i] - p[b]) * (l >= 4 ? .25 : 1.);
      }
      z[i] = s;
    });
    V h = rho / dot(p, z);
    parallel_for(NC, [&](int i) {
      phi[i] += h * p[i];
      r[i] -= h * z[i];
    });
    V e = dot(r, r), b = e / rho;
    rho = e;
    if (j % 50 == 49) {
      printf("cg %d %.2f ", j + 1, elapsed());
      printV("rho", rho);
    }
    if (max({e[0], e[1], e[2], e[3]}) < 1.e-16 * NC)
      break;
    parallel_for(NC, [&](int i) { p[i] = r[i] + b * p[i]; });
  }
  printV("final", rho);
}
FILE *out;
void write4(V a) {
  for (int i = 0; i < 4; i++) {
    double x = nearbyint(a[i]);
    if (!(fabs(x) < 0x1p39))
      abort();
    long long u = x;
    if (fwrite(&u, 5, 1, out) != 1)
      abort();
  }
}
int main(int argc, char **argv) {
  if (argc != 4)
    return 1;
  n = atoi(argv[1]);
  ga = atoi(argv[2]) / 10000.;
  setup();
  balance(n * 100);
  int a = 0;
  for (int k = 0; k < Z; k++) {
    if (k % 16 == 0) {
      string file = string(argv[3]) + "/" + to_string(n) + "_" + argv[2] + "_" +
                    to_string(k / 16) + ".i40";
      out = fopen(file.c_str(), "wb");
      if (!out)
        abort();
    }
    for (int j = 0; j < X; j++)
      for (int i = j; i < X; i++) {
        if (!mat(max(0, (i - 1) / 2), max(0, (j - 1) / 2), 0, n, n))
          continue;
        V x = U[i + X * (j + X * k)], y = U[j + X * (i + X * k)];
        for (int h = 0; h < 4; h++)
          if (x[h] != y[h])
            abort();
        write4(x);
      }
    if (k % 2 == 1)
      while (a < NC && cells[a].node / (X * X) == k - 1) {
        int u = cells[a].node % (X * X);
        if (u % X >= u / X)
          write4(phi[a] * 0x1p44);
        a++;
      }
    if (k % 16 == 15 || k == Z - 1)
      if (fclose(out))
        abort();
  }
  if (a != NC)
    abort();
}
