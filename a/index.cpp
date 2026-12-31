#ifdef __APPLE__
#include <CommonCrypto/CommonDigest.h>
#else
#include <openssl/sha.h>
#define CC_SHA256 SHA256
#endif
#include "core.hpp"
#include <cfenv>
#include <string>
void require(bool ok) {
  if (!ok) {
    fputs("index-range-or-inertia\n", stderr);
    exit(5);
  }
}
int pos(int i, int m) { return i * m - i * (i - 1) / 2; }
int at(int i, int j, int m) { return pos(i, m) + j - i; }
#include <cstring>
#include <cstdlib>
#include <thread>
static int thread_count() {
  const char *env = getenv("OMP_NUM_THREADS");
  if (!env || !*env)
    return 4;
  char *end = nullptr;
  long v = strtol(env, &end, 10);
  if (end == env || *end != '\0')
    return 4;
  if (v < 1)
    return 1;
  if (v > 4)
    return 4;
  return int(v);
}
using Vi = vector<int>;
using Vd = vector<double>;
int n, nz, nx, nk;
double k0, gam, h, H, vol;
struct Cell {
  int i, j, k, q;
  array<int, 24> id;
};
vector<Cell> cells;
Vi cnt, loc, tag, idgrid;
int countZ = 0, all = 0, neg = 0, mx = 0, mode = 0;
long long nnzL = 0;
double ops = 0, minp = 1e30, maxp = 0;
int gid(int i, int j, int k, int b) {
  if (i < j) {
    swap(i, j);
    if (b == 1 || b == 2 || b == 5 || b == 6)
      b += b % 2 ? 1 : -1;
  }
  int &a = idgrid[((k * (nx + 1) + j) * (nx + 1) + i) * 9 + b];
  if (a < 0) {
    a = cnt.size();
    cnt.push_back(0);
    tag.push_back(b);
    countZ += b == 8;
  }
  ++cnt[a];
  return a;
}
void setup() {
  int stats[11] = {};
  for (int z = 0; z < nk; z++)
    for (int y = 0; y < nx; y++)
      for (int x = 0; x < nx; x++) {
        int q = mat(x, y, z, n, nz);
        if (!q)
          continue;
        stats[q - 1]++;
        stats[8] += (!x) + (!y);
        if (!z)
          stats[7]++;
        for (int a = 0; a < 3; a++) {
          int r = mat(x + (a == 0), y + (a == 1), z + (a == 2), n, nz);
          if (r)
            stats[5]++;
          else
            stats[6 + (a == 2)]++;
          if (a == 2 && r == 3 && q != 3)
            stats[z + 1 == nz ? 10 : 9]++;
        }
      }
  int expected[] = {34272, 67968, 6084, 56052, 468, 484611,
                    7752,  4338,  7752, 36,    81};
  for (int i = 0; i < 11; i++)
    require(stats[i] == expected[i]);
  idgrid.assign((nx + 1) * (nx + 1) * (nk + 1) * 9, -1);
  cnt = {1, 1};
  tag = {9, 9};
  for (int k = 0; k < nk; k++)
    for (int j = 0; j < nx; j++)
      for (int i = j; i < nx; i++) {
        int q = mat(i, j, k, n, nz);
        if (!q)
          continue;
        Cell c{i, j, k, q, {}};
        auto &g = c.id;
        for (int a : {0, 1}) {
          int b = 4 * a, t = 7 * a;
          g[t] = gid(i, j, k, b);
          for (int l = 0; l < 6; l++)
            g[t + 1 + l] =
                gid(i + (l == 1), j + (l == 3), k + (l == 5), b + 1 + l / 2);
        }
        for (int l = 0; l < 8; l++)
          g[14 + l] = gid(i + l % 2, j + l / 2 % 2, k + l / 4, 8);
        g[22] = 0;
        g[23] = 1;
        cells.push_back(c);
      }
  loc.resize(cnt.size());
  idgrid.clear();
}
long long table[5][7][23][23];
constexpr double scale = 0x1p36;
void element(Cell &c, int N, Vd &A) {
  auto [i, j, k, q, g] = c;
  auto part = [&](int b) {
    for (int l = 0; l < 23; l++)
      for (int r = 0; r < 23; r++) {
        int x = loc[g[l]], y = loc[g[r]];
        if (x > y)
          continue;
        double &a = A[at(x, y, N)];
        a += double(table[q - 1][b][l][r]) * (i == j ? 1 : 2);
        require(abs(a) < 0x1p52);
      }
  };
  part(0);
  for (int ax = 0; ax < 3; ax++)
    for (int l = 0; l < 2; l++) {
      int dd = 2 * l - 1;
      if ((ax == 0 && !i && !l) || (ax == 1 && !j && !l) ||
          mat(i + dd * (ax == 0), j + dd * (ax == 1), k + dd * (ax == 2), n,
              nz))
        continue;
      part(1 + 2 * ax + l);
    }
}
struct Front {
  Vi id;
  Vd A;
};

void reduce(Front &F, int p) {
  auto &ids = F.id;
  auto &A = F.A;
  int m = ids.size(), r = m - p;
  mx = max(mx, m);
  all += p;
  nnzL += (long long)p * (m + r + 1) / 2;
  ops += (pow(double(m), 3) - pow(double(r), 3)) / 6;
  // Integer Schur complements. Binary64 used as exact integer storage.
  constexpr int bs = 64;
  Vd ratio(m * bs), budget(m);
  for (int l = 0; l < p; l += bs) {
    int e = min(p, l + bs);
    fill(budget.begin(), budget.end(), 0.);
    for (int i = l; i < e; i++) {
      double *a = A.data() + pos(i, m);
      double d = a[0];
      require(abs(d) >= 1 && abs(d) < 0x1p52);
      minp = min(minp, abs(d) / scale);
      maxp = max(maxp, abs(d) / scale);
      neg += d < 0;
      double *t = ratio.data() + (i - l) * m;
      for (int j = i + 1; j < m; j++) {
        require(abs(a[j - i]) < 0x1p52);
        t[j] = a[j - i] / d;
        budget[j] += abs(t[j] * a[j - i]) + 2;
        if (budget[j] >= 0x1p50) {
          printf("bad id %d type %d value %.15g d %.15g a %.15g\n", ids[j],
                 tag[ids[j]], budget[j] / scale, d / scale, a[j - i] / scale);
          abort();
        }
        A[pos(j, m)] -= m - i - 1;
      }
      for (int j = i + 1; j < e; j++) {
        double *col = &A[pos(j, m)];
        for (int k = j; k < m; k++)
          col[k - j] -= nearbyint(t[j] * a[k - i]);
      }
    }
    // trailing lower triangle, cache blocks
    auto applyPanel = [&](int worker, int workers) {
      for (int j = e + worker; j < m; j += workers)
        for (int k = j; k < m; k += 512) {
          int len = min(512, m - k);
          double *__restrict col = &A[at(j, k, m)];
          for (int i = l; i < e; i++) {
            double t = ratio[(i - l) * m + j];
            const double *__restrict a = &A[at(i, k, m)];
            using Vec = double __attribute__((ext_vector_type(4)));
            int q = 0;
            for (; q + 4 <= len; q += 4) {
              Vec x, y;
              memcpy(&x, a + q, sizeof x);
              memcpy(&y, col + q, sizeof y);
              y -= __builtin_elementwise_nearbyint(x * t);
              memcpy(col + q, &y, sizeof y);
            }
            for (; q < len; q++)
              col[q] -= nearbyint(t * a[q]);
          }
          for (int q = 0; q < len; q++)
            require(abs(col[q]) < 0x1p52);
        }
    };
    int nt = thread_count();
    if (m - e > 1200 && nt > 1) {
      vector<thread> pool;
      pool.reserve(nt - 1);
      for (int t = 1; t < nt; t++)
        pool.emplace_back(applyPanel, t, nt);
      applyPanel(0, nt);
      for (auto &w : pool)
        w.join();
    } else
      applyPanel(0, 1);
  }
  for (int j = p; j < m; j++)
    for (int k = j; k < m; k++)
      require(abs(A[at(j, k, m)]) < 0x1p52);
  A.erase(A.begin(), A.begin() + pos(p, m));
  A.shrink_to_fit();
  ids.erase(ids.begin(), ids.begin() + p);
}
Vi rem;
Front rec(int lo, int hi) {
  bool leaf = hi - lo <= 14;
  Front a, b, F;
  Vi ids;
  if (leaf) {
    for (int i = lo; i < hi; i++)
      for (int id : cells[i].id)
        if (id > 1) {
          if (!rem[id])
            ids.push_back(id);
          rem[id]++;
        }
  } else {
    int mn[3] = {999, 999, 999}, mxs[3] = {};
    for (int t = lo; t < hi; t++) {
      auto &c = cells[t];
      int x[] = {c.i, c.j, c.k};
      for (int l = 0; l < 3; l++) {
        mn[l] = min(mn[l], x[l]);
        mxs[l] = max(mxs[l], x[l]);
      }
    }
    int ax = 2;
    for (int l : {0, 1})
      if (mxs[l] - mn[l] > mxs[ax] - mn[ax])
        ax = l;
    int cut = (mn[ax] + mxs[ax]) / 2;
    int mid = stable_partition(cells.begin() + lo, cells.begin() + hi,
                               [&](auto &c) {
                                 return (ax == 2 ? c.k : ax ? c.j : c.i) <= cut;
                               }) -
              cells.begin();
    a = rec(lo, mid);
    b = rec(mid, hi);
    for (auto t : {&a, &b})
      for (int id : t->id)
        if (id > 1) {
          if (!rem[id])
            ids.push_back(id);
          rem[id]++;
        }
  }
  int p = 0;
  for (int id : ids) {
    cnt[id] -= rem[id] - 1;
    rem[id] = 0;
    if (cnt[id] == 1)
      F.id.push_back(id);
  }
  p = F.id.size();
  for (int id : ids)
    if (cnt[id] != 1)
      F.id.push_back(id);
  F.id.push_back(0);
  F.id.push_back(1);
  int m = F.id.size();
  F.A.resize(pos(m, m));
  for (int i = 0; i < m; i++)
    loc[F.id[i]] = i;
  if (leaf) {
    for (int i = lo; i < hi; i++)
      element(cells[i], m, F.A);
  } else
    for (auto t : {&a, &b}) {
      int w = t->id.size();
      Vi y;
      for (int id : t->id)
        y.push_back(loc[id]);
      for (int j = 0; j < w; j++)
        for (int i = j; i < w; i++) {
          auto &v = F.A[at(min(y[i], y[j]), max(y[i], y[j]), m)];
          v += t->A[at(j, i, w)];
          require(abs(v) < 0x1p52);
        }
      *t = {};
    }
  reduce(F, p);
  return F;
}
int main(int argc, char **argv) {
  require(argc == 3 && fegetround() == FE_TONEAREST);
  n = 3;
  nz = 4;
  nx = 51;
  nk = 76;
  string law = argv[1];
  require(law == "4692" || law == "5000");
  FILE *f = fopen(argv[2], "rb");
  char line[1024];
  require(f && fgets(line, sizeof line, f));
  string head =
      string("matrix A reserved 1021 ") + law +
      " 3 4 d51684349e1fa0bf3e7945a547bc17b80a407a157fd77e66df440e000aef1d9e "
      "34272 67968 6084 56052 468 484611 7752 4338 7752 36 81\n";
  require(head == line);
  require(fread(table, 1, sizeof(table), f) == sizeof(table) &&
          fgetc(f) == EOF && !ferror(f));
  fclose(f);
  for (auto &zone : table)
    for (auto &part : zone)
      for (int i = 0; i < 23; i++)
        for (int j = 0; j < 23; j++)
          require(part[i][j] == part[j][i] && abs(double(part[i][j])) < 0x1p52);
  string digest;
  unsigned char bytes[32];
  CC_SHA256(table, sizeof table, bytes);
  for (auto c : bytes) {
    char h[3];
    snprintf(h, 3, "%02x", c);
    digest += h;
  }
  if (digest !=
      (law == "4692"
           ? "e1f6367a8680f639d1af61c46a346363cc51ee46ea302b392e618b7f87386ece"
           : "fe8c16568d627f9cac55755768db827eeb5a3b731a24a16db2ca6a51228e2364")) {
    fputs("matrix-content\n", stderr);
    return 4;
  }
  setup();
  rem = Vi(cnt.size());
  auto F = rec(0, cells.size());
  require(F.id.size() == 2 && all + 2 == cnt.size() && F.A[0] > 0 &&
          neg == countZ + 1 && countZ == 89012 && all == 770204 && mx <= 9000);
  printf(
      "index A reserved 1021 %s 3 4 "
      "d51684349e1fa0bf3e7945a547bc17b80a407a157fd77e66df440e000aef1d9e 34272 "
      "67968 6084 56052 468 484611 7752 4338 7752 36 81 %zu %d %d %d %.0f %d\n",
      law.c_str(), cells.size(), all + 1, countZ, neg, F.A[0], mx);
}
