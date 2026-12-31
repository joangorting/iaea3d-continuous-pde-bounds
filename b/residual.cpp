#include "geometry.h"
#include <fstream>
#include <iostream>
#include <cstdlib>
#include <thread>
static int worker_count() {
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
using namespace independent;
using namespace std;
using Long = int64_t;
using Big = __int128;
using Quad = array<Long, 4>;
constexpr Long unit = 10000000000LL, faceScale = 10000 * unit;
struct Brick {
  int zone;
  Quad phi, mode[27];
  int D(int g) const {
    return g >= 2 ? (zone > 3 ? 30 : 40) : (zone > 3 ? 200 : 150);
  }
};
int n, m, law;
Long centre;
ifstream file;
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
using Layer = vector<Brick>;
vector<Quad> planes[3];
void plane(int h, Layer &layer) {
  int N = 2 * m + 1;
  if (h % 16 == 0)
    file.open("witness/" + to_string(n) + "_" + to_string(law) + "_" +
                  to_string(h / 16) + ".i40",
              ios::binary);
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
        Quad x = nextValue();
        layer[i * m + j].phi = x;
        layer[j * m + i].phi = x;
      }
  if (h % 16 == 15 || h == 38 * n) {
    demand(file.peek() == EOF && !file.bad(), "long");
    file.close();
  }
}
constexpr int stride[] = {9, 3, 1};
void interpolate(Layer &layer, int k) {
  plane(2 * k + 1, layer);
  plane(2 * k + 2, layer);
  for (int i = 0; i < m; i++)
    for (int j = 0; j < m; j++) {
      Brick &b = layer[i * m + j];
      b.zone = region(i, j, k, n, n);
      if (!b.zone)
        continue;
      for (int x = 0; x < 3; x++)
        for (int y = 0; y < 3; y++)
          for (int z = 0; z < 3; z++)
            b.mode[9 * x + 3 * y + z] =
                planes[(2 * k + z) % 3][(2 * i + x) * (2 * m + 1) + 2 * j + y];
      for (int d : {1, 3, 9})
        for (int a = 0; a < 27; a++)
          if ((a / d) % 3 == 0) {
            Quad x = b.mode[a], y = b.mode[a + d], z = b.mode[a + 2 * d];
            for (int f = 0; f < 4; f++) {
              b.mode[a][f] = x[f] + 4 * y[f] + z[f];
              b.mode[a + d][f] = 3 * (z[f] - x[f]);
              b.mode[a + 2 * d][f] = 2 * (x[f] - 2 * y[f] + z[f]);
            }
          }
    }
}
int weight(int j) {
  return (1 + 2 * (j / 9)) * (1 + 2 * (j / 3 % 3)) * (1 + 2 * (j % 3));
}
Big upward(Big x, int power) {
  if (x < 0)
    x = -x;
  x = (x >> power) + ((x & ((Big(1) << power) - 1)) != 0);
  demand(x < (Big(1) << 62), "square-overflow");
  return x * x;
}
// Full coordinate-normal integers, never a hash or a tolerance.
using Trace = array<Quad, 9>;
vector<Trace> sides[6], previous;

struct Record {
  Big data[5][11][176][6]{};
  int stats[11]{};
  void integrate(int q, int kind, int w, const Quad &v) {
    constexpr int a[] = {0, 1, 0, 2, 0, 1}, b[] = {0, 1, 1, 3, 3, 2};
    for (int i = 0; i < 6; i++)
      data[q][kind][w][i] += Big(v[a[i]]) * v[b[i]];
  }
  void cell(const Brick &b, const Brick *neighbors[6], int x, int y, int k) {
    int q = b.zone - 1;
    stats[q]++;
    auto &sum = data[q];
    int removal[] = {80, 85, 130, 10, 55};
    int S = q < 3 ? 20 : 40, F = q < 3 ? 135 : 0;
    int coupling[] = {F, S, S, F};
    Long alpha[] = {centre, centre, unit, unit};
    Big mismatch[27][4], face[6][27][4];
    for (int i = 0; i < 27; i++) {
      integrate(q, 1, weight(i), b.mode[i]);
      for (int f = 0; f < 4; f++) {
        int loss = f >= 2 ? removal[q] : q < 3 ? 30 : 40;
        mismatch[i][f] =
            200 * (Big(alpha[f]) * loss * b.mode[i][f] -
                   Big(unit) * coupling[f] * b.mode[i][(f + 2) % 4]);
      }
    }
    if (q < 3)
      for (int f : {0, 1})
        sum[0][0][f] += b.mode[0][f];
    for (int side = 0; side < 6; side++) {
      int dim = side / 2, jump = stride[dim], h = dim < 2 ? 10 : 20,
          sgn = (side % 2) * 2 - 1;
      auto other = neighbors[side];
      bool mirror = (side == 0 && x == 0) || (side == 2 && y == 0);
      if (other) {
        if (sgn < 0) {
          stats[5]++;
          if (dim == 2 && q == 2 && other->zone != 3)
            stats[k == 14 * n ? 9 : 10]++;
        }
      } else
        stats[mirror ? 8 : (dim == 2 ? 7 : 6)]++;
      for (int a = 0; a < 27; a++)
        if (a / jump % 3 == 0) {
          Quad trace;
          for (int f = 0; f < 4; f++) {
            auto edge = [&](const Brick &t, int sign) {
              return t.mode[a][f] + sign * t.mode[a + jump][f] +
                     t.mode[a + 2 * jump][f];
            };
            trace[f] = edge(b, sgn);
            Big flux = 0;
            if (other) {
              demand(trace[f] == edge(*other, -sgn), "interface");
              auto slope = [&](const Brick &t, int sign) {
                return t.D(f) * (t.mode[a + jump][f] +
                                 3 * sign * t.mode[a + 2 * jump][f]);
              };
              Big num =
                  Big(alpha[f]) * n * (slope(b, sgn) + slope(*other, -sgn));
              Long base = 100 * unit * h;
              if (a == 0)
                num += Big(sgn) * 27 * (b.phi[f] - other->phi[f]) * h *
                       (base / (n * (dim < 2 ? 32 : 128)));
              Big magnitude = num < 0 ? -num : num;
              Big rounded = (2 * magnitude + base) / (2 * base);
              demand(rounded < (Big(1) << 60), "normal-range");
              int transverse = a % jump + jump * (a / (3 * jump));
              sides[side][x * m + y][transverse][f] =
                  Long(num < 0 ? -rounded : rounded);
              flux = rounded * (num < 0 ? -faceScale : faceScale);
            } else if (!mirror)
              flux = -Big(trace[f]) * alpha[f] * law * sgn;
            face[side][a][f] = flux;
            mismatch[a][f] -= flux * (sgn * (20 / h) * n);
          }
          if (!other && !mirror)
            integrate(q, dim == 2 ? 5 : 4, weight(a), trace);
        }
    }
    for (int f = 0; f < 4; f++)
      sum[6][1][f] += upward(mismatch[0][f], 48);
    const Long scale = 216000 * n;
    for (int d = 0; d < 3; d++) {
      int step = stride[d], h = d < 2 ? 10 : 20;
      for (int a = 0; a < 27; a++)
        if (a / step % 3 == 0) {
          int w = weight(a);
          integrate(q, d == 2 ? 3 : 2, w, b.mode[a + step]);
          integrate(q, 8, w * (d == 2 ? 2 : 1), b.mode[a + 2 * step]);
          Big error[4][4];
          for (int order = 1; order <= 2; order++) {
            int r = a + step * order, weights = 0;
            for (int j = 0; j < 3; j++)
              if (r / stride[j] % 3)
                weights += j < 2 ? 4 : 1;
            Long factor = scale * h * (d < 2 ? 4 : 1) /
                          (20 * n * weights * (4 * order + 2));
            for (int f = 0; f < 4; f++) {
              Big bubble = mismatch[r][f] * factor;
              Big linear = (face[2 * d + 1][a][f] +
                            (order == 1 ? 1 : -1) * face[2 * d][a][f]) *
                           (scale / 2);
              Big du = Big(b.mode[r][f]) * order * (order + 1) * n *
                       (scale / h) * alpha[f] * 100 * b.D(f);
              error[order - 1][f] = du - (linear - bubble);
              error[order + 1][f] = -bubble;
            }
          }
          for (int degree = 0; degree < 4; degree++) {
            auto v = error[degree];
            int w3 = w * (1 + 2 * degree);
            for (int f = 0; f < 4; f++)
              sum[7][w3][f] += upward(v[f], 66);
            for (int s : {1, -1}) {
              auto slot = sum[s == 1 ? 9 : 10][w3];
              slot[0] += upward(v[0] + s * v[1], 66);
              slot[1] += upward(v[2] * 27 + s * v[3] * 4, 71);
            }
          }
        }
    }
  }
} logs[4];
string decimal(Big a) {
  if (a < 0)
    return "-" + decimal(-a);
  if (a < 10)
    return string(1, char(48 + a));
  return decimal(a / 10) + char(48 + a % 10);
}
int main(int argc, char **argv) {
  demand(argc == 3, "case");
  n = stoi(argv[1]);
  law = stoi(argv[2]);
  demand(to_string(n) == argv[1] && to_string(law) == argv[2], "argument");
  demand((n == 16 || n == 8) && (law == 4692 || law == 5000), "mesh");
  centre = n == 16 ? (law == 5000 ? 10290694771 : 10290737371)
                   : (law == 5000 ? 10290695323 : 10290737930);
  m = n * 17;
  for (auto &p : planes)
    p.resize((2 * m + 1) * (2 * m + 1));
  for (auto &t : sides)
    t.resize(m * m);
  previous.resize(m * m);
  Layer slab[3];
  for (auto &u : slab)
    u.resize(m * m);
  plane(0, slab[0]);
  interpolate(slab[0], 0);
  for (int k = 0; k < 19 * n; k++) {
    if (k + 1 < 19 * n)
      interpolate(slab[(k + 1) % 3], k + 1);
    int nt = worker_count();
    auto run_slice = [&](int t) {
      for (int i = t; i < m; i += nt)
        for (int j = 0; j < m; j++) {
          const Brick &b = slab[k % 3][i * m + j];
          if (!b.zone)
            break;
          auto get = [&](int x, int y, int z) -> const Brick * {
            if (!region(x, y, z, n, n))
              return nullptr;
            return &slab[z % 3][x * m + y];
          };
          const Brick *around[] = {get(i - 1, j, k), get(i + 1, j, k),
                                   get(i, j - 1, k), get(i, j + 1, k),
                                   get(i, j, k - 1), get(i, j, k + 1)};
          logs[t].cell(b, around, i, j, k);
        }
    };
    if (nt == 1) {
      run_slice(0);
    } else {
      vector<thread> workers;
      workers.reserve(nt - 1);
      for (int t = 1; t < nt; t++)
        workers.emplace_back(run_slice, t);
      run_slice(0);
      for (auto &w : workers)
        w.join();
    }
    for (int i = 0; i < m; i++)
      for (int j = 0; j < m; j++) {
        int a = i * m + j;
        if (!slab[k % 3][a].zone)
          continue;
        if (i)
          demand(sides[0][a] == sides[1][a - m], "x-normal");
        if (j)
          demand(sides[2][a] == sides[3][a - 1], "y-normal");
        if (k)
          demand(sides[4][a] == previous[a], "z-normal");
      }
    previous.swap(sides[5]);
  }
  cout << "residual B 1021 " << law << " " << n << " " << centre
       << " d51684349e1fa0bf3e7945a547bc17b80a407a157fd77e66df440e000aef1d9e\nc"
          "ounts";
  for (int i = 0; i < 11; i++) {
    int v = 0;
    for (auto &l : logs)
      v += l.stats[i];
    cout << " " << v;
  }
  cout << "\n";
  for (int q = 0; q < 5; q++)
    for (int t = 0; t < 11; t++)
      for (int w = 0; w < 176; w++) {
        Big values[6] = {};
        bool used = false;
        for (int j = 0; j < 6; j++) {
          for (auto &l : logs)
            values[j] += l.data[q][t][w][j];
          used |= values[j] != 0;
        }
        if (used) {
          cout << "row " << q + 1 << " " << t << " " << w;
          for (Big x : values)
            cout << " " << decimal(x);
          cout << "\n";
        }
      }
  cout << "end\n";
}
