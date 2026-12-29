#ifdef __APPLE__
#include <CommonCrypto/CommonDigest.h>
#else
#include <openssl/sha.h>
#define CC_SHA256 SHA256
#endif
#include "geometry.h"
#include <numeric>
#include <thread>
using namespace independent;
using namespace std;
using Z = int64_t;
using Wide = __int128;
using List = vector<int>;
constexpr int space = 52 * 52 * 77, multiplier = 9 * space;
int id(int kind, int x, int y, int z) {
  if (y > x) {
    swap(x, y);
    if (kind % 4 == 1 || kind % 4 == 2)
      kind ^= 3;
  }
  return kind * space + (x * 52 + y) * 77 + z;
}
struct Tile {
  int coord[3], material, edge;
  array<int, 23> map;
};
vector<Tile> tiles;
Z forms[5][7][23][23];
int refs[multiplier + 1], position[multiplier + 1];
int total, nodes, negative, largest;
void grid() {
  int inventory[11] = {};
  for (int i = 0; i < 51; i++)
    for (int j = 0; j < 51; j++)
      for (int k = 0; k < 76; k++) {
        int z = region(i, j, k, 3, 4);
        if (!z)
          continue;
        inventory[z - 1]++;
        int down = region(i, j, k - 1, 3, 4);
        if (z == 3 && down != 3)
          inventory[down == 2 ? 9 : 10]++;
        inventory[5] += (down != 0) + (i > 0) + (j > 0);
        inventory[6] +=
            (!region(i + 1, j, k, 3, 4)) + (!region(i, j + 1, k, 3, 4));
        inventory[7] += (k == 0 || k == 75);
        inventory[8] += (i == 0) + (j == 0);
      }
  int target[] = {34272, 67968, 6084, 56052, 468, 484611,
                  7752,  4338,  7752, 36,    81};
  demand(equal(inventory, inventory + 11, target), "index-geometry");
  for (int i = 0; i < 51; i++)
    for (int j = 0; j <= i; j++)
      for (int k = 0; k < 76; k++) {
        int q = region(i, j, k, 3, 4);
        if (!q)
          continue;
        Tile t{{i, j, k}, q, 1, {}};
        for (int face = 0; face < 6; face++) {
          int a = face / 2, b = face % 2, s = 2 * b - 1;
          if ((a == 2 || b || t.coord[a]) &&
              !region(i + s * (a == 0), j + s * (a == 1), k + s * (a == 2), 3,
                      4))
            t.edge |= 2 << face;
          for (int f : {0, 1})
            t.map[7 * f + 1 + face] = id(4 * f + 1 + a, i + b * (a == 0),
                                         j + b * (a == 1), k + b * (a == 2));
        }
        t.map[0] = id(0, i, j, k);
        t.map[7] = id(4, i, j, k);
        for (int v = 0; v < 8; v++)
          t.map[14 + v] = id(8, i + (v & 1), j + (v >> 1 & 1), k + (v >> 2));
        t.map[22] = multiplier;
        for (int a : t.map)
          if (!refs[a]++) {
            total++;
            nodes += a / space == 8;
          }
        tiles.push_back(t);
      }
}
struct Block {
  List keys;
  vector<Z> data;
  // Packed by column, diagonal at the last position
  Z &item(int a, int b) {
    if (a > b)
      swap(a, b);
    return data[b * (b + 1) / 2 + a];
  }
  void finish(int p) {
    int n = keys.size();
    // Eliminate in descending column order. Each panel uses fixed-point
    // ratios. One unit for the ratio error and one for the final floor.
    const int width = 48;
    vector<Z> ratios(n * width);
    for (int hi = n; hi > p; hi -= width) {
      int lo = max(p, hi - width);
      for (int i = hi - 1; i >= lo; i--) {
        Z d = item(i, i);
        demand(d != 0, "zero-pivot");
        negative += d < 0;
        for (int j = 0; j < i; j++) {
          Z a = item(j, i);
          demand(a > -(1LL << 56) && a < (1LL << 56), "entry");
          Wide num = Wide(a) * (1LL << 56), r = num / d;
          if ((a < 0) != (d < 0) && num != r * d)
            --r;
          demand(r > -(Wide(1) << 62) && r < (Wide(1) << 62), "ratio");
          ratios[(i - lo) * n + j] = Z(r);
          item(j, j) -= 2 * i;
        }
        for (int j = lo; j < i; j++) {
          Z r = ratios[(i - lo) * n + j];
          for (int k = 0; k <= j; k++)
            item(k, j) -= Z((Wide(r) * item(k, i)) >> 56);
        }
      }
      auto update = [&](int t, int stride) {
        for (int j = t; j < lo; j += stride) {
          Z *col = &item(0, j);
          for (int i = hi - 1; i >= lo; i--) {
            Z r = ratios[(i - lo) * n + j];
            if (!r)
              continue;
            const Z *src = &item(0, i);
            for (int k = 0; k <= j; k++)
              col[k] -= Z((Wide(r) * src[k]) >> 56);
          }
        }
      };
      if (lo > 1100) {
        thread a(update, 1, 4), b(update, 2, 4), c(update, 3, 4);
        update(0, 4);
        a.join();
        b.join();
        c.join();
      } else
        update(0, 1);
    }
    keys.resize(p);
    data.resize(p * (p + 1) / 2);
    data.shrink_to_fit();
  }
};
Block build(int begin, int end) {
  Block left, right, result;
  bool small = end - begin <= 10;
  List candidates;
  if (small) {
    for (int i = begin; i < end; i++)
      for (int a : tiles[i].map)
        candidates.push_back(a);
  } else {
    int dim = -1, longest = -1, split = 0;
    for (int d : {2, 1, 0}) {
      int l = 100, h = -1;
      for (int i = begin; i < end; i++) {
        int v = tiles[i].coord[d];
        l = min(l, v);
        h = max(h, v);
      }
      if (h - l > longest) {
        dim = d;
        longest = h - l;
        split = (h + l + 1) / 2;
      }
    }
    int mid = partition(tiles.begin() + begin, tiles.begin() + end,
                        [&](const Tile &t) { return t.coord[dim] >= split; }) -
              tiles.begin();
    demand(begin < mid && mid < end, "empty-child");
    left = build(begin, mid);
    right = build(mid, end);
    candidates = left.keys;
    candidates.insert(candidates.end(), right.keys.begin(), right.keys.end());
  }
  sort(candidates.begin(), candidates.end());
  List pivot;
  for (size_t j = 0, k; j < candidates.size(); j = k) {
    int a = candidates[j];
    k = j + 1;
    while (k < candidates.size() && candidates[k] == a)
      k++;
    refs[a] -= int(k - j) - 1;
    demand(refs[a] > 0, "multiplicity");
    if (refs[a] == 1 && a != multiplier)
      pivot.push_back(a);
    else
      result.keys.push_back(a);
  }
  int keep = result.keys.size();
  result.keys.insert(result.keys.end(), pivot.begin(), pivot.end());
  int n = result.keys.size();
  largest = max(largest, n);
  demand(n <= 10000, "front");
  result.data.resize(n * (n + 1) / 2);
  for (int j = 0; j < n; j++)
    position[result.keys[j]] = j;
  if (small) {
    for (int i = begin; i < end; i++) {
      auto &t = tiles[i];
      for (int part = 0; part < 7; part++)
        if (t.edge >> part & 1) {
          for (int a = 0; a < 23; a++)
            for (int b = 0; b <= a; b++) {
              int u = position[t.map[a]], v = position[t.map[b]];
              result.item(u, v) += forms[t.material - 1][part][a][b] *
                                   (t.coord[0] == t.coord[1] ? 1 : 2) *
                                   (a != b && u == v ? 2 : 1);
            }
        }
    }
  } else
    for (Block *s : {&left, &right}) {
      for (int i = 0; i < int(s->keys.size()); i++)
        for (int j = 0; j <= i; j++)
          result.item(position[s->keys[i]], position[s->keys[j]]) +=
              s->item(i, j);
      *s = Block{};
    }
  result.finish(keep);
  return result;
}
int main(int argc, char **argv) {
  demand(argc == 3, "usage");
  string law = argv[1];
  demand(law == "4692" || law == "5000", "gamma");
  const string src =
      "d51684349e1fa0bf3e7945a547bc17b80a407a157fd77e66df440e000aef1d9e";
  FILE *f = fopen(argv[2], "rb");
  char head[512];
  demand(
      f && fgets(head, 512, f) &&
          head ==
              "matrix B 1021 " + law + " 3 4 " + src +
                  " 34272 67968 6084 56052 468 484611 7752 4338 7752 36 81\n",
      "header");
  demand(fread(forms, sizeof(forms), 1, f) == 1 && getc(f) == EOF && !ferror(f),
         "payload");
  fclose(f);
  unsigned char sha[32];
  CC_SHA256(forms, sizeof forms, sha);
  const char *expected =
      law == "5000"
          ? "1e822e4631d7f8d4f1c6df8a73bb5a13f279c5cb27d0a72cd9a522c6f22b95c9"
          : "5380d415471e41023e886f8c3cde7fab3a0e3157e1a02f90e6967ae03231ba75";
  for (int i = 0; i < 32; i++)
    demand(sha[i] == stoi(string(expected + 2 * i, 2), nullptr, 16),
           "matrix-content");
  grid();
  Block root = build(0, tiles.size());
  demand(root.keys == List{multiplier}, "border");
  printf("index B 1021 %s 3 4 %s 34272 67968 6084 56052 468 484611 7752 4338 "
         "7752 36 81 %zu %d %d %d %lld %d\n",
         law.c_str(), src.c_str(), tiles.size(), total, nodes, negative,
         (long long)root.data[0], largest);
  demand(total == 770205 && nodes == 89012 && negative == 89013 &&
             root.data[0] > 0,
         "budget");
}
