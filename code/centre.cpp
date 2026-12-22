// Nine to eleven central vertices, with arbitrary leaf lengths.
// Build the small coefficient table first. See README.md and the paper.
// Symbols 0,1,2 denote the leaves A,B,D and 3 denotes a red edge internal to X.
#include <algorithm>
#include <array>
#include <bitset>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstring>

#include <cstdlib>
#include <vector>
#include "boundary.inc"
using namespace std;
#ifndef CENTRE
#define CENTRE 11
#endif
constexpr int n = CENTRE;
static_assert(n >= 9 && n <= 11);
#ifdef NDEBUG
#error "The verification requires assertions."
#endif
using mask = bitset<225>;
int limit[4], seen[4], word[n], port[4][12];
int type = 0;
int sym[6][16], nperm;
long long lists, miss, fail, joint_cases, joint_lists;
void setup(int t) {
  type = t;
  for (int i = 0; i < 4; i++)
    limit[i] = 6;
  if (t == 0)
    limit[3] = 2 * (n - 9);
  if (t == 1)
    limit[2] = 8, limit[3] = 2 * (n - 10);
  if (t == 2)
    limit[2] = 10, limit[3] = 0;
  if (t == 3)
    limit[1] = limit[2] = 8, limit[3] = 0;
  array<int, 3> a = {0, 1, 2};
  do {
    if (limit[0] != limit[a[0]] || limit[1] != limit[a[1]] || limit[2] != limit[a[2]])
      continue;
    for (int i = 0; i < 16; i++) {
      int u = i / 4, v = i % 4;
      if (u < 3)
        u = a[u];
      if (v < 3)
        v = a[v];
      sym[nperm][i] = 4 * min(u, v) + max(u, v);
    }
    nperm++;
  } while (next_permutation(a.begin(), a.end()));
}
bool representative() {
  for (int h = 0; h < nperm; h++)
    for (int i = 0; i < n; i++)
      for (int j : {-1, 1}) {
        for (int k = 0; k < n; k++) {
          int e = sym[h][word[(i + k * j + n) % n]];
          if (e < word[k])
            return false;
          if (e > word[k])
            break;
        }
      }
  return true;
}

// First test, for two triangles A and B. Index central edges by 0..54.
// Remove three to five green edges. Join the resulting paths cyclically
// in all orders and orientations. For each set of added edges, record
// every possible ordered choice of the A and B edges, indexed by the others.
constexpr int E = n * (n - 1) / 2;
int edge[n][n], u[E], v[E];
using Pair = pair<unsigned char, unsigned char>;
vector<Pair> ends1[E], ends2[E][E], ends3[E][E][E];
void add_paths(int t, int *edges) {
  int s[5];
  for (int i = 0; i < t; i++)
    s[i] = edges[i];
  sort(s, s + t);
  assert(adjacent_find(s, s + t) == s + t);
  for (int i = 0; i < t; i++)
    for (int j = i + 1; j < t; j++) {
      int a[3], h = 0;
      for (int k = 0; k < t; k++)
        if (k != i && k != j)
          a[h++] = s[k];
      auto &r = h == 1 ? ends1[a[0]] : h == 2 ? ends2[a[0]][a[1]] : ends3[a[0]][a[1]][a[2]];
      r.emplace_back(s[i], s[j]);
      r.emplace_back(s[j], s[i]);
    }
}
void closure_setup(bool with_internal) {
  int k = 0;
  for (int i = 0; i < n; i++) {
    edge[i][i] = -1;
    for (int j = i + 1; j < n; j++)
      edge[i][j] = edge[j][i] = k, u[k] = i, v[k] = j, k++;
  }
  for (int s = 1; s < (1 << n); s++) {
    int t = __builtin_popcount(s);
    if (t < 3 || t > (with_internal ? 5 : 4))
      continue;
    int del[5], r = 0;
    for (int i = 0; i < n; i++)
      if ((s >> i) & 1)
        del[r++] = i;
    int x[5], y[5], p[5], z[5];
    for (int i = 0; i < t; i++)
      p[i] = i;
    do {
      for (int m = 0; m < (1 << (t - 1)); m++) {
        for (int i = 0; i < t; i++) {
          int j = p[i];
          x[i] = (del[j] + 1) % n;
          y[i] = del[(j + 1) % t];
          if (i && ((m >> (i - 1)) & 1))
            swap(x[i], y[i]);
        }
        for (int i = 0; i < t; i++)
          z[i] = edge[y[i]][x[(i + 1) % t]];
        add_paths(t, z);
      }
    } while (next_permutation(p + 1, p + t));
  }
  auto dedup = [](auto &z) {
    sort(z.begin(), z.end());
    z.erase(unique(z.begin(), z.end()), z.end());
  };
  for (int a = 0; a < E; a++) {
    dedup(ends1[a]);
    for (int b = a + 1; b < E; b++) {
      dedup(ends2[a][b]);
      if (with_internal)
        for (int c = b + 1; c < E; c++)
          dedup(ends3[a][b][c]);
    }
  }
}
const mask ALL = ~mask();
mask msk[2][6][6];
using Pairing = array<int, 5>;
vector<Pairing> M6, Md;
void mat(vector<Pairing> &M, int s, Pairing p = {}, int j = 0) {
  if (!s) {
    M.push_back(p);
    return;
  }
  int a = __builtin_ctz(s);
  s ^= 1 << a;
  for (int b = a + 1; b < 10; b++)
    if ((s >> b) & 1) {
      p[j] = a * 10 + b;
      mat(M, s ^ (1 << b), p, j + 1);
    }
}
unsigned KR[945];
int Kdim;
bool cycle(Pairing a, Pairing b) {
  int s = 1;
  for (int h = 0; h < limit[2]; h++)
    for (int i = 0; i < limit[2] / 2; i++)
      for (int p : {a[i], b[i]}) {
        int q = (1 << (p / 10)) | (1 << (p % 10));
        if (s & q)
          s |= q;
      }
  return s == (1 << limit[2]) - 1;
}
// KR[j] stores the j-th column in a row basis of the connectivity matrix.
void algebra_setup() {
  mat(M6, 63);
  mat(Md, (1 << limit[2]) - 1);
  for (int t = 0; t < 2; t++)
    for (int a = 0; a < 6; a++)
      for (int b = a + 1; b < 6; b++)
        for (int p = 0; p < 225; p++) {
          auto &x = M6[t ? p % 15 : p / 15];
          msk[t][a][b][p] = (find(x.begin(), x.begin() + 3, 10 * a + b) == x.begin() + 3);
        }
  bitset<945> piv[945];
  for (auto &a : Md) {
    bitset<945> row;
    for (int i = 0; i < (int)Md.size(); i++)
      row[i] = cycle(a, Md[i]);
    for (int j = 0; j < (int)Md.size(); j++)
      if (row[j]) {
        if (piv[j].none()) {
          for (int w = 0; w < (int)Md.size(); w++)
            KR[w] |= (int)row[w] << Kdim;
          piv[j] = row;
          Kdim++;
          break;
        }
        row ^= piv[j];
      }
  }
  assert(M6.size() == 15);
  assert(Md.size() == (limit[2]==6 ? 15 : (limit[2]==8 ? 105 : 945)));
  assert(Kdim == 1 << (limit[2] / 2 - 1));
}
int I;
mask able[2][E], single[100], paired[100][100];
int dp[100];
void clear_tables() {
  I = limit[3] == 2 ? edge[port[3][0]][port[3][1]] : -1;
  for (auto &m : able)
    for (auto &x : m)
      x.reset();
  for (int t = 0; t < 2; t++)
    for (int a = 0; a < 6; a++)
      for (int b = a + 1; b < 6; b++) {
        int e = edge[port[t][a]][port[t][b]];
        if (e >= 0)
          able[t][e] |= msk[t][a][b];
      }
  for (int a = 0; a < limit[2]; a++)
    for (int b = a + 1; b < limit[2]; b++) {
      int e = edge[port[2][a]][port[2][b]];
      dp[10 * a + b] = dp[10 * b + a] = e;
    }
}
mask addunions(mask m, const vector<Pair> &r) {
  for (auto [a, b] : r) {
    m |= (able[0][a] & able[1][b]);
    if (m == ALL)
      break;
  }
  return m;
}
mask support(int e, int f = -1) {
  if (e < 0 || f == e)
    return {};
  if (f == -1) {
    auto m = addunions({}, ends1[e]);
    if (m != ALL && I >= 0)
      m = addunions(m, ends2[min(I, e)][max(I, e)]);
    return m;
  }
  if (f < 0)
    return {};
  if (e > f)
    swap(e, f);
  auto m = addunions({}, ends2[e][f]);
  if (m != ALL && I >= 0) {
    int a = e, b = f, c = I;
    if (b > c)
      swap(b, c);
    if (a > b)
      swap(a, b);
    m = addunions(m, ends3[a][b][c]);
  }
  return m;
}
inline mask testpair(int a, int b, int c, int d) {
  int e = dp[10 * a + b], f = dp[10 * c + d];
  if (e < 0 || f < 0)
    return {};
  return support(e, f);
}
int serial[100], serial2[100][100];
mask S(int p) {
  if (serial[p] != lists) {
    serial[p] = lists;
    single[p] = support(dp[p]);
  }
  return single[p];
}
mask T(int p, int q) {
  if (serial2[p][q] != lists) {
    serial2[p][q] = lists;
    int a = p / 10, b = p % 10, c = q / 10, d = q % 10;
    auto m = testpair(a, c, b, d);
    if (m.any())
      m &= testpair(a, d, b, c);
    paired[p][q] = m;
  }
  return paired[p][q];
}
// Bit h is one if l(p)=0 is forced for triangle choices h/15, h%15.
// S blocks a lone link. T blocks two links, in both possible cross pairings.
mask force(const Pairing &p) {
  int t = limit[2] / 2;
  mask m;
  if (t == 3) {
    return S(p[0]) | S(p[1]) | S(p[2]);
  }
  for (int i = 0; i < t; i++)
    for (int j = i + 1; j < t; j++) {
      mask r = ~m;
      for (int a = 0; a < t; a++)
        if (a != i && a != j)
          r &= S(p[a]);
      if (r.none())
        continue;
      r &= T(p[i], p[j]);
      if (t == 5 && r.any())
        for (int a = 0; a < t; a++)
          if (a != i && a != j)
            for (int b = a + 1; b < t; b++)
              if (b != i && b != j)
                r &= T(p[a], p[b]);
      m |= r;
      if (m == ALL)
        return m;
    }
  return m;
}
// Exterior path systems after replacing each three-run region by its
// guaranteed triangle. All D stubs are used in this first pass.
using M3 = array<int, 3>;
struct Shape {
  int active;
  M3 paths;
};
vector<Shape> triangles[15];
void triangles_setup() {
  for (int h = 0; h < 15; h++) {
    auto p = M6[h];
    M3 a = {p[0], p[1], p[2]};
    triangles[h].push_back({63, a});
    for (int i = 0; i < 3; i++)
      for (int j = i + 1; j < 3; j++)
        for (int s = 0; s < 2; s++)
          for (int t = 0; t < 2; t++) {
            int x = s ? p[i] % 10 : p[i] / 10, y = t ? p[j] % 10 : p[j] / 10;
            int z = s ? p[i] / 10 : p[i] % 10, w = t ? p[j] / 10 : p[j] % 10;
            int active = (1 << x) | (1 << y);
            triangles[h].push_back({active, {10 * x + y, -1, -1}});
            triangles[h].push_back({63 ^ active, {10 * z + w, p[3 - i - j], -1}});
          }
  }
}
inline int green(int a, int b, int d, int e) {
  int rem[n];
  for (int i = 0; i < n; i++)
    rem[i] = 2;
  for (int j = 0; j < 3; j++) {
    int m = j == 0 ? a : j == 1 ? b : d;
    while (m) {
      int x = __builtin_ctz(m);
      m &= m - 1;
      rem[port[j][x]]--;
    }
  }
  for (int m = e; m; m &= m - 1)
    rem[port[3][__builtin_ctz(m)]]--;
  for (int init = 0; init < 2; init++) {
    int g = init, w = 0, i = 0;
    for (; i < n; i++) {
      g = rem[i] - g;
      if ((unsigned)g > 1)
        break;
      w |= (g << i);
    }
    if (i == n && g == init)
      return w;
  }
  return -1;
}
struct DS {
  int r[n];
  DS() {
    for (int i = 0; i < n; i++)
      r[i] = i;
  }
  bool join(int a, int b) {
    a = r[a];
    b = r[b];
    if (a == b)
      return false;
    for (int i = 0; i < n; i++)
      if (r[i] == a)
        r[i] = b;
    return true;
  }
};
int lookup[1 << 19];
unsigned key(Pairing m) {
  unsigned s = 0;
  for (int i = 0; i < limit[2]; i++)
    for (int h = 0; h < limit[2] / 2; h++)
      if (m[h] / 10 == i)
        s = 10 * s + m[h] % 10;
  return s;
}
void index_setup() {
  fill(lookup, lookup + (1 << 19), -1);
  for (int j = 0; j < (int)Md.size(); j++) {
    auto v = key(Md[j]);
    assert(v < (1 << 19) && lookup[v] < 0);
    lookup[v] = j;
  }
}
// Pair the internal stubs of X. Only active internal edges are used.
Pairing inside;
int exterior(const Shape &a, const Shape &b, int e, int g) {
  DS r;
  for (int j = 0; j < limit[3] / 2; j++) {
    int f = inside[j];
    if ((e >> (f / 10)) & 1)
      if (!r.join(port[3][f / 10], port[3][f % 10]))
        return -1;
  }
  for (int i = 0; i < n; i++)
    if ((g >> i) & 1)
      if (!r.join(i, (i + 1) % n))
        return -1;
  for (int k = 0; k < 2; k++)
    for (int f : (k ? a.paths : b.paths))
      if (f >= 0) {
        auto t = port[1 - k];
        if (!r.join(t[f / 10], t[f % 10]))
          return -1;
      }
  unsigned v = 0;
  for (int i = 0; i < limit[2]; i++)
    for (int j = i + 1; j < limit[2]; j++)
      if (r.r[port[2][i]] == r.r[port[2][j]])
        v = 10 * v + j;
  assert(v < (1 << 19) && lookup[v] >= 0);
  return lookup[v];
}
int lastgreen[64][64][16], goldgreen[64][64][16];
int memo(int a, int b, int e) {
  if (lastgreen[a][b][e] != lists)
    lastgreen[a][b][e] = lists, goldgreen[a][b][e] = green(a, b, (1 << limit[2]) - 1, e);
  return goldgreen[a][b][e];
}
bool addrow(unsigned *basis, unsigned b) {
  while (b) {
    int j = __builtin_ctz(b);
    if (!basis[j]) {
      basis[j] = b;
      return true;
    }
    b ^= basis[j];
  }
  return false;
}
bool spanrow(unsigned *basis, unsigned b) {
  while (b) {
    int j = __builtin_ctz(b);
    if (!basis[j])
      return false;
    b ^= basis[j];
  }
  return true;
}
long long exact_triangles;
bool rescue(int h, unsigned *base) {
  exact_triangles++;
  auto &A = triangles[h / 15];
  auto &B = triangles[h % 15];
  vector<Pairing> ways;
  mat(ways, (1 << limit[3]) - 1);
  for (auto w : ways) {
    inside = w;
    unsigned basis[16];
    copy(base, base + 16, basis);
    int planted = exterior(A.front(), B.front(), (1 << limit[3]) - 1, 0);
    if (planted < 0 || spanrow(basis, KR[planted]))
      continue;
    for (auto &a : A)
      for (auto &b : B) {
        if (a.active == 63 && b.active == 63)
          continue;
        for (int s = 0; s < (1 << (limit[3] / 2)); s++) {
          int e = 0;
          for (int j = 0; j < limit[3] / 2; j++)
            if (s >> j & 1)
              e |= (1 << (w[j] / 10)) | (1 << (w[j] % 10));
          int g = memo(a.active, b.active, e);
          if (g < 0)
            continue;
          int z = exterior(a, b, e, g);
          if (z >= 0)
            addrow(basis, KR[z]);
        }
      }
    if (!spanrow(basis, KR[planted]))
      return false;
  }
  return true;
}

int two_triangles() {
  clear_tables();
  int dim = 0;
  unsigned basis[16] = {};
  mask masks[945];
  // A full-rank set of forced zero coordinates gives a fast certificate.
  for (int i = 0; i < (int)Md.size(); i++) {

    masks[i] = force(Md[i]);
    if (masks[i] == ALL) {
      dim += addrow(basis, KR[i]);
      if (dim == Kdim)
        return 0;
    }
  }
  miss++;
  int ans = 0;
  for (int h = 0; h < 225; h++) {
    unsigned basis2[16];
    copy(basis, basis + 16, basis2);
    int d = dim;
    for (int j = 0; j < (int)Md.size() && d < Kdim; j++)
      if (masks[j][h]) {
        d += addrow(basis2, KR[j]);
      }
    if (d < Kdim && !rescue(h, basis2))
      ans++;
  }

  return ans;
}

// One triangle A, two four-run leaves B,D. Each nonempty even subset of
// four-run ports has a block of matching indices. The central green edge
// choice is unique at odd n and is indexed by its required degree vector.
int pow3[n], gr[177147];
struct Block {
  int m;    // active mask
  int k;    // number pairs
  int id;   // first matching ID
  int size; // number of matchings
  int p3;
};
vector<Block> aq, dq;
int ordinal[256][10000]; // active >0, partner key
vector<Pairing> subsets;
int key8(const Pairing &p, int k) {
  int j = 0;
  for (int i = 0; i < k; i++)
    j = 10 * j + p[i] % 10;
  return j;
}
unsigned fromA[763];
void both_setup() {
  for (auto &r : ordinal) fill(r, r+10000, -1);
  pow3[0] = 1;
  for (int i = 1; i < n; i++)
    pow3[i] = 3 * pow3[i - 1];
  fill(gr, gr + 177147, -1);
  for (int g = 0; g < 1 << n; g++) {
    int z = 0;
    for (int i = 0; i < n; i++)
      z += (2 - ((g >> i) & 1) - ((g >> ((i + n - 1) % n)) & 1)) * pow3[i];
    assert(gr[z] == -1);
    gr[z] = g;
  }
  for (int k = 1; k <= 4; k++)
    for (int m = 0; m < 256; m++)
      if (__builtin_popcount(m) == 2 * k) {
        vector<Pairing> M;
        mat(M, m);
        int start = subsets.size();
        Block x = {m, k, start, (int)M.size(), 0};
        if (m < 64)
          aq.push_back(x);
        dq.push_back(x);
        for (auto &p : M) {
          int id = subsets.size();
          assert(ordinal[m][key8(p, k)] == -1);
          ordinal[m][key8(p, k)] = id;
          subsets.push_back(p);
        }
      }
  assert(subsets.size() == 763);

  for (int j = 0; j < 15; j++)
    for (auto x : triangles[j]) {
      Pairing p = {};
      int k = 0;
      for (auto i : x.paths)
        if (i >= 0)
          p[k++] = min(i, 10 * (i % 10) + i / 10);
      sort(p.begin(), p.begin() + k);
      assert(ordinal[x.active][key8(p, k)] >= 0);
      fromA[ordinal[x.active][key8(p, k)]] |= 1 << j;
    }
}
inline int indexDS(DS &r, int m) {
  int k = 0;
  for (int i = 0; i < 8; i++)
    if (m >> i & 1)
      for (int j = i + 1; j < 8; j++)
        if (m >> j & 1)
          if (r.r[port[2][i]] == r.r[port[2][j]])
            k = 10 * k + j;
  assert(ordinal[m][k] >= 0);
  return ordinal[m][k];
}

struct Basis57 {
  unsigned long long p[57] = {};
  int d = 0;
  int add(unsigned long long x) {
    while (x) {
      int k = 63 - __builtin_clzll(x);
      if (!p[k]) {
        p[k] = x;
        d++;
        return 1;
      }
      x ^= p[k];
    }
    return 0;
  }
  bool has(unsigned long long x) {
    while (x) {
      int k = 63 - __builtin_clzll(x);
      if (!p[k])
        return false;
      x ^= p[k];
    }
    return true;
  }
  void include(int key) {
    for (auto v : rel[key])
      if (v)
        add(v);
  }
};
void prepare_codes() {
  for (auto *t : {&aq, &dq}) {
    int x = t == &aq ? 0 : 2;
    for (auto &q : *t) {
      q.p3 = 0;
      for (int m = q.m; m; m &= m - 1)
        q.p3 += pow3[port[x][__builtin_ctz(m)]];
    }
  }
}
// First retain all original B paths. Enumerate everything possible
// outside D. Every choice with at least one central green edge forces
// zero rows of the four-run signature. Try the opposite orientation too.
struct Open {
  DS x;
  unsigned mask;
  int dm;
};
vector<Open> pre;
void collect() {
  pre.clear();
  int y = 0;
  for (int i = 0; i < 8; i++)
    y += pow3[port[1][i]];
  for (auto &a : aq)
    for (auto &d : dq) {
      int g = gr[a.p3 + d.p3 + y];
      if (g <= 0)
        continue;
      DS r;
      for (int z = g; z; z &= z - 1) {
        int i = __builtin_ctz(z);
        r.join(i, (i + 1) % n);
      }
      for (int f = a.id; f < a.id + a.size; f++)
        if (fromA[f]) {
          DS x = r;
          bool ok = true;
          for (int i = 0; i < a.k; i++) {
            int e = subsets[f][i];
            if (!x.join(port[0][e / 10], port[0][e % 10])) {
              ok = false;
              break;
            }
          }
          if (ok)
            pre.push_back({x, fromA[f], d.m});
        }
    }
}
bool joinB(DS &x, int u) {
  for (int e : Md[u]) {
    if (e == 0)
      break;
    if (!x.join(port[1][e / 10], port[1][e % 10]))
      return false;
  }
  return true;
}
bool joinA(DS &x, int h) {
  for (int e : triangles[h][0].paths)
    if (!x.join(port[0][e / 10], port[0][e % 10]))
      return false;
  return true;
}
int forced(int h, int u) {
  DS r;
  if (!joinB(r, u) || !joinA(r, h))
    return 0;
  int p = indexDS(r, 255);
  Basis57 val;
  for (auto &w : pre)
    if ((w.mask >> h) & 1) {
      DS z = w.x;
      if (!joinB(z, u))
        continue;
      int j = indexDS(z, w.dm);
      val.include(j);
      if (val.has(rel[p][0]))
        return 1;
    }
  return 2;
}
int connectors(int t) {
  int c = 0;
  for (int i = 0; i < 7; i++)
    if (port[t][i] == port[t][i + 1])
      c++;
  return c;
}
// B-only connectors already have forced degree two. Pairings with
// the same induced matching of the other B stubs have identical effects.
vector<int> representatives() {
  vector<int> ids;
  unsigned char used[10000] = {};
  int m = 0;
  for (int i = 0; i < 7; i++)
    if (port[1][i] == port[1][i + 1])
      m |= 3 << i;
  for (int j = 0; j < 105; j++) {
    DS z;
    if (!joinB(z, j))
      continue;
    int v = 0;
    for (int x = 0; x < 8; x++)
      if (!(m >> x & 1))
        for (int y = x + 1; y < 8; y++)
          if (!(m >> y & 1))
            if (z.r[port[1][x]] == z.r[port[1][y]])
              v = 10 * v + y;
    if (used[v])
      continue;
    ids.push_back(j);
    used[v] = 1;
  }
  return ids;
}
int attempt(int active) {
  prepare_codes();
  collect();
  auto ids = representatives();
  int out = 0;
  for (int h = 0; h < 15; h++)
    if ((active >> h) & 1)
      for (int u : ids) {
        int status = forced(h, u);
        if (status == 2) {
          out |= 1 << h;
          break;
        }
      }
  return out;
}
int conditioned() {
  bool sw = connectors(1) < connectors(2);
  if (sw)
    swap(port[1], port[2]);
  int bad = attempt(32767);
  if (sw)
    swap(port[1], port[2]);
  if (bad) {

    if (!sw)
      swap(port[1], port[2]);
    bad = attempt(bad);
    if (!sw)
      swap(port[1], port[2]);
  }

  return bad;
}

// Remaining one-triangle cases. The unknown vector is now the tensor
// product of the 57-dimensional signatures on B and D. No factorisation
// assumption on this tensor is needed for the linear elimination.
struct Bit57 {
  uint64_t w[57] = {};
  bool zero() const {
    for (auto x : w)
      if (x)
        return false;
    return true;
  }
  void addProduct(uint64_t a, uint64_t b) {
    while (a) {
      int j = __builtin_ctzll(a);
      w[j] ^= b;
      a &= a - 1;
    }
  }
};
struct Joint {
  Bit57 pivot[57][57];
  int highest[57][57] = {};
  int epoch = 0;
  void reset() { epoch++; }
  bool reduce(Bit57 &v, bool save) {
    for (int i = 56; i >= 0; i--)
      while (v.w[i]) {
        int j = 63 - __builtin_clzll(v.w[i]);
        auto &p = pivot[i][j];
        if (highest[i][j] != epoch) {
          if (save) {
            highest[i][j] = epoch;
            p = v;
          }
          return false;
        }
        for (int t = 0; t <= i; t++)
          v.w[t] ^= p.w[t];
      }
    return true;
  }
} system57;
int ids[256][8], width[256], rowDegree[256];
vector<Pairing> Kbasis(int k) {
  if (k == 1)
    return vector<Pairing>{{1}};
  vector<Pairing> v;
  for (auto M : Kbasis(k - 1)) {
    int i = 2 * k - 2;
    M[k - 1] = 10 * i + i + 1;
    v.push_back(M);
    for (int j = 0; j < k - 1; j++)
      if (M[j] % 10 == i - 1)
        M[j]++;
    M[k - 1] = 10 * (i - 1) + i + 1;
    v.push_back(M);
  }
  return v;
}
void kb_setup() {
  for (auto &q : dq) {
    int a[8], i = 0;
    for (int x = q.m; x; x &= x - 1)
      a[i++] = __builtin_ctz(x);
    int w = 0;
    for (auto M : Kbasis(q.k)) {
      int v = 0;
      for (int i = 0; i < q.k; i++)
        v = 10 * v + a[M[i] % 10];
      int id = ordinal[q.m][v];
      assert(id >= q.id && id < q.id + q.size);
      ids[q.m][w++] = id;
    }
    width[q.m] = w;
    rowDegree[q.m] = q.k == 4 ? 1 : 1 << (3 - q.k);
  }
}
bool joinMatch(DS &v, int side, int id, int k) {
  for (int j = 0; j < k; j++) {
    int f = subsets[id][j];
    if (!v.join(port[side][f / 10], port[side][f % 10]))
      return false;
  }
  return true;
}
// The connectivity matrix is antidiagonal on the chosen basis.
// With x edges on X already joined, all B links and all but the last D
// link must complete a tree. Reverse both basis orders on the dual side.
bool pushJoint(const DS &state, const Block &b, const Block &d, Bit57 &target, bool planted = false) {
  int s = width[b.m], t = width[d.m];
  int i0[64], j0[64], k = 0;
  for (int i = 0; i < s; i++) {
    DS x = state;
    if (!joinMatch(x, 1, ids[b.m][i], b.k))
      continue;
    for (int j = 0; j < t; j++) {
      DS y = x;
      if (!joinMatch(y, 2, ids[d.m][j], d.k - 1))
        continue;
      i0[k] = ids[b.m][s - 1 - i];
      j0[k++] = ids[d.m][t - 1 - j];
    }
  }
  for (int i = 0; i < rowDegree[b.m]; i++)
    for (int j = 0; j < rowDegree[d.m]; j++) {
      Bit57 v;
      for (int z = 0; z < k; z++)
        v.addProduct(rel[i0[z]][i], rel[j0[z]][j]);
      if (planted) {
        target = v;
        return target.zero();
      }
      system57.reduce(v, true);
    }
  return system57.reduce(target, false);
}
bool joint(int h) {
  system57.reset();
  prepare_codes();
  DS r;
  if (!joinA(r, h))
    return true;
  Bit57 target;
  if (pushJoint(r, dq.back(), dq.back(), target, true))
    return true;
  for (auto &a : triangles[h]) {
    DS z;
    bool ok = true;
    for (int e : a.paths)
      if (e >= 0 && !z.join(port[0][e / 10], port[0][e % 10])) {
        ok = false;
        break;
      }
    if (!ok)
      continue;
    int p3 = 0;
    for (int u = a.active; u; u &= u - 1)
      p3 += pow3[port[0][__builtin_ctz(u)]];
    for (auto &b : dq) {
      int x = p3;
      for (int u = b.m; u; u &= u - 1)
        x += pow3[port[1][__builtin_ctz(u)]];
      for (auto &d : dq) {
        int g = gr[x + d.p3];
        if (g <= 0)
          continue;
        DS y = z;
        bool pass = true;
        for (int w = g; w; w &= w - 1) {
          int i = __builtin_ctz(w);
          if (!y.join(i, (i + 1) % n)) {
            pass = false;
            break;
          }
        }
        if (pass && pushJoint(y, b, d, target))
          return true;
      }
    }
  }
  return false;
}

bool print_remaining;
void process() {
  int bad = 0;
  if (type == 3) {
    int w = conditioned();
    if (w) {
      joint_lists++;
      if (print_remaining) {
        for (int d : word)
          printf("%x", d);
        printf(" %d\n", w);
      }
      for (; w; w &= w - 1) {
        joint_cases++;
        int h = __builtin_ctz(w);
        if (!joint(h))
          bad |= 1 << h;
      }
    }
  } else
    bad = two_triangles();
  if (bad) {
    fail++;
    if (fail <= 8) {
      fprintf(stderr, "unresolved ");
      for (int d : word)
        fprintf(stderr, "%x", d);
      fprintf(stderr, " %d\n", bad);
    }
  }
}
void gen(int i) {
  if (i == n) {
    for (int x = 0; x < 4; x++) assert(seen[x] == limit[x]);
    if ((word[0] == 0 || (word[0] == 5 && limit[1] == 6) || (word[0] == 10 && limit[2] == 6)) &&
        word[0] == word[n - 1])
      return;
    if (limit[3] == 2 && (port[3][1] - port[3][0] == 1 || port[3][1] - port[3][0] == n - 1))
      return;
    if (!representative())
      return;
    lists++;
    process();
    return;
  }
  for (int x = 0; x < 4; x++)
    for (int y = x; y < 4; y++) {
      int w = 4 * x + y;
      if (i && w < word[0])
        continue;
      if (!i && w > 3)
        continue; // some occurrence of 0
      if (x == y && x == 3 && limit[3] == 2)
        continue;
      if (x == y && i && x < 3 && limit[x] == 6 && word[i - 1] == w)
        continue;
      if (seen[x] == limit[x] || seen[y] + (x == y) >= limit[y])
        continue;
      word[i] = w;
      port[x][seen[x]++] = i;
      port[y][seen[y]++] = i;

      gen(i + 1);
      --seen[y];
      --seen[x];
    }
}

int main(int argc, char **argv) {
  if (argc < 2 || strlen(argv[1]) != 1 || argv[1][0] < '0' || argv[1][0] > '3')
    return 2;
  setup(argv[1][0] - '0');
  if ((n == 9 && type != 0) || (n == 10 && type > 1)) return 2;
  print_remaining = (argc > 2 && strcmp(argv[2], "--replay") == 0);
  if (type != 3)
    closure_setup(limit[3] == 2);
  algebra_setup();
  triangles_setup();
  index_setup();
  if (type == 3) {
    both_setup();
    kb_setup();
  }
  gen(0);
  fprintf(stderr,
          "centre %d, shape %d, %lld lists, %lld full-rank misses, %lld triangle tests, %lld joint lists, %lld "
          "joint cases, %lld unresolved\n",
          n, type, lists, miss, exact_triangles, joint_lists, joint_cases, fail);
  return fail != 0 || lists == 0;
}
