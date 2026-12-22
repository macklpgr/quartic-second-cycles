// Independent cycle search. All green cycle factors complementary to
// the fixed red cycle, with no quotient by rotations of the red cycle.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <cstdlib>
using namespace std;
constexpr int bound = 15;
using bits = unsigned;
int n, q;
bits col[bound], edge[bound][bound], nbr[bound], targets[bound];
unsigned long long graphs, required[2], fail, bypair;
bits all;
void found(bits t) {
  if (t == all)
    return;
  for (bits h = t & all; h; h &= h - 1)
    targets[__builtin_ctz(h)] &= ~(t ^ ((all << n)));
}
bool complete() {
  for (int i = 0; i < n; i++)
    if (targets[i])
      return false;
  return true;
}
void tour(int first, int v, bits left, bits t) {
  if (!left) {
    if (first < v && edge[v][0])
      found(t | edge[v][0]);
    return;
  }
  for (bits h = nbr[v] & left; h; h &= h - 1) {
    int j = __builtin_ctz(h);
    tour(first, j, left ^ (1u << j), t | edge[v][j]);
    if (complete())
      return;
  }
}
int green[bound][2];
void inspect() {
  graphs++;
  for (int i = 0; i < n; i++) {
    bits Q = col[i] | col[(i + 1) % n];
    targets[i] = 0;
    for (int j = 0; j < n; j++) {
      if (j > i && (Q | col[j] | col[(j + 1) % n]) == (1u << q) - 1) {
        targets[i] |= 1u << j;
        required[0]++;
      }
      if ((Q | col[green[j][0]]) == (1u << q) - 1) {
        targets[i] |= 1u << (n + j);
        required[1]++;
      }
    }
  }
  for (bits h = nbr[0]; h && !complete(); h &= h - 1) {
    int j = __builtin_ctz(h);
    tour(j, j, all ^ 1 ^ (1u << j), edge[0][j]);
  }
  if (!complete()) {
    fail++;
    for (auto &p : green)
      printf("%d-%d ", p[0], p[1]);
    for (int i = 0; i < n; i++)
      if (targets[i])
        printf("%d mask %x", i, targets[i]);
    puts("");
    fflush(stdout);
    exit(1);
  }
}
void add(int a, int b, int h) {
  edge[a][b] = edge[b][a] = 1u << h;
  nbr[a] |= 1u << b;
  nbr[b] |= 1u << a;
  if (h >= n)
    green[h - n][0] = a, green[h - n][1] = b;
}
void drop(int a, int b) {
  edge[a][b] = edge[b][a] = 0;
  nbr[a] ^= 1u << b;
  nbr[b] ^= 1u << a;
}
void cycle(int cls, int first, int next, int last, int len, bits left, int count) {
  if (len >= 3 && next < last && !edge[first][last] && ((cls == q - 1) == (left == 0))) {
    add(first, last, n + count);
    if (!left)
      inspect();
    else {
      int v = __builtin_ctz(left);
      col[v] = 1u << (cls + 1);
      cycle(cls + 1, v, -1, v, 1, left ^ (1u << v), count + 1);
    }
    drop(first, last);
  }
  if (__builtin_popcount(left) <= 3 * (q - cls - 1))
    return;
  for (bits h = left & ~nbr[last]; h; h &= h - 1) {
    int v = __builtin_ctz(h);
    col[v] = 1u << cls;
    add(last, v, n + count);
    cycle(cls, first, len == 1 ? v : next, v, len + 1, left ^ (1u << v), count + 1);
    drop(last, v);
  }
}
int main(int argc, char **argv) {
  if (argc != 3)
    return 2;
  q = atoi(argv[1]);
  n = atoi(argv[2]);
  assert(n >= 3 * q && n <= bound && q >= 2);
  all = (1u << n) - 1;
  for (int i = 0; i < n; i++)
    add(i, (i + 1) % n, i);
  col[0] = 1;
  cycle(0, 0, -1, 0, 1, all ^ 1, 0);
  printf("q=%d n=%d labelled factors=%llu retain both=%llu retain-and-avoid=%llu failed=%llu\n", q, n,
         graphs, required[0], required[1], fail);
}
