"""Generate binary linear forms for the four-run closure calculation.

Run python3 -B boundary.py > boundary.inc, then compile centre.cpp.
No third-party dependencies. The joint replay in replay.py derives its own
forms from the full split counts in raw.py.
"""

from functools import cache, reduce
from itertools import combinations
from operator import xor
import sys


def bits(n):
    while n:
        v = n & -n
        n ^= v
        yield v.bit_length() - 1


def mat(vertices):
    """Perfect matchings, ordered by smaller endpoint in each edge."""
    if not vertices:
        yield ()
        return
    a = vertices[0]
    for i, b in enumerate(vertices[1:], 1):
        for M in mat(vertices[1:i] + vertices[i + 1 :]):
            yield ((a, b),) + M


def onewalk(x, y):
    """Two matchings on the same nonempty set close into a single cycle."""
    mate = {}
    for i, j in y:
        mate[i], mate[j] = j, i
    for i, j in x[:-1]:
        if mate[i] == j:
            return False
        a, b = mate[i], mate[j]
        mate[a], mate[b] = b, a
    return True


def eliminate(v, pivots):
    while v and v.bit_length() in pivots:
        v ^= pivots[v.bit_length()]
    return v


def pivot(v, pivots):
    v = eliminate(v, pivots)
    if v:
        pivots[v.bit_length()] = v


def outer(u, v, dim):
    return sum(u << (i * dim) for i in bits(v))


def standard(k):
    if k == 1:
        yield ((0, 1),)
        return
    i = 2 * k - 2
    for old in standard(k - 1):
        yield old + ((i, i + 1),)
        shifted = tuple((x, i if y == i - 1 else y) for x, y in old)
        yield shifted + ((i - 1, i + 1),)


@cache
def bas(mask):
    if mask == 0:
        return ((),)
    v = tuple(bits(mask))
    return tuple(tuple((v[x], v[y]) for x, y in M) for M in standard(len(v) // 2))


def check_basis():
    for k in range(1, 5):
        M = tuple(mat(tuple(range(2 * k))))
        A = bas((1 << (2 * k)) - 1)
        for x in M:
            for y in M:
                q = sum(onewalk(x, s) and onewalk(y, t) for s, t in zip(A, reversed(A))) % 2
                assert q == onewalk(x, y)
        for i, x in enumerate(A):
            for j, y in enumerate(A):
                assert onewalk(x, y) == (i + j == len(A) - 1)


def span():
    """Parametrise all closure data satisfying Thomason's parity equations."""

    @cache
    def val(m, F):
        if not m:
            return 1
        return sum(1 << i for i, T in enumerate(bas(m)) if onewalk(F, T))

    # For each unordered split of the eight stubs, assign one variable
    # per pair of basis matchings. Empty sides have dimension one.
    offset = {}
    total = 0
    for m in range(128):
        if m.bit_count() % 2:
            continue
        offset[m] = total
        total += len(bas(m)) * len(bas(255 ^ m))

    def code(m, F, G):
        if m > 127:
            m ^= 255
            F, G = G, F
        return outer(val(m, F), val(m ^ 255, G), len(bas(m))) << offset[m]

    pivots = {}
    for M in mat(tuple(range(8))):
        eq = {(i, j): 0 for i, j in combinations(range(4), 2)}
        total_parity = 0
        for S in range(8):  # fourth link always on side G
            F = tuple(e for i, e in enumerate(M) if (S >> i) & 1)
            G = tuple(e for i, e in enumerate(M) if not ((S >> i) & 1))
            m = sum(1 << a for a in sum(F, ()))
            z = code(m, F, G)
            total_parity ^= z
            for i, j in eq:
                if ((S >> i) ^ (S >> j)) & 1 == 0:
                    eq[i, j] ^= z
        for v in eq.values():
            pivot(v, pivots)
        pivot(total_parity, pivots)

    # Express all coefficients in terms of the free binary variables.
    coeff = []
    d = 0
    for j in range(total):
        if j + 1 in pivots:
            q = pivots[j + 1] ^ (1 << j)
            coeff.append(reduce(xor, (coeff[i] for i in bits(q)), 0))
        else:
            coeff.append(1 << d)
            d += 1

    assert total == 260 and len(pivots) == 203 and d == 57
    print(
        f"{total} coordinates, {len(pivots)} independent equations, dimension {d}",
        file=sys.stderr,
    )

    def conv(m, F, G):
        return reduce(xor, (coeff[j] for j in bits(code(m, F, G))), 0)

    return conv


if __name__ == "__main__":
    check_basis()
    c = span()
    rows = []
    for i in range(1, 5):
        for m in range(256):
            if m.bit_count() != 2 * i:
                continue
            for M in mat(tuple(bits(m))):
                rows.append([c(m, M, H) for H in bas(m ^ 255)])
    assert len(rows) == 763
    print("static const uint64_t rel[763][4]={")
    for row in rows:
        print("{" + ",".join(hex(z) + "ULL" for z in row) + "},")
    print("};")
