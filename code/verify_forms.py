"""Audit the order correction and the duplicate-mark rule in the paper.

Compare the formulas with direct trail tracing on all ordered contact
systems of at most four switches on two and three initial circuits.
"""

from itertools import combinations, permutations, product

SWITCHES = tuple(product(range(2), repeat=2))
# At repeats H=(1,eta), A=(x,x*eta+delta). Only these choices can occur.
LOCAL = tuple((eta, x, delta) for eta, x, delta in product(range(2), repeat=3) if delta <= x)


def orders(c, n):
    # Order marks by the Hamilton colour. All cyclic orders on each
    # circuit opposite that colour, including the empty order.
    for labels in product(range(c - 1), repeat=n):
        groups = [tuple(i for i in range(n) if labels[i] == j) for j in range(c - 1)]
        for other in product(*(permutations(g) for g in groups)):
            yield labels, other


def trace(labels, other, maps):
    if () in other or (0, 0) in maps:
        return 0
    # Four ends per position, labelled Hamilton in/out then opposite
    # in/out. Join successive marks along every oriented circuit.
    n = len(labels)
    next_end = {}

    def join(i, j):
        next_end[i] = j
        next_end[j] = i

    for offset, g in [(0, tuple(range(n)))] + [(2, g) for g in other]:
        for i, j in zip(g, g[1:] + g[:1]):
            join(4 * i + 1 + offset, 4 * j + offset)
    partner = {(0, 1): 1, (1, 0): 3, (1, 1): 2}
    x = 0
    visited = set()
    while x not in visited:
        z = x ^ partner[maps[x // 4]]
        visited.update((x, z))
        x = next_end[z]
    return int(len(visited) == 4 * n)


def expression(labels, other, marks, local):
    c = len(other) + 1
    r = len(marks)
    if r < c - 1:
        return 0

    def omega(i, j):
        a, s, u = marks[i]
        b, t, v = marks[j]
        if a == b:
            eta, x, delta = local[a]
            return (eta * delta) ^ x ^ delta
        if labels[a] == labels[b]:
            g = other[labels[a]]
            k = int((a < b) == (g.index(a) < g.index(b)))
        else:
            k = int((a < b) == (labels[a] == 0))
        return (u * v) ^ (k * s * t)

    total = 0
    for W in combinations(range(r), c - 1):
        if not all(marks[i][1] for i in W):
            continue
        if len({labels[marks[i][0]] for i in W}) != c - 1:
            continue
        J = [i for i in range(r) if i not in W]
        if not J:
            total ^= 1
        elif len(J) == 1:
            total ^= marks[J[0]][2]
        elif len(J) == 2:
            total ^= omega(*J)
        else:
            assert len(J) == 3
            for i in J:
                total ^= marks[i][2] * omega(*(j for j in J if i != j))
    return total


def distinct(c):
    tested = 0
    for r in range(1, 5):
        for labels, other in orders(c, r):
            for maps in product(SWITCHES, repeat=r):
                marks = tuple((i, *p) for i, p in enumerate(maps))
                lhs = trace(labels, other, maps)
                rhs = expression(labels, other, marks, {})
                assert lhs == rhs, (labels, other, maps, lhs, rhs)
                tested += 1
    return tested


def repeated(c):
    tested = 0
    for count in range(1, 4):
        for labels, other in orders(c, count):
            for k in range(1, min(count, 4 - count) + 1):
                for W in combinations(range(count), k):
                    options = [LOCAL if i in W else SWITCHES for i in range(count)]
                    for data in product(*options):
                        local = {}
                        full = []
                        reduced = []
                        for i, t in enumerate(data):
                            if i not in W:
                                full.append((i, *t))
                                reduced.append((i, *t))
                                continue
                            eta, x, delta = local[i] = t
                            full.extend(((i, 1, eta), (i, x, (x * eta) ^ delta)))
                            reduced.append((i, delta, (eta * delta) ^ x ^ delta))
                        lhs = expression(labels, other, full, local)
                        rhs = expression(labels, other, reduced, {})
                        assert lhs == rhs, (labels, other, full, reduced, lhs, rhs)
                        tested += 1
    return tested


if __name__ == "__main__":
    for c in (2, 3):
        print(c, "circuits,", distinct(c), "direct traces,", repeated(c), "duplicate cases")
