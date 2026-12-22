"""Check sharpness at n=2q and enumerate multigraph complements at n=2q+1."""

from itertools import combinations, permutations


def factors(U, q):
    if q == 0:
        if not U:
            yield ()
        return
    if len(U) < 2 * q:
        return
    for length in range(2, len(U) - 2 * (q - 1) + 1):
        for B in combinations(U[1:], length - 1):
            V = tuple(i for i in U[1:] if i not in B)
            for P in permutations(B):
                if length > 2 and P[0] > P[-1]:
                    continue
                C = (U[0],) + P
                for tail in factors(V, q - 1):
                    yield (C,) + tail


def inspect(F, required=None):
    n = sum(map(len, F))
    labels = {a: i for i, C in enumerate(F) for a in C}
    red = tuple(range(n))
    arcs = [e for C in (red,) + F for e in zip(C, C[1:] + C[:1])]
    nb = [[] for _ in red]
    for j, (a, b) in enumerate(arcs):
        nb[a].append((b, 1 << j))
        nb[b].append((a, 1 << j))
    bits = (1 << n) - 1
    targets = [0] * n
    if required:
        i, j = required
        assert len({labels[x] for h in required for x in arcs[h]}) == len(F)
        targets[i] = 1 << j
    else:
        for i in range(n):
            for j in range(i + 1, len(arcs)):
                if len({labels[x] for h in (i, j) for x in arcs[h]}) == len(F):
                    targets[i] |= 1 << j

    def dfs(v, remain, edges):
        for w, e in nb[v]:
            if edges & e:
                continue
            if not remain and not w:
                cycle = edges | e
                if cycle != bits:
                    ok = cycle ^ (bits << n)
                    for j in range(n):
                        if cycle >> j & 1:
                            targets[j] &= ~ok
            elif remain >> w & 1:
                dfs(w, remain ^ (1 << w), edges | e)
            if not any(targets):
                return

    tests = sum(a.bit_count() for a in targets)
    dfs(0, bits ^ 1, 0)
    return tests, sum(a.bit_count() for a in targets)


examples = [
    (((1, 2),), (0, 1)),
    (((1, 2), (3, 4)), (0, 2)),
    (((1, 3), (2, 4), (5, 6)), (0, 4)),
    (((1, 7), (2, 8), (3, 5), (4, 6)), (0, 2)),
]

if __name__ == "__main__":
    for q, (F, e) in enumerate(examples, 1):
        assert inspect(tuple(tuple(a - 1 for a in C) for C in F), e) == (1, 1)
        count = checks = 0
        for V in factors(tuple(range(2 * q + 1)), q):
            a, b = inspect(V)
            assert not b, (q, V, b)
            count += 1
            checks += a
        print(
            q,
            "circuits, threshold example verified,",
            count,
            "graphs and",
            checks,
            "tests one vertex above",
        )
