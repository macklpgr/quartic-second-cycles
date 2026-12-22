"""Parity families and orientation tests on labelled quartic multigraphs."""

from verify_parallel import factors
from collections import Counter


def inspect(F, witness=None):
    n = sum(map(len, F))
    red = tuple(range(n))
    arcs = [e for C in (red,) + F for e in zip(C, C[1:] + C[:1])]
    nb = [[] for _ in red]
    for j, (a, b) in enumerate(arcs):
        nb[a].append((b, j))
        nb[b].append((a, j))
    bits = (1 << n) - 1
    HCs = []

    def dfs(v, remain, edges, order):
        for w, j in nb[v]:
            if edges >> j & 1:
                continue
            if not remain and not w:
                if order[0] < j:
                    HCs.append((edges | 1 << j, order + (j,)))
            elif remain >> w & 1:
                dfs(w, remain ^ (1 << w), edges | 1 << j, order + (j,))

    dfs(0, bits ^ 1, 0, ())

    def shape(H):
        edges, order = H
        group = {}
        arrivals = {}
        m = 0
        for i in range(n):
            if i in group:
                continue
            a = i
            while a not in group:
                group[a] = m
                b, j = next(
                    (b, j)
                    for b, j in nb[a]
                    if not (edges >> j & 1) and (a not in arrivals or arrivals[a] != j)
                )
                arrivals[b] = j
                a = b
            m += 1
        outgoing = {}
        incoming = {}
        i = 0
        for j in order:
            outgoing[i] = j
            a, b = arcs[j]
            i = a + b - i
            incoming[i] = j
        pairs = []
        eta = []
        for i in range(n):
            # Pair labels are XOR differences of incident edge positions.
            # The order-three slot cycles labels 1, 2, 3.
            L = sorted(e for _, e in nb[i])
            p = L.index(incoming[i]) ^ L.index(outgoing[i])
            pairs.append(p)
            eta.append(
                int((L.index(incoming[i]) ^ ((p % 3) + 1)) == L.index(arrivals[i]))
            )
        return (m, group, pairs, eta, arrivals, incoming, outgoing)

    A = {H: shape(H) for H in HCs}
    tot = Counter()
    for e in range(n):
        u, v = arcs[e]
        S = []
        D = [[], []]
        N = []
        for H in HCs:
            if not H[0] >> e & 1:
                continue
            m, g, p, h, _, _, _ = A[H]
            if m == 1:
                D[h[u] ^ h[v]].append(H)
            elif m == 2 and g[u] != g[v]:
                S.append(H)
            else:
                N.append(H)
        # Test both parity families including cases with no crossing cycle.
        for j in range(2):
            assert len(S) + len(D[j]) >= 4 or not S and not D[j]
            mask = 0
            parity = Counter()
            for H in S + D[j]:
                mask ^= H[0]
                for i, k in enumerate(A[H][2]):
                    parity[i, k] += 1
            assert mask == 0 and not any(h % 2 for h in parity.values())
        d = len(D[0]) + len(D[1])
        if witness is not None:
            witness[e] = (len(S), d, len(N))
        if S:
            assert len(S) + d >= 4 + (2 if d else 0)
        if not d and n > 6:
            # Compare the two sides of the oriented incidence identity.
            # On a red edge use the complement of the arrival bit
            # for the switched green neighbour.
            par = Counter()
            for H in S:
                m, g, p, h, ar, inc, out = A[H]
                flip = int(inc[v] != e)
                for i in range(n):
                    L = sorted(e for _, e in nb[i])
                    for x in L:
                        if H[0] >> x & 1:
                            y = L[L.index(x) ^ (p[i] % 3 + 1)]
                            b = 1 ^ int(ar[i] == y) ^ h[u if g[i] == g[u] else v] ^ flip
                            par[i, x, 1] += b
                        else:
                            b = int(ar[i] == x) ^ h[u if g[i] == g[u] else v] ^ flip
                            par[i, x, 0] += b
            for H in N:
                m, g, p, h, ar, inc, out = A[H]
                coeff = (h[u] ^ h[v]) if m == 2 else int(m == 3 and g[u] != g[v])
                if not coeff:
                    continue
                for i in range(n):
                    if g[i] in (g[u], g[v]):
                        continue
                    for _, x in nb[i]:
                        par[i, x, (H[0] >> x) & 1] += 1
            assert not any(t % 2 for t in par.values()), (F, e, par)
            if len(S) == 4 and not N:
                for i in range(n):
                    P = Counter(tuple(j for _, j in nb[i] if H[0] >> j & 1) for H in S)
                    assert not any(t % 2 for t in P.values())
        if S:
            tot[len(S), d, len(N)] += 1
    return tot


if __name__ == "__main__":
    for n in range(5, 9):
        counts = Counter()
        num = 0
        for F in factors(tuple(range(n)), 2):
            counts += inspect(F)
            num += 1
        print(
            n,
            num,
            "graphs,",
            sum(counts.values()),
            "crossing cases, minimum multiplicity",
            min(sum(k) for k in counts),
            flush=True,
        )
