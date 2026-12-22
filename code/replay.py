"""Recheck the joint cases without the generated C++ table.

Compute the dual of a greedy matching basis, enumerate central edge sets
directly, trace paths and reduce 3249-bit rows using Python integers.
"""
from functools import cache
from itertools import product
import sys
from raw import match, split, derive, bits, parity, connected, insert

data = derive()


@cache
def greedy(m):
    """Pick the first independent rows. Invert the restricted matrix."""
    rows, chosen = {}, []
    for P in match(m):
        y = sum(1 << i for i, Q in enumerate(match(m)) if connected(P, Q))
        if insert(rows, y) is None:
            chosen.append(P)
    rows = {}
    for i, P in enumerate(chosen):
        v = sum(1 << j for j, Q in enumerate(chosen) if connected(P, Q))
        assert insert(rows, v, 1 << i) is None
    inv = {}
    for j in reversed(range(len(chosen))):
        x, y = rows[j]
        inv[j] = y ^ parity(inv[k] for k in bits(x ^ (1 << j)))
    return tuple(chosen), tuple(inv[i] for i in range(len(chosen)))


@cache
def duals(m):
    L, inverse = greedy(m)
    return [tuple(parity(data[split(L[i], V)] for i in bits(row)) for row in inverse)
            for V in greedy(255 ^ m)[0]]


def systems(h):
    # Enumerate the eight possible subsets of triangle edges, then choose
    # enough stubs at each vertex to complete its degree.
    T = match(63)[h]
    out = {}
    for a, b, c in product((0, 1), repeat=3):
        adj = [(0, 1)]*a + [(0, 2)]*b + [(1, 2)]*c
        if len(adj) == 3:
            continue
        choices = []
        for v in range(3):
            k = sum(v in e for e in adj)
            choices.append([[T[v]], [(x,) for x in T[v]], [()]][k])
        for use in product(*choices):
            pairs = []
            todo = set(range(3))
            while todo:
                comp = {todo.pop()}
                for _ in range(2):
                    for x, y in adj:
                        if x in comp or y in comp:
                            comp.update((x, y))
                todo -= comp
                p, q = [x for i in comp for x in use[i]]
                pairs.append((p, q))
            mask = sum(1 << x for p in use for x in p)
            assert mask not in out
            out[mask] = pairs
    assert len(out) == 25
    return out


def arrangements(word):
    # A central vertex with one green edge chosen has two possible ports.
    ix = [0]*3
    slots = []
    for symbol in word:
        ends = []
        for j in divmod(int(symbol, 16), 4):
            ends.append(1 << (ix[j] + 8*j))
            ix[j] += 1
        slots.append(ends)
    assert ix == [6, 8, 8]
    n = len(word)
    for g in range(1 << n):
        choices = []
        selected = []
        for i, (x, y) in enumerate(slots):
            left = g >> ((i-1) % n) & 1
            right = g >> i & 1
            if right:
                selected.append((i, (i+1) % n))
            choices.append(((x+y,), (x, y), (0,))[left+right])
        for values in product(*choices):
            m = sum(values)
            a, b, d = m & 255, m >> 8 & 255, m >> 16
            if all(x and x.bit_count() % 2 == 0 for x in (a, b, d)):
                yield selected, a, b, d


def forest(word, selected, pairs, b, d):
    # Trace between active ports, keeping parallel edges separate.
    n = len(word)
    pos = [[i for i, s in enumerate(word) for j in divmod(int(s, 16), 4) if j == t]
           for t in range(3)]
    adj = [[] for i in range(n+16)]
    for i, j in (selected + [(pos[0][p], pos[0][q]) for p, q in pairs]
                 + [(pos[1][i], n+i) for i in bits(b)] + [(pos[2][i], n+8+i) for i in bits(d)]):
        adj[i].append(j)
        adj[j].append(i)
    assert all(len(L) == 2 for L in adj[:n])
    F = []
    count = 0
    for x in range(n, n+16):
        if not adj[x]:
            continue
        y = adj[x].pop()
        adj[y].remove(x)
        while y < n:
            count += 1
            z = adj[y].pop()
            adj[z].remove(y)
            y = z
        F.append((x-n, y-n))
    if count == n:
        return tuple(F)


def tensor(b, d, F):
    L, R = greedy(b)[0], greedy(d)[0]
    good = [[j for j, Q in enumerate(R)
             if connected(F, P + tuple((8+x, 8+y) for x, y in Q))] for P in L]
    for U in duals(b):
        for V in duals(d):
            yield parity(parity(V[j] for j in J) << (57*k)
                         for a, J in zip(U, good) for k in bits(a))


def check(word, mask):
    live = {h: systems(h) for h in bits(mask)}
    rows = {h: {} for h in live}
    goal = {}
    for selected, a, b, d in arrangements(word):
        for h in list(live):
            if a not in live[h]:
                continue
            F = forest(word, selected, live[h][a], b, d)
            if not selected:
                assert F and (a, b, d) == (63, 255, 255)
                goal[h], = tensor(b, d, F)
            elif F:
                for v in tensor(b, d, F):
                    insert(rows[h], v)
            if h in goal:
                v = goal[h]
                while v:
                    j = (v & -v).bit_length()-1
                    if j not in rows[h]:
                        break
                    v ^= rows[h][j][0]
                goal[h] = v
                if not v:
                    del live[h]
        if not live:
            return
    raise AssertionError((word, list(live)))


def read_cases(stream):
    seen = set()
    count = 0
    for line in stream:
        word, m = line.split()
        mask = int(m)
        assert len(word) == 11 and set(word) <= set("01256a")
        assert word not in seen and 0 < mask < 32768
        seen.add(word)
        count += mask.bit_count()
        yield word, mask
    assert (len(seen), count) == (265, 670)


if __name__ == "__main__":
    for word, mask in read_cases(sys.stdin):
        check(word, mask)
    print("265 residual lists, 670 joint tests passed with raw coordinates")
