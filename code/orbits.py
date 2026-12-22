"""Count centre lists a second way by Burnside's lemma, without the C++ generator.

For a nonidentity permutation of the positions there are at most six
position orbits. Assign a symbol pair to the first member of each orbit
and propagate it. For identity positions use a transfer recurrence.
"""
from functools import lru_cache
from itertools import combinations_with_replacement, permutations


def count(n, leaves):
    quota = tuple(k*2 for k in leaves) + (2*(n-sum(leaves)),)
    letters = [x for x, k in enumerate(quota) if k]
    alpha = list(combinations_with_replacement(letters, 2))
    if quota[3] == 2:
        alpha.remove((3, 3))
    w = {a: tuple(a.count(i) for i in range(4)) for a in alpha}
    block = {a for a in alpha if a[0] == a[1] and a[0] < 3 and quota[a[0]] == 6}

    def ok(a, b):
        return not (a == b and a in block or quota[3] == 2 and 3 in a and 3 in b)

    def fixed(p, sign, start):
        action = {a: tuple(sorted(p[i] for i in a)) for a in alpha}
        if sign == 1 and start == 0:
            allowed = [a for a in alpha if a == action[a]]

            @lru_cache(None)
            def step(q, first, prev):
                if not any(q):
                    return int(ok(prev, first))
                total = 0
                for a in allowed:
                    if ok(a, prev):
                        rem = tuple(i-j for i, j in zip(q, w[a]))
                        if min(rem) >= 0:
                            total += step(rem, first, a)
                return total

            result = sum(step(tuple(i-j for i, j in zip(quota, w[a])), a, a)
                         for a in allowed)
            step.cache_clear()
            return result

        cycles = []
        unassigned = set(range(n))
        while unassigned:
            v = min(unassigned)
            orbit = []
            while v in unassigned:
                unassigned.remove(v)
                orbit.append(v)
                v = (sign*v + start) % n
            choices = []
            for a in alpha:
                b = a
                label = []
                for _ in orbit:
                    label.append(b)
                    b = action[b]
                if a == b:
                    cnt = tuple(sum(col) for col in zip(*(w[c] for c in label)))
                    choices.append((tuple(zip(orbit, label)), cnt))
            cycles.append(choices)
        # No identity positions here. Put larger orbits first.
        cycles.sort(key=lambda L: -len(L[0][0]) if L else 0)
        word = [None]*n

        def assign(i, q):
            if i == len(cycles):
                return int(all(ok(a, word[j-1]) for j, a in enumerate(word)))
            total = 0
            for entries, cnt in cycles[i]:
                rem = tuple(a-b for a, b in zip(q, cnt))
                if min(rem) < 0:
                    continue
                for u, v in entries:
                    word[u] = v
                total += assign(i+1, rem)
            return total
        return assign(0, quota)

    total = size = 0
    for perm in permutations(range(3)):
        if any(leaves[i] != leaves[j] for i, j in enumerate(perm)):
            continue
        # Rotations are conjugate to their inverse. Reflections have one
        # class for odd n, two (through a vertex or an edge) for even n.
        p = perm + (3,)
        total += sum((1 if 2*k % n == 0 else 2)*fixed(p, 1, k) for k in range(n//2+1))
        d = 2 if n % 2 == 0 else 1
        total += (n//d)*sum(fixed(p, -1, k) for k in range(d))
        size += 2*n
    assert total % size == 0
    return total // size


if __name__ == '__main__':
    expected = iter([2399, 124168, 34642, 3476865, 2221250, 123864, 192704])
    for n in range(9, 12):
        for runs in ((3,3,3), (3,3,4), (3,3,5), (3,4,4)):
            if sum(runs) <= n:
                c = count(n, runs)
                print("Burnside", n, runs, c)
                assert c == next(expected)
