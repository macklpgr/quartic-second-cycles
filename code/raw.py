"""Rebuild the four-run equations on 840 individual split counts.

This file does not import the table generator. It uses full connectivity
matrices, imposes their row/column dependencies, then adds closure parities.
The final comparison is between spaces, independent of pivot choices.
"""
import itertools as it
from functools import cache, reduce
from operator import xor
import re
import sys


def bits(mask):
    while mask:
        j = (mask & -mask).bit_length() - 1
        yield j
        mask -= 1 << j


def parity(xs):
    return reduce(xor, xs, 0)


@cache
def match(mask):
    if not mask:
        return ((),)
    # Insert the highest label, then sort all matchings lexicographically.
    b = mask.bit_length() - 1
    return tuple(sorted(tuple(sorted(P + ((a, b),)))
                        for a in bits(mask ^ (1 << b))
                        for P in match(mask ^ (1 << a) ^ (1 << b))))


def connected(P, Q):
    if not P:
        return True
    seen = {P[0][0]}
    for _ in range(len(P)):
        for a, b in P + Q:
            if a in seen or b in seen:
                seen.update((a, b))
    return len(seen) == 2 * len(P)


# Use the same mathematical basis order as the file format, constructing
# each matching from the last end by successive binary choices.
@cache
def basis(mask):
    labels = tuple(bits(mask))
    if not labels:
        return ((),)
    result = []
    for opts in it.product((0, 1), repeat=len(labels)//2 - 1):
        free = list(labels)
        pairs = []
        for choice in reversed(opts):
            end = free.pop()
            pairs.append((free.pop(-1-choice), end))
        result.append(tuple(sorted(pairs + [tuple(free)])))
    return tuple(result)


def insert(rows, v, history=0):
    while v:
        j = (v & -v).bit_length() - 1
        if j not in rows:
            rows[j] = v, history
            return None
        r, h = rows[j]
        v ^= r
        history ^= h
    return history


def rank(data):
    rows = {}
    for v in data:
        insert(rows, v)
    return len(rows)


@cache
def dependencies(mask):
    M = match(mask)
    rows = {}
    deps = []
    for i, x in enumerate(M):
        v = sum(1 << j for j, y in enumerate(M) if connected(x, y))
        h = insert(rows, v, 1 << i)
        if h is not None:
            deps.append(tuple(M[j] for j in bits(h)))
    assert len(rows) == len(basis(mask))
    return deps


def split(U, V):
    return tuple(sorted((U, V)))


def derive():
    # Unordered splits. Keep the first link on the first side.
    groups = {}
    idx = {}
    for M in match(255):
        groups[M] = []
        for m in range(1, 16, 2):
            U = tuple(M[i] for i in bits(m))
            V = tuple(e for e in M if e not in U)
            key = split(U, V)
            assert key not in idx
            idx[key] = len(idx)
            groups[M].append(key)
    assert len(idx) == 840
    eq = {}
    for mask in range(256):
        if mask.bit_count() % 2:
            continue
        for dep in dependencies(mask):
            for V in match(mask ^ 255):
                insert(eq, parity(1 << idx[split(U, V)] for U in dep))
    assert len(eq) == 580
    for M, keys in groups.items():
        insert(eq, parity(1 << idx[k] for k in keys))
        for a, b in it.combinations(M, 2):
            insert(eq, parity(1 << idx[k] for k in keys if (a in k[0]) == (b in k[0])))
    assert len(eq) == 783
    values = {}
    dim = 0
    for j in reversed(range(840)):
        if j in eq:
            values[j] = parity(values[i] for i in bits(eq[j][0] ^ (1 << j)))
        else:
            values[j] = 1 << dim
            dim += 1
    assert dim == 57
    assert all(parity(values[i] for i in bits(v)) == 0 for v, _ in eq.values())
    return {k: values[j] for k, j in idx.items()}


def compare(table, data):
    lines = table.splitlines()
    assert lines[0] == "static const uint64_t rel[763][4]={" and lines[-1] == "};"
    assert len(lines) == 765
    raw, supplied = [], []
    masks = sorted((m for m in range(1, 256) if m.bit_count() % 2 == 0),
                   key=lambda m: (m.bit_count(), m))
    t = 0
    for m in masks:
        for U in match(m):
            t += 1
            ref = [data[split(U, V)] for V in basis(m ^ 255)]
            form = [int(x, 16) for x in re.findall(r'(0x[0-9a-f]+)ULL', lines[t])]
            assert lines[t] == "{" + ",".join(hex(z)+"ULL" for z in form) + "},"
            assert len(form) == len(ref) and all(v < 1 << 57 for v in form)
            raw.extend(ref)
            supplied.extend(form)
    assert t == 763
    # Equal column spaces iff both ranks and the concatenated rank coincide.
    assert rank(raw) == rank(supplied) == rank(x | (y << 57) for x, y in zip(raw, supplied)) == 57
    return len(raw)


if __name__ == "__main__":
    with open(sys.argv[1], encoding="ascii") as f:
        text = f.read()
    count = compare(text, derive())
    print("Raw split variables 840, after connectivity 260, after parity 57")
    print(f"Common evaluation space on {count} entries in 763 table rows, rank 57")
