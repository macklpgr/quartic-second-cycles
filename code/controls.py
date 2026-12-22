"""Adverse examples and checks that damaged proof inputs are detected."""
from pathlib import Path
import re
import sys
from raw import match, connected, compare, derive
from replay import read_cases
from verify_forms import trace, expression
from verify_multiplicity import inspect


def reject(fn, *args):
    try:
        fn(*args)
    except AssertionError:
        return
    raise RuntimeError("Damaged input accepted")


def ports(source):
    values = [int(x) for x in re.findall(r"^\s*\| \d+ => (\d+)$", source, re.M)]
    edges = [(i,j) for i in range(6) for j in range(i+1,6)]
    M = match(63)
    assert len(M) == 15
    assert values == [sum(1 << edges.index(e) for e in P) for P in M]
    for i, x in enumerate(values):
        for j, y in enumerate(values):
            assert (x & y == 0) == connected(M[i], M[j])


def run(table):
    root = Path(__file__).resolve().parents[1]
    lean = (root/'proofs/Ports.lean').read_text(encoding='utf-8')
    ports(lean)
    reject(ports, lean.replace('16897', '16896', 1))
    data = derive()
    compare(table, data)
    wrong = re.sub(r"0x[0-9a-f]+ULL", lambda m: hex(int(m.group()[:-3],16)^1)+"ULL", table, count=1)
    reject(compare, wrong, data)
    reject(compare, table.partition('\n')[2], data)
    cases = (root/'checks/residual.txt').read_text(encoding='ascii').splitlines()
    assert len(list(read_cases(cases))) == 265
    reject(list, read_cases(cases[:-1]))
    reject(list, read_cases(cases[:-1]+cases[:1]))
    reject(list, read_cases([cases[0].split()[0]+" 32768"]+cases[1:]))
    # Three preserving switches distinguish the two opposite cyclic orders.
    P = ((1,0),)*3
    labels = (0,)*3
    assert trace(labels, ((0,1,2),), P) == 1
    assert trace(labels, ((0,2,1),), P) == 0
    # Setting Ω(H,A) to zero here would lose the whole term.
    marks = [(0,1,0), (0,1,0), (1,1,0)]
    assert expression((0,0), ((0,1),), marks, {0:(0,1,0)}) == 1
    # First red edge 12 in the labelled five-vertex sharp example.
    witness = {}
    inspect(((0,2),(1,3,4)), witness)
    assert sum(witness[0]) == 6 and witness[0][1] > 0
    print("Six-port encoding and sharp six-tour example checked")
    print("Rejected a changed port mask, changed and truncated tables, and three invalid residual lists")
    print("Opposite cyclic orders distinguished and a nonzero repeated-slot correction detected")


if __name__ == "__main__":
    run(Path(sys.argv[1]).read_text(encoding='ascii'))
