"""Exact unindexed support checks for docs/TRIANGLE_NEIGHBORHOODS.md."""
from collections import Counter
from itertools import combinations, permutations, product
from math import prod


def support(a, b, c):
    return {(x, y, -x-y) for x in a for y in b if -x-y in c}


def projections(h, lists):
    """Number of different rows in each directed projection, empty rows included."""
    counts = {}
    for x, y in permutations(range(3), 2):
        rows = {a: set() for a in lists[x]}
        for t in h:
            rows[t[x]].add(t[y])
        counts[x, y] = len({frozenset(row) for row in rows.values()})
    return counts


def components(h, x, y):
    """Label the two sets by connected component in their bipartite projection."""
    graph = {}
    for t in h:
        u, v = (x, t[x]), (y, t[y])
        graph.setdefault(u, set()).add(v)
        graph.setdefault(v, set()).add(u)
    labels = {}
    for root in graph:
        if root in labels:
            continue
        pending = [root]
        while pending:
            node = pending.pop()
            if node not in labels:
                labels[node] = root
                pending.extend(graph[node])
    return {p: labels[x, p] for side, p in graph if side == x}, {
        p: labels[y, p] for side, p in graph if side == y
    }


def wired(h, lists):
    # The input is active. Compare with the entire support reconstructed
    # from component labels, independently of the row-count formula.
    aj, bj = components(h, 0, 1)
    bk, ck = components(h, 1, 2)
    ci, ai = components(h, 2, 0)
    a = {(ai[x], aj[x]): x for x in lists[0]}
    b = {(bj[x], bk[x]): x for x in lists[1]}
    c = {(ck[x], ci[x]): x for x in lists[2]}
    ii, jj, kk = set(ai.values()), set(bj.values()), set(ck.values())
    for mapping, source, left, right in zip((a, b, c), lists, (ii, jj, kk), (jj, kk, ii)):
        if len(mapping) != len(source) or len(mapping) != len(left)*len(right):
            return False
    if {(a[i, j], b[j, k], c[k, i]) for i, j, k in product(ii, jj, kk)} != h:
        return False

    i0, j0 = next(iter(ii)), next(iter(jj))
    u = {i: a[i, j0] for i in ii}
    v = {j: u[i0]-a[i0, j] for j in jj}
    w = {k: -b[j0, k] for k in kk}
    assert all(x == u[i]-v[j] for (i, j), x in a.items())
    assert all(x == v[j]-w[k] for (j, k), x in b.items())
    assert all(x == w[k]-u[i] for (k, i), x in c.items())
    return True


def check(lists):
    h = support(*lists)
    if any({t[r] for t in h} != source for r, source in enumerate(lists)):
        return 'inactive'
    rows = projections(h, lists)
    left, right = prod(rows.values()), prod(map(len, lists))
    assert left >= right
    assert (left == right) == wired(h, lists)
    if left == right:
        assert len(h)**2 == right
        return 'wired'
    return 'strict'


def radix(a, b, c):
    u = range(a)
    v = [a*j for j in range(b)]
    w = [a*b*k for k in range(c)]
    lists = tuple({x-y for x in p for y in q} for p, q in ((u, v), (v, w), (w, u)))
    assert tuple(map(len, lists)) == (a*b, b*c, c*a)
    assert check(lists) == 'wired'


def counterexamples():
    lists = (set(range(4)),)*3
    h = support(*lists)
    assert h == {(0, 0, 0)} and set(projections(h, lists).values()) == {2}
    cyclic = {(x, y, (-x-y) % 4) for x, y in product(range(4), repeat=2)}
    assert len(cyclic) == 16 and set(projections(cyclic, lists).values()) == {1}

    # Encode (s,t) by s+64t. First-coordinate triple sums are in [-11,11],
    # so this introduces no extra zero sums, and the lists stay injective.
    q, r = range(6), (0, 3, 6)
    a = {-j-64*i for i, j in product(q, q)}
    b = {j+x+64*y for j, x, y in product(q, r, r)}
    c = {-x+64*(i-y) for i, x, y in product(q, r, r)}
    assert len(a) == len(b) == len(c) == 36
    h = support(a, b, c)
    assert len(h) == 324 and check((a, b, c)) == 'strict'
    assert projections(h, (a, b, c)) == {
        (0, 1): 6, (0, 2): 6, (1, 0): 9, (1, 2): 12, (2, 0): 9, (2, 1): 12
    }


if __name__ == '__main__':
    subsets = [set(s) for k in range(1, 6) for s in combinations(range(-2, 3), k)]
    counts = Counter(check(lists) for lists in product(subsets, repeat=3))
    print("All 31^3 integer list triples:", dict(counts))
    for sizes in product(range(1, 6), repeat=3):
        radix(*sizes)
    counterexamples()
    print("125 rectangular radix examples and three counterexamples passed")
