"""Exact regressions for docs/TRIANGLE_NEAR_EQUALITY.md."""
from itertools import product

from verify_triangle_neighborhoods import projections, support


def complete(n, source, partial):
    """Keep one occurrence per available value, then extend to a bijection."""
    grid = list(product(range(n), repeat=2))
    out = {}
    available = set(source)
    for ij in grid:
        if partial.get(ij) in available:
            out[ij] = partial[ij]
            available.remove(out[ij])
    for ij, x in zip([ij for ij in grid if ij not in out], sorted(available)):
        out[ij] = x
    assert set(out.values()) == set(source) and len(out) == n*n
    return out


def reconstruct(n, lists):
    h = support(*lists)
    assert all({p[j] for p in h} == labels and len(labels) == n*n
               for j, labels in enumerate(lists))
    excess = sum(projections(h, lists).values())-6*n
    surplus = max(0, len(h)-n**3)
    assert excess >= 0

    # Use the component at a C-neighborhood type meeting the most B types.
    a_to_b = {a: set() for a in lists[0]}
    a_to_c = {a: set() for a in lists[0]}
    for a, b, c in h:
        a_to_b[a].add(b)
        a_to_c[a].add(c)
    edges = {(frozenset(a_to_c[a]), frozenset(a_to_b[a])): a for a in lists[0]}
    assert len(edges) == n*n
    initial = max({i for i, _ in edges}, key=lambda x: (sum(i == x for i, _ in edges), min(x)))
    left, right = {initial}, set()
    while True:
        right = {j for i, j in edges if i in left}
        expanded = {i for i, j in edges if j in right}
        if expanded == left:
            break
        left = expanded
    ii, jj = sorted(left, key=max), sorted(right, key=min)
    p = jj[0]
    u = [-max(i)-min(p) for i in ii]
    v = [min(j)-min(p) for j in jj]
    w = sorted(-x for x in p)
    omega = {(i, j): edges[x, y] for i, x in enumerate(ii)
             for j, y in enumerate(jj) if (x, y) in edges}
    b_map = {(j, k): y-z for j, y in enumerate(v) for k, z in enumerate(w)}
    c_map = {(k, i): z-x for k, z in enumerate(w) for i, x in enumerate(u)}
    assert all(a == u[i]-v[j] for (i, j), a in omega.items())
    assert all({b_map[j, k] for k in range(len(w))} == row for j, row in enumerate(jj))
    assert all({c_map[k, i] for k in range(len(w))} == row for i, row in enumerate(ii))

    a, b, c = [complete(n, source, partial)
               for source, partial in zip(lists, (omega, b_map, c_map))]
    target = {(a[i, j], b[j, k], c[k, i]) for i, j, k in product(range(n), repeat=3)}
    edits = len(h ^ target)
    assert len(target) == n**3 and len(h) >= n**3-13*excess*n*n
    assert surplus <= edits <= 118*excess*n*n+13*surplus
    return excess, len(h), edits


def block(n, tag):
    u, v, w = range(n), range(0, n*n, n), range(0, n**3, n*n)
    return tuple({x-y+delta for x in p for y in q}
                 for p, q, delta in ((u, v, tag), (v, w, tag), (w, u, -2*tag)))


def examples():
    for n in range(1, 9):
        assert reconstruct(n, block(n, 0)) == (0, n**3, 0)
    # Triple sums of untagged frequencies have magnitude below 3*n^3.
    for s, t, n in [(4, 3, 5), (12, 5, 13), (15, 8, 17)]:
        lists = tuple(x | y for x, y in zip(block(s, 0), block(t, 4*n**3)))
        e, size, edits = reconstruct(n, lists)
        assert e == 6*(s+t-n) and size == s**3+t**3
        assert n**3-s**3-t**3 <= edits <= n**3-s**3+t**3
    for n in range(2, 6):
        # Intervals produce surplus support.
        ints = set(range(-n*n//2, -n*n//2+n*n))
        e, size, _ = reconstruct(n, (ints,)*3)
        assert size > n**3 and e > 0


def large_parameters():
    for m in (1200, 2400, 5000, 10000, 100000):
        s, t, n = m*m-1, 2*m, m*m+1
        e = 6*(s+t-n)
        assert s*s+t*t == n*n and 0 < 100*e <= n
        low, high = n**3-s**3-t**3, n**3-s**3+t**3
        assert 5*m**4 <= low <= high <= 7*m**4
        assert high <= 118*e*n*n and low <= 13*e*n*n


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    examples()
    large_parameters()
    print('8 radix, 3 disjoint and 4 surplus reconstructions passed')
    print('5 large disjoint-family arithmetic bounds passed')
