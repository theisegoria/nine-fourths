"""Exact tests for docs/TRIANGLE_PROJECTION_RANK.md."""
from collections import Counter
from itertools import combinations, product
from math import prod

from verify_triangle_neighborhoods import support, wired


def rank(matrix, prime):
    """Fraction-free elimination over the rationals (prime=0) or a prime field."""
    pivots = {}
    for row in matrix:
        while any(row):
            col = next(i for i, x in enumerate(row) if x)
            if col not in pivots:
                pivots[col] = row
                break
            pivot = pivots[col]
            row = [pivot[col]*x-row[col]*y for x, y in zip(row, pivot)]
            if prime:
                row = [x % prime for x in row]
    return len(pivots)


def check(lists):
    h = support(*lists)
    if any({t[i] for t in h} != labels for i, labels in enumerate(lists)):
        return 'inactive'
    a, b, c = map(sorted, lists)
    matrices = [[[int(-x-y in z) for y in cols] for x in rows]
                for rows, cols, z in ((a, b, c), (b, c, a), (c, a, b))]
    is_triangle = wired(h, lists)
    for prime in (0, 2, 3, 5):
        p, q, r = [rank(matrix, prime) for matrix in matrices]
        assert len(a) <= p*r and len(b) <= p*q and len(c) <= q*r
        assert ((p*q*r)**2 == len(a)*len(b)*len(c)) == is_triangle
        if len(a) == len(b) == len(c):
            assert ((p+q+r)**2 == 9*len(a)) == is_triangle
    return 'wired' if is_triangle else 'strict'


def endpoints():
    # Endpoint counts alone need not attain the actual matrix ranks.
    a = [-3, -2, 0, 1]
    b = c = [-2, -1, 1, 2]
    for rows, cols, z in ((a, b, c), (b, c, a), (c, a, b)):
        matrix = [[int(-x-y in z) for y in cols] for x in rows]
        for array in (matrix, list(zip(*matrix))):
            assert len({row.index(1) for row in array}) == 2
            assert len({row[::-1].index(1) for row in array}) == 2
    assert len(support(a, b, c)) == 9
    assert check(tuple(map(set, (a, b, c)))) == 'strict'


def field_example():
    a, b, c = [-2, -1, 0], [-2, 0, 1], [0, 1, 2]
    matrix = [[int(-x-y in b) for y in a] for x in c]
    assert matrix == [[0, 1, 1], [1, 1, 0], [1, 0, 1]]
    assert [rank(matrix, p) for p in (0, 2, 3, 5)] == [3, 2, 3, 3]
    assert check(tuple(map(set, (a, b, c)))) == 'strict'


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    sets = [set(s) for k in range(1, 6) for s in combinations(range(-2, 3), k)]
    counts = Counter(check(lists) for lists in product(sets, repeat=3))
    assert counts == {'inactive': 24450, 'wired': 235, 'strict': 5106}
    print("Rational, mod 2, 3 and 5 projection ranks:", dict(counts))
    for a, b, c in product(range(1, 5), repeat=3):
        u, v, w = range(a), range(0, a*b, a), range(0, a*b*c, a*b)
        lists = tuple({x-y for x in p for y in q} for p, q in ((u, v), (v, w), (w, u)))
        assert prod(map(len, lists)) == (a*b*c)**2
        assert check(lists) == 'wired'
    endpoints()
    field_example()
    print("64 rectangular radix examples, endpoint and field examples passed")
