"""Exact checks for docs/TRIANGLE_ENTRY_TESTS.md. Standard library only."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import prod


def rows(indices):
    """Matched products as signed sums of anchor exponents."""
    frame = [p for p in indices if 0 in p]
    result = {}
    for i, j, k in indices:
        row = Counter([(i, j, 0), (0, j, k), (i, 0, k), (0, 0, 0)])
        row.subtract([(i, 0, 0), (0, j, 0), (0, 0, k)])
        result[i, j, k] = [row[p] for p in frame]
    return frame, result


def difference(p, q, sizes):
    # A(i,j) B(j',k) C(k',i') with p=(i,j,k) and q=(i',j',k').
    i, j, k = p
    ii, jj, kk = q
    return tuple((r == left) - (r == right)
                 for s, left, right in zip(sizes, (i, jj, kk), (ii, j, k))
                 for r in range(s))


def orientation(d):
    return min(d, tuple(-v for v in d))


def rectangle(sizes):
    indices = list(product(*(range(s) for s in sizes)))
    frame, exponents = rows(indices)
    assert len(frame) == prod(sizes) - prod(s-1 for s in sizes)
    for p in frame:
        assert exponents[p] == [int(p == q) for q in frame]

    def edges(i, j, k):
        return [('A', i, j), ('B', j, k), ('C', k, i)]

    for p in indices:
        expanded = Counter()
        for f, power in zip(frame, exponents[p]):
            for edge in edges(*f):
                expanded[edge] += power
        assert expanded == Counter(edges(*p))

    counts = Counter(difference(p, q, sizes) for p in indices for q in indices)
    assert counts.pop((0,)*sum(sizes)) == len(indices)
    classes = {orientation(d) for d in counts}
    assert 2*len(classes) == len(counts) == prod(1+s*(s-1) for s in sizes)-1
    assert all(counts[d] == counts[tuple(-x for x in d)] for d in classes)
    return classes


def determinant(matrix):
    """Integer row elimination with exact divisions (Bareiss)."""
    a = [row[:] for row in matrix]
    sign = previous = 1
    for j in range(len(a)-1):
        pivot = next((i for i in range(j, len(a)) if a[i][j]), None)
        if pivot is None:
            return 0
        if pivot != j:
            a[pivot], a[j] = a[j], a[pivot]
            sign *= -1
        for i in range(j+1, len(a)):
            for k in range(j+1, len(a)):
                a[i][k], rem = divmod(a[j][j]*a[i][k]-a[i][j]*a[j][k], previous)
                assert rem == 0
        previous = a[j][j]
    return sign*a[-1][-1]


def index_two():
    triples = list(product(range(3), repeat=3))
    frame, exponents = rows(triples)
    negative = {(0, 0, 2), (0, 2, 0), (1, 0, 0), (2, 0, 1), (2, 1, 0)}
    missed = negative | {(1, 1, 1), (1, 2, 2), (0, 1, 1)}
    tested = [exponents[p] for p in triples if p not in missed]
    assert len(tested) == len(frame) == 19 and abs(determinant(tested)) == 2

    def sign(i, j, k):
        assert 0 in (i, j, k)
        return -1 if (i, j, k) in negative else 1

    failures = set()
    for i, j, k in triples:
        a = sign(i, j, 0)
        b = sign(0, j, k)*sign(0, j, 0)
        c = sign(i, 0, k)*sign(0, 0, 0)*sign(i, 0, 0)*sign(0, 0, k)
        if a*b*c == -1:
            failures.add((i, j, k))
    assert failures == missed - {(0, 1, 1)}


def ternary_witnesses(classes):
    # Recover each mean directly as exponents modulo three. Equal counts
    # of all three roots give zero. All mass at exponent zero gives one.
    assignments = list(product(range(3), repeat=6))
    pairs = list(product(range(2), repeat=2))
    for d in classes:
        plane = [x for x in assignments if sum(u*v for u, v in zip(d, x)) % 3 == 0]
        assert len(plane) == 243
        for (i, j), (jj, k), (kk, ii) in product(pairs, repeat=3):
            hist = [0, 0, 0]
            for x in plane:
                a = x[i]-x[2+j]
                b = x[2+jj]-x[4+k]
                c = x[4+kk]-x[ii]
                hist[(a+b+c) % 3] += 1
            p, q = (i, j, k), (ii, jj, kk)
            hidden = orientation(difference(p, q, (2, 2, 2))) == d
            assert hist == ([243, 0, 0] if p == q or hidden else [81, 81, 81])


def budgets(classes):
    size = len(classes)
    for m in range(size+1):
        misses = Counter()
        total = 0
        for schedule in combinations(classes, m):
            misses.update(classes.difference(schedule))
            total += 1
        q = Fraction(size-m, 2*size-m)
        for d in classes:
            assert (1-q)*Fraction(misses[d], total) == q


if __name__ == '__main__':
    for shape in product(range(1, 5), repeat=3):
        rectangle(shape)
    print("64 rectangular frame expansions and difference counts passed")
    index_two()
    print("Size-three determinant 2 and seven hidden sign failures passed")
    directions = rectangle((2, 2, 2))
    assert len(directions) == 13
    ternary_witnesses(directions)
    budgets(directions)
    print("13 ternary witness laws, 832 entry means and 14 budgets passed")
