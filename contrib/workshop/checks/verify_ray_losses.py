"""Exact certificates for the missing-ray section of NULL_WASTE.md."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod


def dot(u, v):
    return sum(a*b for a, b in zip(u, v, strict=True))


def determinant(rows):
    if not rows:
        return 1
    return sum((-1)**j*x*determinant([r[:j]+r[j+1:] for r in rows[1:]])
               for j, x in enumerate(rows[0]))


def solve(rows, rhs):
    # Cramer's rule on integer rows. Singular choices give no vertex.
    den = determinant(rows)
    if not den:
        return None
    return tuple(Q(determinant([r[:j]+(x,)+r[j+1:]
                                for r, x in zip(rows, rhs, strict=True)]), den)
                 for j in range(4))


def compare(a, b, p, q):
    """Sign of a+sqrt(b)-p-sqrt(q) for nonnegative rational inputs."""
    if a > p:
        return -compare(p, q, a, b)
    gap = p-a
    delta = b-q-gap**2
    if delta < 0:
        return -1
    diff = delta**2-4*gap**2*q
    return (diff > 0)-(diff < 0)


def check_cube():
    # Spatial coordinates stored in units of 1/sqrt(3).
    cube = list(product((-1, 1), repeat=3))
    rows = [(1, *s) for s in cube]
    vertices = {}
    for active in combinations(range(8), 4):
        basis = [rows[i] for i in active]
        if determinant(basis):
            vertices[active] = {solve(basis, signs) for signs in product((-1, 1), repeat=4)}
    counts = Counter()
    for size in range(9):
        for kept in combinations(range(8), size):
            points = {v for active, vs in vertices.items() if set(active) <= set(kept)
                      for v in vs if all(abs(dot(rows[i], v)) <= 1 for i in kept)}
            lost = 8-size
            assert bool(points) == any(set(active) <= set(kept) for active in vertices)
            if not points:
                assert lost >= 4
                counts[lost, "unbounded"] += 1
                continue
            # Compare a+sqrt(b) to p+sqrt(q) without rounding.
            # If a<=p, move p-a to the right before squaring.
            # If a>p, exchange sides and reverse the comparison.
            values = {(abs(v[0]), 3*dot(v[1:], v[1:])) for v in points}
            top = next((p, q) for p, q in values
                       if all(compare(a, b, p, q) <= 0 for a, b in values))
            matches = [name for name, (p, q) in
                       {"3": (0, 3), "4": (2, 0), "9": (3, 0), "25": (5, 0),
                        "19+6sqrt(2)": (1, 18), "7+2sqrt(6)": (1, 6)}.items()
                       if compare(*top, p, q) == 0]
            assert len(matches) == 1, top
            counts[lost, matches[0]] += 1
    return counts


def check_curve():
    for ts in combinations(range(1, 13), 4):
        rows = [(1+t*t+t**4, 2*t, 2*t*t, 1-t*t-t**4) for t in ts]
        assert all(dot(r[1:], r[1:]) == r[0]**2 for r in rows)
        assert determinant(rows) == -8*sum(ts)*prod(y-x for x, y in combinations(ts, 2))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check_curve()
    counts = check_cube()
    expected = [
        {"3": 1},
        {"4": 8},
        {"4": 12, "9": 4, "7+2sqrt(6)": 12},
        {"4": 8, "7+2sqrt(6)": 48},
        {"4": 2, "7+2sqrt(6)": 24, "25": 8, "19+6sqrt(2)": 24, "unbounded": 12},
        {"unbounded": 56}, {"unbounded": 28}, {"unbounded": 8}, {"unbounded": 1},
    ]
    assert counts == {(i, k): n for i, row in enumerate(expected) for k, n in row.items()}
    print("All 256 cube subsets and 495 curve determinants passed")
