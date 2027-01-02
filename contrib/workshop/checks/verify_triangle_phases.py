#!/usr/bin/env python3
"""Exact checks for Unification.TrianglePhases. Run with Python 3.10+."""

from itertools import product


def rank(rows):
    """Rank over the two-element field via XOR elimination on integer masks."""
    pivots = {}
    for row in rows:
        while row:
            key = row.bit_length()
            if key not in pivots:
                pivots[key] = row
                break
            row ^= pivots[key]
    return len(pivots)


def incidence(n):
    # A bit records whether the corresponding edge has phase -1.
    def mask(i, j, k):
        return (1 << (n * i + j) | 1 << (n * n + n * j + k)
                | 1 << (2 * n * n + n * k + i))

    return {p: mask(*p) for p in product(range(n), repeat=3)}


def test_frames():
    for n in range(1, 11):
        rows = incidence(n)
        target = n**3 - (n - 1)**3
        assert rank(rows.values()) == target
        for anchor in range(n):
            frame = [row for p, row in rows.items() if anchor in p]
            assert rank(frame) == len(frame) == target

    # For size two, enumerate all edge assignments and all possible test sets.
    rows = list(incidence(2).values())
    failed = set()
    for a in range(1 << 12):
        bits = sum(((a & row).bit_count() % 2) << i for i, row in enumerate(rows))
        failed.add(bits)
    assert len(failed) == 128
    sufficient = [s for s in range(256) if all(s & f for f in failed if f)]
    assert len(sufficient) == 9
    assert min(s.bit_count() for s in sufficient) == 7
    print("All 55 anchored frames at sizes 1–10 passed")
    print("Size 2: 4096 sign arrays, 256 test sets, 9 sufficient, minimum 7")


def test_observations(n, weights, expected, modulus):
    # Use cyclic characters and all points of a finite group. Work only with
    # integer exponents. A full period sums to zero unless the exponent is zero.
    labels = range(n)
    triples = list(product(labels, repeat=3))
    totals = [sum(i * w for i, w in zip(p, weights)) % modulus for p in triples]
    assert len(set(totals)) == expected
    for w in weights:
        assert len({i * w % modulus for i in labels}) == n

    def edges(a, b):
        return {(i, j): (a * i - b * j) % modulus for i, j in product(labels, repeat=2)}

    u, v, w = weights
    a, b, c = edges(u, v), edges(v, w), edges(w, u)
    for o in labels:
        # Recover factors directly from entries of the arrays. A single
        # additive shift aligns the recovered phases with the originals.
        r = [-c[o, i] % modulus for i in labels]
        s = [b[j, o] for j in labels]
        t = [(c[k, o] + r[o]) % modulus for k in labels]
        for i in labels:
            assert len({(r[i]-u*i) % modulus, (s[i]-v*i) % modulus,
                        (t[i]-w*i) % modulus, (-w*o) % modulus}) == 1

    unwanted = 0
    for (i, y), (j, z), (k, x) in product(a, b, c):
        freq = a[i, y] + b[j, z] + c[k, x]
        matched = i == x and j == y and k == z
        survives = freq % modulus == 0
        assert survives or not matched
        unwanted += survives and not matched
    assert (unwanted == 0) == (expected == n**3)
    return unwanted


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so all assertions execute")
    test_frames()
    for size in range(2, 7):
        # Distinct products give the triangle with no independent base spaces.
        test_observations(size, (size**2, size, 1), size**3, size**3)
        # Sharing the first two families preserves individual orthogonality.
        # Swapping the first two labels preserves the joint product.
        count = test_observations(size, (size, size, 1), (2*size-1)*size, size**3)
        print(f"Size {size}: radix exact, shared families have {count} extra entries")
