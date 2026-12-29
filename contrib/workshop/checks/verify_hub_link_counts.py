# SPDX-License-Identifier: Apache-2.0
"""Finite rational checks for docs/HUB_LINK_COUNTS.md. Standard library only."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial, prod

if not __debug__:
    raise SystemExit("Assertions are required. Rerun without -O.")


def moment(edges, degree):
    """Balance directed monomials of z*Az. edges lists A_ij once for i<j."""
    n = max(j for i, j in edges)+1
    terms = {(0,)*n: 1}
    for _ in range(degree):
        new = defaultdict(int)
        for powers, value in terms.items():
            for (i, j), weight in edges.items():
                for a, b in ((i, j), (j, i)):
                    exponents = list(powers)
                    exponents[a] -= 1
                    exponents[b] += 1
                    new[tuple(exponents)] += value*weight
        terms = new
    return terms.get((0,)*n, 0)


def swap_check(edges, v):
    """Exact angular versus circular Gaussian moments at a single vertex."""
    n = max(j for i, j in edges)+1
    weights = [w for e, w in edges.items() if v in e]
    d = sum(w*w for w in weights)
    terms = {((0,)*n, 0): 1}
    for power in range(1, 5):
        new = defaultdict(int)
        for (degrees, incoming), value in terms.items():
            for (i, j), w in edges.items():
                for a, b in ((i, j), (j, i)):
                    nex = list(degrees)
                    nex[a] -= 1
                    nex[b] += 1
                    new[tuple(nex), incoming+(v == b)] += value*w
        terms = new
        angular = normal = 0
        for (exponents, count), coeff in terms.items():
            if not any(exponents):
                angular += coeff
                normal += coeff*factorial(count)
        if power < 4:
            assert angular == normal
        else:
            gain = 6*(2*d*d-sum(w**4 for w in weights))
            assert normal-angular == gain <= 12*d*d


def cosine(j):
    return Q(comb(j, j//2), 2**j) if j % 2 == 0 else Q(0)


def normal(j):
    return prod(range(1, j, 2)) if j % 2 == 0 else 0


def convolve(left, right):
    return [sum(comb(k, i)*left[i]*right[k-i] for i in range(k+1))
            for k in range(len(left))]


def mixed_moments():
    # V = (1+cos β)/2 has the same moments as cos²(β).
    for i in range(9):
        assert cosine(2*i) == sum(comb(i, j)*cosine(j) for j in range(i+1))/2**i
    orders = range(7)
    strong = [cosine(j) for j in orders]
    target = [normal(j)*cosine(j) for j in orders]
    limit = convolve(strong, target)
    assert limit == [1, 0, 1, 0, 3, 0, Q(65, 4)]
    for m in range(1, 7):
        # A_ij = 1/sqrt(8m) for the leaves, normalized afterwards.
        edges = {(i, j): 1 for i in (0, 1) for j in range(2, 2+m)}
        leaf = [Q(moment(edges, j), (8*m)**(j//2)) if j % 2 == 0 else 0
                for j in orders]
        # Given the hub phases, the leaf part is a scaled sum of iid
        # cosines. Check that second computation against balanced graphs.
        sums = [Q(j == 0) for j in orders]
        for _ in range(m):
            sums = convolve(strong, sums)
        assert leaf == [sums[j]*Q(2, m)**(j//2)*cosine(j) for j in orders]
        answer = convolve(strong, leaf)
        assert answer[2] == 1 and answer[4] == 3-Q(9, 16*m)
        assert answer[6] == Q(65, 4)-Q(45, 4*m)+Q(25, 8*m*m)


def geometry():
    for r in (Q(i, 8) for i in range(-8, 9)):
        for m in (1, 2, 9):
            positive, negative = (1+r)/(4*m), (1-r)/(4*m)
            assert min(positive, negative) >= 0
            assert 2*m*(positive+negative) == 1
            assert 2*m*(positive-negative) == r
    count = 0
    grid = [Q(i, 4) for i in range(-4, 5)]
    for u, v, s in product(grid, grid, grid[1:-1]):
        # For sqrt(q) = sqrt((1+su)(1+sv)), verify the numerator
        # 4 q^(3/2) (sqrt(q))'' exactly, including u or v equal to zero.
        q = (1+s*u)*(1+s*v)
        slope, second = u+v+2*s*u*v, 2*u*v
        assert 2*q*second-slope**2 == -(u-v)**2
        assert 0 < q*(1-s*u)*(1-s*v) <= 1
        count += 1
    # f(s) = 1 - s²/8 + ... from the binomial coefficient times E cos².
    quadratic = 2*Q(1, 2)*Q(-1, 2)*cosine(2)/2
    assert quadratic == -Q(1, 8)
    for l, u in combinations(grid, 2):
        midpoint = (l+u)/2
        gap = quadratic*(midpoint**2-(l**2+u**2)/2)
        assert gap/2 == (u-l)**2/64
    return count


if __name__ == "__main__":
    pairs = list(combinations(range(4), 2))
    count = 0
    for gains in product((-1, 0, 1), repeat=len(pairs)):
        edges = {e: w for e, w in zip(pairs, gains) if w}
        if edges:
            swap_check(edges, 0)
            count += 1
    print("Exact single-vertex swaps through fourth order:", count)
    mixed_moments()
    print("Two-hub balance for m=1,…,6 and limiting moments through order six passed")
    print("Affine curvature tests:", geometry())
