# SPDX-License-Identifier: MIT
"""Exact finite tests for docs/HELICAL_WAVES.md. Standard library only."""
from collections import Counter
from functools import cache
from itertools import product
from math import gcd, isqrt

if not __debug__:
    raise SystemExit("Run without -O to keep certificate checks enabled.")


def dot(u, v):
    return sum(x*y for x, y in zip(u, v))


def cross(u, v):
    return tuple(u[i]*v[j] - u[j]*v[i] for i, j in ((1, 2), (2, 0), (0, 1)))


def norm(u):
    return dot(u, u)


def add(u, v):
    return tuple(x+y for x, y in zip(u, v))


def times(a, u):
    return tuple(a*x for x in u)


def sub(u, v):
    return add(u, times(-1, v))


def cube(radius):
    return product(range(-radius, radius+1), repeat=3)


@cache
def radical(s):
    # Return a,d with sqrt(s) = a*sqrt(d) and d squarefree.
    assert s > 0
    for a in range(isqrt(s), 0, -1):
        if s % (a*a) == 0:
            return a, s // (a*a)
    raise AssertionError


def parts(p, q, c, sign_p, sign_q):
    """Unsimplified flux paired against c, split by radicals and powers of i.

    c=(u,v) denotes the complex transverse vector u + i v.
    Inputs are N×p + i α N and N×q + i β N, using N=p×q without normalization.
    """
    h = add(p, q)
    N = cross(p, q)
    assert norm(N) and not any(dot(h, t) for t in c)
    A, B = cross(N, p), cross(N, q)
    assert dot(p, A) == dot(q, B) == 0
    assert cross(p, A) == times(norm(p), N)
    assert cross(q, B) == times(norm(q), N)
    # k_i(a_i b_j + a_j b_i) before pressure projection.
    direct = Counter()
    reduced = Counter()
    for parity, z in enumerate(c):
        a, d = radical(norm(p))
        b, e = radical(norm(q))
        # Store real and imaginary coefficients on each squarefree radical.
        def accumulate(out, phase, rad, value):
            out[phase % 2, rad] += value if phase < 2 else -value

        for i, j in product(range(3), repeat=2):
            u = norm(h)*h[i]*z[j]
            accumulate(direct, parity, 1, u*(A[i]*B[j]+A[j]*B[i]))
            accumulate(direct, parity+1, d, u*a*sign_p*(N[i]*B[j]+N[j]*B[i]))
            accumulate(direct, parity+1, e, u*b*sign_q*(A[i]*N[j]+A[j]*N[i]))
            # The aggregate product of the two imaginary inputs vanishes by h·N=0.
        assert dot(h, N) == 0
        E = cross(N, h)
        factor = norm(N)
        accumulate(reduced, parity, 1, factor*(norm(q)-norm(p))*dot(E, z))
        m = factor*norm(h)*dot(N, z)
        accumulate(reduced, parity+1, d, -a*sign_p*m)
        accumulate(reduced, parity+1, e, b*sign_q*m)
    assert direct == reduced
    return not any(direct.values())


def primitive(u):
    g = gcd(*u)
    assert g
    if next(x for x in u if x) < 0:
        g = -g
    return tuple(x//g for x in u)


def conic_check(h, c, p, q, signs):
    # Check both the spectral-axis condition and the cleared conic for any
    # non-exceptional zero. H is the squared length in the code.
    N, H = cross(p, q), norm(h)
    E = cross(N, h)
    u, v = c
    eu, ev, nu, nv = dot(E, u), dot(E, v), dot(N, u), dot(N, v)
    assert eu*nu+ev*nv == 0
    assert eu*eu+ev*ev != H*(nu*nu+nv*nv)
    assert eu or ev
    # Rational test directions force λ rational. Distinct signed lengths
    # and a nonzero λ then give two integer lengths.
    a, b = isqrt(norm(p)), isqrt(norm(q))
    assert a*a == norm(p) and b*b == norm(q)
    lam = signs[0]*a+signs[1]*b
    assert lam and lam*lam != H
    assert lam*eu == H*nv and lam*ev == -H*nu
    assert 4*lam*lam*norm(p) == (lam*lam+2*dot(p, h)-H)**2
    return primitive(N), lam


def sweep(K):
    zero = (0, 0, 0)
    W = set(cube(K)) - {zero}
    stats = Counter()
    for h in sorted(W):
        e = next(t for t in ((1, 0, 0), (0, 1, 0)) if norm(cross(h, t)))
        u = cross(h, e)
        v = cross(u, h)
        for c in ((u, zero), (u, v), (times(2, u), v)):
            axes, counts = {}, Counter()
            for p in W:
                q = sub(h, p)
                if q not in W or not norm(cross(p, q)):
                    continue
                assert (norm(p) == norm(q)) == (2*dot(p, h) == norm(h))
                for signs in product((-1, 1), repeat=2):
                    kills = parts(p, q, c, *signs)
                    stats["symbols"] += 1
                    if norm(p) == norm(q) and signs[0] == signs[1]:
                        assert kills
                        stats["equal"] += 1
                    elif kills and norm(p) != norm(q):
                        axis, lam = conic_check(h, c, p, q, signs)
                        assert axes.setdefault(axis, lam) == lam
                        counts[axis] += 1
                        stats["extra"] += 1
                    elif not kills:
                        stats["live"] += 1
            assert len(axes) <= 2
            assert max(counts.values(), default=0) <= 2*(2*K+1)
    assert stats["equal"] and stats["live"] and stats["extra"]
    return stats


def brackets():
    # Nonhelical output can kill the symmetric sum without killing either term.
    p, q = (3, 0, 0), (0, 4, 0)
    h, N = add(p, q), (0, 0, 1)
    c = cross(N, h), times(7, N)
    assert parts(p, q, c, 1, 1)
    assert not parts(p, q, c, 1, -1)
    assert dot(cross(N, p), q)*dot(N, c[1]) != 0
    assert dot(cross(N, q), p)*dot(N, c[1]) != 0
    conic_check(h, c, p, q, (1, 1))
    # Equal lengths with opposite signs can give λ=0 and an in-plane test zero.
    assert parts((1, 0, 0), (0, 1, 0), ((-1, 1, 0), (0, 0, 0)), 1, -1)


def placement(U, V, W, K, binary):
    n = len(U)
    idx = range(n)
    vertices = list(product(idx, repeat=3))
    tags = {(i, j, k): add(U[i], add(V[j], W[k])) for i, j, k in vertices}
    tables = [{(i, j): sub(X[i], Y[j]) for i, j in product(idx, repeat=2)}
              for X, Y in ((U, V), (V, W), (W, U))]
    for t in tables:
        assert len(set(t.values())) == n*n
        assert all(norm(v) and max(map(abs, v)) <= K for v in t.values())
    collisions = killed = suppressed = 0
    for x, y in product(vertices, repeat=2):
        i, j, k = x
        a, b, d = y
        p, q, r = tables[0][i, b], tables[1][j, d], tables[2][k, a]
        total = add(add(p, q), r)
        assert total == sub(tags[x], tags[y])
        if any(total):
            continue
        collisions += 1
        assert norm(cross(p, q))
        # Helical detector: (1) cannot lose the bracket by strict triangle
        # inequality. Signs are (+,+) for the binary case and (+,-) otherwise.
        dead = binary and norm(p) == norm(q)
        weight = i-a if binary else 0
        if x == y:
            assert not dead and not weight
        elif dead:
            assert weight < 0
            killed += 1
        else:
            assert weight > 0
            suppressed += 1
    assert n**6 <= (3*K+1)**3*collisions
    assert collisions <= n**3+2*killed
    assert (killed, suppressed) == ((1, 1) if binary else (0, 0))


def main():
    brackets()
    stats = sweep(2)
    placement([(-1, -1, 0), (0, 1, 2)], [(0, 1, 0), (-2, -1, 0)],
              [(-1, 0, 2), (0, 0, 0)], 2, True)
    for n in range(1, 7):
        placement([(i, 0, 0) for i in range(1, n+1)],
                  [(0, j, 0) for j in range(1, n+1)],
                  [(0, 0, k) for k in range(n+1, 2*n+1)], 2*n, False)
    print(f"OK: {stats['symbols']} exact symbols, {stats['equal']} equal-sign resonances, "
          f"{stats['extra']} other unequal-length zeros, 7 placements, explicit bracket controls.")


if __name__ == "__main__":
    main()
