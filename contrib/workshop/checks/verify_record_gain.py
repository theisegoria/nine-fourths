# SPDX-License-Identifier: MIT
"""Six actual grid gains, exact Laurent polynomials and Gaussian moments."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import prod

if not __debug__:
    raise SystemExit("Run without -O so that assertions execute.")


def probes(u):
    a, b, c = u
    return a, b, c, a+b, a+c, b+c


def unpack(u):
    a, b, c, d, e, f = u
    return ((2*a, d-a-b, e-a-c), (d-a-b, 2*b, f-b-c), (e-a-c, f-b-c, 2*c))


def tensors():
    for x, y in product(product((-1, 0, 1), repeat=3), repeat=2):
        xy = unpack([a*b for a, b in zip(probes(x), probes(y))])
        assert xy == tuple(tuple(a*d+b*c for c, d in zip(x, y)) for a, b in zip(x, y))
    for n, rho, u in product(range(1, 5), (1, 2, 3, 7), (1, F(1, 7), F(-2, 5))):
        # Put the scalar on the final leg. All Gram matrices are diagonal.
        sets = defaultdict(int)
        for i, k, j in product(range(n), repeat=3):
            for leg, x in enumerate(((i, k), (k, j), (j, i))):
                sets[leg, x] += rho
        assert len(sets) == 3*n*n and set(sets.values()) == {n*rho}
        r, N = rho*n**3, n**3
        gamma2 = (n*rho)**3*F(u, rho)**2
        S = r*F(u, rho)**2/N
        assert r*S == u*u*N and gamma2*S == u**4*N
    from verify_calibrated_mesh import STRASSEN
    assert sum(prod(sum(z*z for z in v) for v in t) for t in STRASSEN) == 32
    # For two repeated coordinates sharing one white input the sixth
    # moment is 15 E(a*s + b*t)^6. Without signs it is 15(a+b)^6.
    ratios = []
    for a, b in product(range(-4, 5), repeat=2):
        if a or b:
            m = sum((a*s+b*t)**6 for s, t in product((-1, 1), repeat=2))
            ratios.append(F(15*m, 4*(a*a+b*b)**3))
    assert max(ratios) == 60


# Real coefficients after differentiating the third field. Keys contain
# two Fourier frequencies and three formal powers of independent normals.
def add(*parts):
    acc = defaultdict(int)
    for scale, part in parts:
        for key, val in part.items():
            acc[key] += scale*val
    return {key: val for key, val in acc.items() if val}


def mul(a, b):
    acc = defaultdict(int)
    for x, s in a.items():
        for y, t in b.items():
            acc[tuple(i+j for i, j in zip(x, y))] += s*t
    return {key: val for key, val in acc.items() if val}


def fold(a, q):
    acc = defaultdict(int)
    for (x, z, i, j, k), val in a.items():
        acc[x % q, z % q, i, j, k] += val
    return {key: val for key, val in acc.items() if val}


def moment(alpha):
    return prod(0 if i % 2 else prod(range(1, i, 2)) for i in alpha)


def risk(poly, q):
    # Grid average of the square versus frequency-by-frequency pairing
    # including all collisions mod q. Values here are real Laurent arrays
    # after removing a common power of i from each homogeneous monomial.
    square = fold(mul(poly, poly), q)
    direct = sum(val*moment((i, j, k))*(-1)**(k//2)
                 for (x, z, i, j, k), val in square.items() if not x and not z)
    buckets = defaultdict(list)
    for (x, z, i, j, k), val in fold(poly, q).items():
        buckets[x, z].append(((i, j, k), val))
    spectral = 0
    for entries in buckets.values():
        for (a, x), (b, y) in product(entries, repeat=2):
            powers = tuple(i+j for i, j in zip(a, b))
            spectral += x*y*moment(powers)*(-1)**(((a[2]-b[2])//2) % 2)
    # The derivative of c changes the common power by one; its square
    # contributes a minus sign relative to an undifferentiated c.
    assert spectral == -direct and spectral >= 0
    return spectral


def channels(k, task):
    # Twice each field: 2X cos(3z), 2Y(1-cos x)cos(8z),
    # 2Z sin(x)cos(11z). For c, suppress the common factor -i.
    a = {(0, j, 1, 0, 0): 2 for j in (-3, 3)}
    b = {(i, j, 0, 1, 0): (2 if not i else -1)
         for i, j in product((-1, 0, 1), (-8, 8))}
    c = {(i, j, 0, 0, 1): i for i, j in product((-1, 1), (-11, 11))}
    q = 3*k+1
    scale = 8 if task == "vertex" else 16
    means = []
    full = mixed = 0
    for j in range(6):
        unit = [int(s == j) for s in range(6)]
        u = unpack(unit)
        receiver = {key: -(key[0]*u[0][1]+key[1]*u[2][1])*val
                    for key, val in c.items()}
        x, y = probes((1, 0, 0))[j], probes((0, 1, 0))[j]
        left, right = add((x, a)), add((y, b), (y*int(task == "flux"), c))
        if task != "vertex":
            left = right = add((1, left), (1, right))
        # The omitted phases are restored by the parity weights in risk().
        # At zero wave number only the XYZ term survives in the sum.
        term = mul(mul(left, right), receiver)
        means.append({key: val for key, val in fold(term, q).items() if key[:2] == (0, 0)})
        full += risk(term, q)
        mixed += risk({key: v for key, v in term.items() if key[2:] == (1, 1, 1)}, q)
    assert add(*((1, a) for a in means)) == {(0, 0, 1, 1, 1): scale}
    return F(full, scale**2), F(mixed, scale**2)


def main():
    tensors()
    expected = (F(35, 4), F(23487, 8), F(48099, 8))
    for k in (12, 13, 22):
        for i, task in enumerate(("vertex", "update", "flux")):
            result = channels(k, task)
            assert result == (expected[i], expected[0]), (k, task, result)
    print("record gain: 729 probe pairs, 48 tight lists, Strassen energy 32")
    print("q^3 times unit-gain risks (vertex, update, flux):", *expected)
    print("flux / multilinear-only:", expected[-1]/expected[0])


if __name__ == "__main__":
    main()
