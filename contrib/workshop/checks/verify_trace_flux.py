# SPDX-License-Identifier: MIT
"""Exact tests of the real one-flux matrix code in docs/TRACE_FLUX.md.

The Fourier test expands both velocity orders and all monomials.
The separate node test uses rational polynomials in a root of unity.
No numerical integration, random input or floating-point tolerance.
"""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product

if not __debug__:
    raise SystemExit("Run without -O to keep certificate checks enabled.")


def modes(n, g):
    u = [g * (2*i + 1) for i in range(n)]
    return [12*n*g + i for i in u], u, [20*n*g + i for i in u]


def mask(a, c, step):
    # b_l = (-1)^l h_l. Prescribe moments (0,0,1) and the carrier.
    h = Q(1, a*a - c*c)
    t = Q(1, 2*step**2)
    return h, 3*h-t, 3*h-2*t, h-t


def unpack(n, g):
    """Store (variable, x component, z component), dropping i for Z."""
    a, b, c = modes(n, g)
    waves = {}
    for i, j in product(range(n), repeat=2):
        for r, t in product((-1, 1), repeat=2):
            waves[r*a[i], t*b[j], 0] = (("X", i, j), Q(0), Q(1, 2))
            waves[0, r*b[i], t*c[j]] = (("Y", i, j), Q(1, 2), Q(0))
            for l, h in enumerate(mask(a[i], c[j], 4*n*g)):
                x, z = r*(a[i] + 4*n*g*l), t*c[j]
                waves[x, 0, z] = (("Z", j, i), -z*h/2, x*h/2)
    assert len(waves) == 24*n*n
    for k, (var, x, z) in waves.items():
        assert k[0]*x + k[2]*z == 0 and max(map(abs, k)) <= 26*n*g
        assert (sum(t*t for t in k) > (23*n*g)**2) == (var[0] == "Z")
        sign = -1 if var[0] == "Z" else 1
        assert waves[tuple(-t for t in k)] == (var, sign*x, sign*z)
    return waves


def mean(n, g, period=None):
    waves = unpack(n, g)
    if period:
        assert period > 3*26*n*g
    def residue(p):
        return p if not period else tuple(x % period for x in p)
    by_residue = {residue(p): p for p in waves}
    assert len(by_residue) == len(waves)
    out = defaultdict(Q)
    # R . (U . grad)U, -L . (U . grad)U, and -(grad R) : (U x U).
    hits = 0
    for p, (vp, px, pz) in waves.items():
        for q, (vq, qx, qz) in waves.items():
            r = by_residue.get(residue(tuple(-a-b for a, b in zip(p, q))))
            if r is None:
                continue
            assert all(a+b+c == 0 for a, b, c in zip(p, q, r))
            vr, rx, rz = waves[r]
            label = tuple(sorted([vp, vq, vr]))
            phase = (1 + sum(v[0] == "Z" for v in label)) % 4
            assert phase in (0, 2), (p, q, r)
            dot = (1 if phase == 0 else -1)*(rx*qx + rz*qz)
            adv = (px*q[0] + pz*q[2])*dot
            if vr[0] == "Z":
                out[0, label] += adv
                out[2, label] -= (px*r[0] + pz*r[2])*dot
            else:
                out[1, label] -= adv
            hits += 1
    target = {(("X", i, j), ("Y", j, k), ("Z", k, i)): Q(1)
              for i, j, k in product(range(n), repeat=3)}
    for which in range(3):
        assert {v: a for (u, v), a in out.items() if u == which and a} == target
    return hits


def node_test(n, g):
    # zeta=exp(i*pi/(4n)), zeta^(4n)=-1. Coefficient equality in
    # the primitive cyclotomic quotient is sufficient for all tested sizes.
    a, b, c = modes(n, g)
    width = 4*n
    assert n in (1, 2, 3, 4)  # Phi_24(z) = z^8-z^4+1 for n=3

    def collect(terms):
        total = defaultdict(Q)
        for exponent, value in terms:
            q, r = divmod(exponent, width)
            total[r] += (-value if q % 2 else value)
        if n == 3:
            for r in range(11, 7, -1):
                v = total.pop(r, Q(0))
                total[r-4] += v
                total[r-8] -= v
        return {r: v for r, v in total.items() if v}

    for frequencies in (a, b, c):
        for x, y in product(frequencies, repeat=2):
            gram = collect(((r*x+t*y)//g * (2*s+1), Q(1, 2*n))
                           for s in range(n) for r, t in product((-1, 1), repeat=2))
            assert gram == ({0: Q(1)} if x == y else {})
    # Test the field and gradient, one encoded Z coordinate at a time.
    for x, z in product(a, c):
        h = mask(x, z, 4*g*n)
        for u, v in product(range(n), repeat=2):
            monomials = [[] for _ in range(7)]
            for l, coeff in enumerate(h):
                for r, t in product((-1, 1), repeat=2):
                    k, m = r*(x + 4*g*n*l), t*z
                    exponent = (k*(2*u+1) + m*(2*v+1))//g
                    # Drop the common i from the first two components.
                    for j, w in enumerate((-m, k, k*m, m*m, -k*k, -k*m,
                                           k*k-m*m)):
                        monomials[j].append((exponent, coeff*w/2))
            actual = [collect(terms) for terms in monomials]
            expected = collect(((r*x*(2*u+1)+t*z*(2*v+1))//g, Q(1, 2))
                               for r, t in product((-1, 1), repeat=2))
            assert actual == [{}, {}, {}, {}, {k: -v for k, v in expected.items()},
                              {}, expected]
    return n**4


def leakage(n, g):
    """An initially empty mode has a nonzero projected y component."""
    waves = unpack(n, g)
    a, b, c = [v[0] for v in modes(n, g)]
    k = a, 2*b, c
    inputs = {p: v[1:] for p, v in waves.items()
              if v[0] in (("X", 0, 0), ("Y", 0, 0))}
    assert k not in inputs and max(k) <= 26*n*g
    x = z = Q(0)
    for p, (px, pz) in inputs.items():
        q = tuple(v-w for v, w in zip(k, p))
        if q in inputs:
            qx, qz = inputs[q]
            dot = px*q[0] + pz*q[2]
            x += dot*qx
            z += dot*qz
    assert (x, z) == (Q(c, 4), Q(a, 4))
    y = -2*b*(a*x+c*z)/sum(t*t for t in k)
    assert y == -Q(a*b*c, a*a+4*b*b+c*c) < 0


def budget_test():
    # The high packet has uniformly comparable energy per input
    # after multiplication by n*g. The analytic upper bound is loose.
    cases = 0
    for n, g in product(range(1, 18), (1, 3, 17)):
        a, _, c = modes(n, g)
        d = g*n
        for x, z in product(a, c):
            hs = mask(x, z, 4*d)
            ss = [x+4*d*l for l in range(4)]
            assert [sum((-1)**l*h*s**p for l, (h, s) in enumerate(zip(hs, ss)))
                    for p in range(3)] == [0, 0, 1]
            assert all(abs(h)*d*d <= 1 for h in hs)
            energy = sum(h*h*(s*s+z*z) for h, s in zip(hs, ss))
            assert Q(1, 1600) <= d*d*energy <= 4640
            cases += 1
    return cases


def main():
    hits = probes = 0
    for n, g in ((1, 1), (2, 1), (3, 1), (4, 1), (2, 5), (3, 2)):
        leakage(n, g)
        plain = mean(n, g)
        assert mean(n, g, 78*n*g+1) == plain
        hits += plain
        probes += node_test(n, g)
    print(f"Passed {hits} ordered triads per quadrature, three densities, "
          f"{probes} high-mode node jets and {budget_test()} mask budgets.")


if __name__ == "__main__":
    main()
