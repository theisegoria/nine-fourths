"""Exact finite tests for checks/PinchEquality.lean. Python 3 and SymPy.

Compare entropies as rational coefficients of logs of primes. All probability
and spectral values used below are rational, including the pinched spectra.
"""
from itertools import product
from math import lcm

from sympy import I, Matrix, Rational, diag, eye, factorint, sqrt, zeros


def entropy(probs):
    assert all(p.is_Rational and p >= 0 for p in probs) and sum(probs) == 1
    out = {}
    for p in probs:
        if not p:
            continue
        for sign, n in [(1, p.p), (-1, p.q)]:
            for prime, power in factorint(n).items():
                out[prime] = out.get(prime, 0) - p*power*sign
    return out


def add(x, y, sign=1):
    return {p: x.get(p, 0) + sign*y.get(p, 0) for p in x.keys() | y.keys()
            if x.get(p, 0) + sign*y.get(p, 0)}


def positive(x):
    # Multiply through by common denominators and exponentiate.
    scale = lcm(*(c.q for c in x.values()))
    value = Rational(1)
    for p, c in x.items():
        value *= Rational(p)**int(c*scale)
    return value > 1


def spectrum(a):
    return [p for p, count in a.eigenvals().items() for _ in range(count)]


def check(name, v, lam, blocks, expect):
    # v contains only the positive spectral columns. The omitted columns
    # and their projections would contribute only zeros.
    n, r = v.shape
    assert v.H*v == eye(r) and len(lam) == r and min(lam) > 0
    assert n == len(blocks)
    labels = range(max(blocks)+2)  # one additional unused label
    rho = (v*diag(*lam)*v.H).applyfunc(lambda z: z.expand())
    pinched = Matrix(n, n, lambda i, j: rho[i, j] if blocks[i] == blocks[j] else 0)
    p = [sum((rho[i, i] for i in range(n) if blocks[i] == b), Rational(0))
         for b in labels]
    indices = list(product(range(r), labels))
    x = Matrix(n, len(indices), lambda i, k:
               v[i, indices[k][0]]*sqrt(lam[indices[k][0]]) if blocks[i] == indices[k][1] else 0)
    g = x.H*x
    assert x*x.H == pinched
    joint = list(g.diagonal())
    independent = joint == [lam[j]*p[b] for j, b in indices]
    diagonal = g == diag(*joint)
    assert (independent, diagonal) == expect
    h0, h1 = entropy(spectrum(rho)), entropy(spectrum(pinched))
    assert h0 == entropy(lam) and h1 == entropy(spectrum(g))
    hp, hj = entropy(p), entropy(joint)
    gap = add(add(hp, h0), h1, -1)
    info = add(add(hp, h0), hj, -1)
    coherence = add(hj, h1, -1)
    assert gap == add(info, coherence)
    assert positive(info) == (not independent) and (not info) == independent
    assert positive(coherence) == (not diagonal) and (not coherence) == diagonal
    assert positive(gap) == (not all(expect)) and (not gap) == all(expect)
    compressed = all(rho*diag(*(int(j == b) for j in blocks))*rho == p[b]*rho**2
                     for b in labels)
    assert compressed == (not gap)
    for b in labels:
        if p[b] and blocks.count(b) < r:
            assert positive(gap)
    print(name, "rank", r, "independent", independent, "diagonal", diagonal,
          "saturates", not gap)
    return rho


def feasibility():
    # Three blocks of various sizes, including empty blocks and zero weights.
    # Use the normalized projector onto the r embedded orthonormal columns.
    count = 0
    for sizes in product(range(4), repeat=3):
        n = sum(sizes)
        for weights in product(range(3), repeat=3):
            if not sum(weights):
                continue
            p = [Rational(w, sum(weights)) for w in weights]
            for r in range(1, 4):
                if any(w and size < r for w, size in zip(p, sizes)):
                    continue
                w = zeros(n, r)
                projections = []
                for b, size in enumerate(sizes):
                    start = sum(sizes[:b])
                    if p[b]:
                        for j in range(r):
                            w[start+j, j] = sqrt(p[b])
                    projections.append(diag(*(int(start <= j < start+size) for j in range(n))))
                assert w.H*w == eye(r)
                rho = w*w.H/r
                assert rho.trace() == 1 and rho.rank() == r
                for pb, projector in zip(p, projections):
                    assert (projector*rho).trace() == pb
                    assert rho*projector*rho == pb*rho**2
                count += 1
    # For each block, weight zero allows four sizes. Each of the two
    # positive weights allows 4-r sizes. Exclude all-zero weights.
    assert count == sum((4 + 2*(4-r))**3 - 4**3 for r in range(1, 4)) == 1536
    print("Feasible rank and label constructions:", count)


def main():
    e, f, g, h = [eye(4)[:, j] for j in range(4)]
    blocks = [0, 0, 1, 1]
    a, b = (e+I*g)/sqrt(2), (f+I*h)/sqrt(2)
    lam = [Rational(2, 3), Rational(1, 3)]
    # The mixed and overlap examples have the same spectrum and block law.
    mixed = check("mixed", Matrix.hstack(a, b), lam, blocks, (True, True))
    check("which-block", Matrix.hstack(e, g), lam, blocks, (False, True))
    overlap = check("overlap", Matrix.hstack(a, a.conjugate()), lam, blocks, (True, False))
    assert mixed[0:2, 0:2].trace() == overlap[0:2, 0:2].trace() == Rational(1, 2)
    check("both losses", Matrix.hstack((3*e+4*g)/5, (4*e-3*g)/5),
          lam, blocks, (False, False))
    check("small block", Matrix.hstack(a, b), lam, [0, 1, 1, 1], (False, True))
    check("one label", Matrix.hstack(a, b), lam, [0]*4, (True, True))
    # A degenerate spectrum can move the deficit from one term to the other.
    equal = [Rational(1, 2)]*2
    rho = check("basis 1", Matrix.hstack(e, g), equal, blocks, (False, True))
    assert rho == check("basis 2", Matrix.hstack(a, a.conjugate()), equal, blocks, (True, False))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable certificate checks")
    main()
    feasibility()
