"""Exact checks for docs/SPHERE_SIGN_PACKETS.md. Requires SymPy."""
from fractions import Fraction as F
from itertools import product

import sympy as sp


def spin(n):
    e = sp.zeros(n)
    for r in range(n-1):
        e[r+1, r] = sp.sqrt((r+1)*(n-r-1))
    z = sp.diag(*(r-sp.Rational(n-1, 2) for r in range(n)))
    return [(e+e.T)/2, (e-e.T)/(2*sp.I), z]


def bracket(a, b):
    return a*b-b*a


def exact_signs():
    """Two nonsteady Hermitian streams with separated spin index support."""
    n = 13
    axes = spin(n)
    basis = sp.eye(n)
    u = sp.Matrix.hstack(basis[:, 1]+sp.I*basis[:, 4],
                         basis[:, 8]+2*basis[:, 11])
    p, q = [u[:, i]*u[:, i].H for i in range(2)]
    ops = [basis]+[x/n for x in axes]
    for b in ops:
        assert (p*b*q).is_zero_matrix

    def lap(a):
        return sum((bracket(x, bracket(x, a)) for x in axes), sp.zeros(n))

    def field(a):
        # Physical stream is i(a-tr(a)I/n), physical vorticity i L(a).
        return bracket(sp.I*a, sp.I*lap(a)).expand()

    for a in (p, q):
        direct = (n*n-1)*a/2-2*sum((x*a*x for x in axes), sp.zeros(n))
        assert (lap(a)-direct).expand().is_zero_matrix
        assert not field(a).is_zero_matrix
    assert bracket(p, lap(q)).is_zero_matrix
    assert bracket(q, lap(p)).is_zero_matrix
    probes = [sp.zeros(n), axes[0], axes[2]+axes[1]**2]
    for a, b in product((-1, 1), repeat=2):
        x = a*p+b*q
        assert field(x) == field(p)+field(q)
        for h in probes:
            diff = field(p+q+h)-field(x+h)
            v = p+q-x
            response = -bracket(v, lap(h))-bracket(h, lap(v))
            assert (diff-response).expand().is_zero_matrix

    # Test full complex off-block derivative and quadratic remainder.
    target = [sp.Matrix([[0, j+sp.I*(j+1)], [j-sp.I*(j+1), 0]])
              for j in range(4)]
    mat = sp.Matrix.hstack(*(b*u for b in ops))
    gram = mat.H*mat
    assert gram.rank() == 8
    z = mat*gram.inv()*sp.Matrix.vstack(*target)/2
    assert (mat.H*z-sp.Matrix.vstack(*target)/2).expand().is_zero_matrix

    def off(a):
        return a-sp.diag(*a.diagonal())

    x = sp.Symbol("x", real=True)
    for b, y in zip(ops, target, strict=True):
        actual = off((u+x*z).H*b*(u+x*z))
        expected = x*y+x*x*off(z.H*b*z)
        assert (actual-expected).expand().is_zero_matrix


def moments():
    """Rademacher moments on a non-axis-aligned complex subspace."""
    n, d = 7, 4
    ops = [sp.eye(n)]+[x/n for x in spin(n)]
    for i, a in enumerate(ops):
        for j, b in enumerate(ops):
            diag = 1 if i == 0 else sp.Rational(n*n-1, 12*n*n)
            assert (a*b).trace()/n == (diag if i == j else 0)
    h = sp.eye(n)
    h[:, 0] = (h[:, 0]+sp.I*h[:, 5])/sp.sqrt(2)
    h[:, 2] = (h[:, 2]+h[:, 6])/sp.sqrt(2)
    u = h[:, :d]
    assert u.H*u == sp.eye(d)
    for a, b in product(ops, repeat=2):
        t = u.H*a*b*u
        average = t.trace()/d
        samples = []
        for signs in product((-1, 1), repeat=d):
            vec = sp.Matrix(signs)
            samples.append((vec.T*t*vec)[0]/d)
        assert sp.expand(sum(samples)/len(samples)-average) == 0
        var = sum((s-average).conjugate()*(s-average) for s in samples)
        var = sp.expand(var/len(samples))
        expected = sum(abs(t[i, j]+t[j, i])**2
                       for i in range(d) for j in range(i+1, d))/d**2
        assert sp.expand(expected-var) == 0 and var <= sp.Rational(2, d)


def powers():
    """Powers of 1/t with t=N^(-1/41), including dyadic endpoints."""
    target = F(97, 82)
    assert target-F(7, 6) == F(2, 123)
    assert F(55, 46)-target == F(12, 943)
    assert 41-2*19 > 0
    for high, power in [(True, F(0)), (False, F(0)), (False, F(1, 2))]:
        ell = 13+power
        m = 6 if high else 2*power
        b = ell+m
        k = 19 if high else 14+power
        a = 10 if high else 2*power
        count = 12 if high else 26
        sing = 6 if high else 1+power
        grad = 0 if high else 1-power
        assert b <= k <= 19
        assert 2*a-ell-b+count == 0
        assert a-2*k == -28 and a+k <= 29
        assert 2*(a+k)-b-13 <= 26
        assert max(k-sing, k-grad-m, k-grad-13, ell-grad) <= 13
    assert min(F(3, 2)-F(13, 41), 2-F(29, 41), F(1, 2)+F(28, 41)) == target


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    powers()
    exact_signs()
    moments()
    print("Exact sign flips, right inverse, Rademacher moments and scale powers passed")
