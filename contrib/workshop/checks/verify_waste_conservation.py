# SPDX-License-Identifier: Apache-2.0
"""Rational checks for NULL_WASTE.md, section on periodic conservation."""
from fractions import Fraction as Q
from itertools import product


def norm2(t):
    return sum(z*z for z in t)


def diagonal_tests():
    """Test the projection inequality and all extremal diagonal ranks."""
    count = 0
    for d in range(3, 11):
        m = d-1
        eta = (-1,) + (1,)*m
        ceiling = Q(d*d // 4, d)
        for c in product((Q(0), Q(1, 2), Q(1)), repeat=m):
            a = Q(-3, 4)
            B = (a,) + tuple(z-a for z in c)
            trace = sum(u*v for u, v in zip(B, eta, strict=True))
            E = tuple(x-trace*y/d for x, y in zip(B, eta, strict=True))
            # Largest off-diagonal magnitudes allowed by the antipodal
            # eigenvector tests, even if other directions constrain them.
            b = tuple(min(z, 1-z)/2 for z in c)
            assert all(0 <= x+s*2*y <= 1 for x, y in zip(c, b, strict=True)
                       for s in (-1, 1))
            actual = norm2(E)+2*norm2(b)
            upper = (norm2(c)+sum(c))/2-sum(c)**2/d
            assert actual <= upper <= ceiling
            assert (actual == ceiling) == (all(z in (0, 1) for z in c)
                                           and sum(c)*(d-sum(c)) == d*d//4)
            count += 1
    print(f"{count} projected diagonal and antipodal tests passed")


def pulses():
    """Signed Fourier coefficients for the saturating one-direction pulses."""
    count = 0
    for d in range(3, 13):
        eta = (-1,) + (1,)*(d-1)
        previous = 0
        for K in (1, 2, 3, 4, 8, 16, 32, 64, 128):
            error = defect = 0
            for n in range(1-K, K):
                a = Q(K-abs(n), K*K)
                B = (a, Q(0)) + (-a,)*(d-2)
                assert n*B[1] == 0
                lam = sum(x*y for x, y in zip(eta, B, strict=True))/d
                E = tuple(x-lam*y for x, y in zip(B, eta, strict=True))
                assert n*(lam+E[1]) == 0
                defect += norm2(E)
                error += norm2(B) if n else norm2(E)
            ratio = error/defect
            assert ratio == d-Q(3*(d-1)*K, 2*K*K+1)
            assert previous < ratio < d
            previous = ratio
            count += 1
    print(f"{count} exact Fourier transfer ratios passed")


def phi(t):
    return t*(t-1)*(2-t)


def primitive(t):
    # Integral of phi(t)/t.
    return -t**3/3 + 3*t*t/2 - 2*t


def shell_checks():
    """Test a pressure with bounded null cost and a growing central value."""
    assert primitive(Q(2))-primitive(Q(1)) == Q(1, 6)
    checks = 0
    for m in range(2, 8):
        for levels in (1, 2, 4, 8, 16):
            pressure = Q(0)
            mean_bound = Q(0)
            for level in range(1, levels+1):
                radius = Q(1, 8 * 2**level)
                mean_bound += Q((m-1)*level, 6) * (4*radius)**m
                for i in range(1, 10):
                    t = 1+Q(i, 10)
                    r = radius*t
                    f = phi(t)
                    p = pressure - (m-1)*(primitive(Q(2))-primitive(t))
                    dp = (m-1)*(-t*t+3*t-2)/radius
                    df = (-3*t*t+6*t-2)/radius
                    rho = Q(1, 2)-p
                    assert 0 <= f <= Q(1, 2) and rho >= max(abs(p), abs(p+f))
                    # Differentiate S_ij=(p+f)delta_ij - f u_i u_j at
                    # a rational unit direction and contract over i.
                    u = (Q(3, 5), Q(4, 5)) + (Q(0),)*(m-2)
                    assert norm2(u) == 1
                    for j in range(m):
                        div = 0
                        for k in range(m):
                            delta = int(j == k)
                            div += ((dp+df)*u[k]*delta - df*u[k]**2*u[j]
                                    - f*((1-u[k]**2)*u[j]+u[k]*(delta-u[k]*u[j]))/r)
                        assert div == 0
                    for cosine in (Q(0), Q(3, 5), Q(1)):
                        q = rho+p+f*(1-cosine*cosine)
                        assert Q(1, 2) <= q <= 1
                    checks += 1
                pressure -= (m-1)*(primitive(Q(2))-primitive(Q(1)))
            assert pressure == -Q((m-1)*levels, 6)
            assert mean_bound < (m-1)*Q(1, 2**m)*Q(2**m, 6*(2**m-1)**2)
    print(f"{checks} exact shell divergence and energy checks passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions execute")
    diagonal_tests()
    pulses()
    shell_checks()
