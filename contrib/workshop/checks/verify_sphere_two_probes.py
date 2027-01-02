"""Exact spin normalizations and exponent checks for SPHERE_TWO_PROBES.md."""
from fractions import Fraction as F
from math import comb, factorial, prod


def beta(a, b):
    """Integral of t^a (1-t)^b on the unit interval."""
    return F(factorial(a)*factorial(b), factorial(a+b+1))


def band(N, m, r):
    """T_{(x+iy)^m z^r}, band m, after similarity making E a unit shift.

    Let n=N-1. In the physical basis the coherent components indexed by a
    are sqrt(C(n,a)) t^(a/2) (1-t)^((n-a)/2) exp(i(n-a)phi).
    Only a=b+m survives phase integration. Conjugate by the diagonal
    with entries a! sqrt(C(n,a)), so that the remaining coefficient
    C(n,b) b!/(b+m)! is rational. Integrate with t=(1+z)/2.
    """
    n = N-1
    return [F(N*2**m*comb(n, b)*factorial(b), factorial(b+m)) *
            sum((-1)**(r-k)*comb(r, k)*2**k*beta(b+m+k, n-b)
                for k in range(r+1)) for b in range(N-m)]


def norm_sq(N, m, x):
    """Undo the diagonal similarity before measuring Frobenius norm."""
    return sum(a*a*prod((j+1)*(N-1-j) for j in range(b, b+m))
               for b, a in enumerate(x))


def check(N):
    z = [F(2*i-N+1, 2) for i in range(N)]
    assert band(N, 0, 0) == [1]*N
    assert band(N, 0, 1) == [2*a/(N+1) for a in z]
    square = band(N, 0, 2)
    assert square == [(4*a*a+N+1)/((N+1)*(N+2)) for a in z]
    assert sum(square) == F(N, 3)
    for m in range(1, N):
        power = band(N, m, 0)
        mixed = band(N, m, 1)
        assert power == [F(2**m, prod(range(N+1, N+m+1)))]*(N-m)
        assert mixed == [a*(z[b+m]+z[b])/(N+m+1) for b, a in enumerate(power)]
        multiplier = prod(F(N-r, N+r) for r in range(1, m+1))
        assert norm_sq(N, m, power) == N*multiplier*4**m*beta(m, m)
        # Act with the Hoppe-Yau Casimir on this occupied band.
        for b, a in enumerate(power):
            i = b+m
            lap = (F(N*N-1, 2)-2*z[i]*z[b])*a
            if b:
                lap -= b*(N-b)*power[b-1]
            if i+1 < N:
                lap -= (i+1)*(N-i-1)*power[b+1]
            assert lap == m*(m+1)*a
        # The leading Poisson term has the correct sign but is not
        # the exact answer for a nonlinear symbol at finite N.
        exact = [(square[b+m]-square[b])*a for b, a in enumerate(power)]
        leading = [4*m*a/(N+1) for a in mixed]
        assert exact == [a*(N+m+1)/(N+2) for a in leading]
        error = norm_sq(N, m, [x-y for x, y in zip(exact, leading, strict=True)])
        assert (error == 0) == (m == 1 or m == N-1)
        assert error <= F(4*m, N)**2


def exponents():
    """Check powers of N separately from logarithms and constants."""
    b, target = F(7, 23), F(55, 46)
    for many, k, count in [(True, F(10, 23), F(6, 23)),
                           (False, F(8, 23), 2*b)]:
        amplitude = b-count/2
        assert b < k < F(1, 2) and k <= 2*b
        poisson = max(b, k-count/2 if many else k-F(1, 23))
        assert poisson == b
        assert min(F(3, 2)-max(poisson, amplitude),
                   2-amplitude-k, F(1, 2)+2*k-amplitude) == target
    assert target-F(7, 6) == F(2, 69)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    exponents()
    for size in range(2, 33):
        check(size)
    print("Both packet exponents and 496 exact spin bands at N=2..32 passed")
