"""Finite certificates and algebra checks for TORUS_DOMINANCE.md."""
from math import gcd
from sympy import symbols, expand, nextprime, primitive_root


def support(n):
    t = 1 if n in (4, 6) else next(i for i in range(2, n) if gcd(i, n) == 1)
    return [(1, 0), (2, 0), (0, t), (1, n-t)]


def stream(n, p, q, coeffs):
    # Reduce X = sum z E + conjugate(z) E* in a field containing i and q.
    imag = pow(int(primitive_root(p)), (p-1)//4, p)
    assert imag**2 % p == p-1
    out = {}
    for (a, b), (x, y) in zip(support(n), coeffs, strict=True):
        neg = (-a % n, -b % n)
        out[a, b] = (out.get((a, b), 0)+x+imag*y) % p
        out[neg] = (out.get(neg, 0)+(x-imag*y)*pow(q, -a*b, p)) % p
    return out


def root(n):
    p = int(nextprime(10000))
    while (p-1) % n or (p-1) % 4:
        p = int(nextprime(p))
    q = pow(int(primitive_root(p)), (p-1)//n, p)
    assert pow(q, n, p) == 1 and all(pow(q, j, p) != 1 for j in range(1, n))
    return p, q


def test(n, centred, coeffs=None):
    p, q = root(n)
    s = [min(i, n-i)**2 if centred else (2-pow(q, i, p)-pow(q, -i, p)) % p
         for i in range(n)]
    modes = [(a, b) for a in range(n) for b in range(n) if a or b]

    def term(u, v):
        a, b = u
        c, d = v
        return ((s[a]+s[b]-s[c]-s[d])*(pow(q, -b*c, p)-pow(q, -a*d, p))) % p

    if coeffs:
        X = stream(n, p, q, coeffs)
        # Sparse modular column elimination of the entire differential.
        pivots = {}
        for v in modes:
            col = {}
            for u, weight in X.items():
                a, b = u
                z = term(u, v)*weight % p
                if z:
                    col[((a+v[0]) % n, (b+v[1]) % n)] = z
            while col:
                k = min(col)
                if k not in pivots:
                    inv = pow(col[k], -1, p)
                    pivots[k] = {j: x*inv % p for j, x in col.items()}
                    break
                scale = col[k]
                for j, x in pivots[k].items():
                    y = (col.get(j, 0)-scale*x) % p
                    if y:
                        col[j] = y
                    else:
                        col.pop(j, None)
        assert (0, 0) not in pivots
        return len(pivots)

    t = next(i for i in range(2, n) if gcd(n, i) == 1)
    u, v, d = (0, t), (1, n-t), (1, 0)
    for j in range(1, n):
        y, x, b, a = s[j-1], s[j], s[t], s[1]
        poly = (x-b)*(x-y)-a*y+a*a-a*b
        left, right = (j-1, t), (j, n-t)
        value = (term(u, (j, 0))*term(v, left)*term(d, right)
                 + term(v, (j, 0))*term(u, right)*term(d, left))
        phase = (1-pow(q, t, p))*pow(q, -t*(1-j), p)
        assert (value+phase*(1-pow(q, -t*j, p))**2*b*poly) % p == 0
        assert value % p, (n, centred, j)


def inverse_four(coeffs):
    # Independent real-coordinate check, without Fourier structure constants.
    from sympy import I, Matrix, Rational, diag, eye, zeros
    u = diag(1, I, -1, -I)
    v = eye(4)[:, [1, 2, 3, 0]]
    z = sum(((a+I*b)*u**j*v**k for (a, b), (j, k) in zip(coeffs, support(4))), zeros(4))
    x = z+z.H
    assert x.trace() == 0 and x == x.H

    def field(h):
        lap = 3*h-sum((g*h*g.H+g.H*h*g-g**2*h*(g.H)**2/2 for g in (u, v)), zeros(4))
        return (lap*h-h*lap).expand()

    def flat(h):
        return h.reshape(16, 1)

    # traceless Hermitian basis, orthogonal but not normalized
    e = eye(4)
    units = [e[:, j]*e[k, :] for j in range(4) for k in range(j)]
    basis = [a+a.H for a in units]+[I*(a-a.H) for a in units]
    basis += [diag(*([1]*j+[-j]+[0]*(3-j))) for j in range(1, 4)]
    b = Matrix.hstack(*map(flat, basis))
    j = Matrix.hstack(*(flat((field(x+h)-field(x-h))/2) for h in basis))
    # Left inverse on the ambient matrix space. Its Frobenius norm on
    # vectorized matrices bounds the inverse operator norm.
    inv = (b*(j.H*j).inv()*j.H).expand()
    assert (inv*j-b).expand().is_zero_matrix
    assert sum(c.expand() for c in (inv*inv.H).diagonal()) < 1
    # Use a = 1, beta = 16. Choose a perturbation below eta = 1/128.
    error = I*basis[0]*Rational(1, 256)
    h = zeros(4)

    def norm2(m):
        return sum((c*c.conjugate()).expand() for c in m)

    for _ in range(3):
        old = error-(field(x+h)-field(x))
        h = (inv*flat(error-field(h))).reshape(4, 4).expand()
        assert h == h.H and h.trace() == 0
        new = error-(field(x+h)-field(x))
        assert norm2(h) <= Rational(1, 64)**2 and norm2(new) < norm2(old)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    x, y, b = symbols("x y b")
    assert expand((b-x)*(1-y)*(1-x-b)+(1+b-x)*x*(1-y-b)
                  - b*((x-b)*(x-y)-y+1-b)) == 0
    delta = symbols("delta")
    poly = (x-b)*(x-y)-y+1-b
    assert expand(poly.subs(y, x-delta)-((x-b+1)*delta-x+1-b)) == 0
    assert expand(poly.subs(y, x+delta)-((b-x-1)*delta-x+1-b)) == 0
    coeffs = [(1, 2), (3, 5), (7, 11), (13, 17)]
    for n in range(4, 61):
        for centred in (True, False):
            if n == 4 and not centred:
                continue
            exceptional = n in (4, 6) or (not centred and n in (9, 12, 18))
            if not exceptional:
                test(n, centred)
            if exceptional or n <= 12:
                rank = test(n, centred, coeffs)
                print("sparse", n, centred, root(n), rank)
                assert rank == n*n-1
    inverse_four(coeffs)
    for n in range(61, 211):
        assert any(gcd(n, i) == 1 for i in range(2, n//12+1))
    print("Exceptional sizes, Schur identities and size-four inverse passed")
