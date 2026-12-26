"""Finite certificates and algebra checks for TORUS_DOMINANCE.md."""
from math import gcd
from sympy import symbols, expand, nextprime, primitive_root


def root(n):
    p = int(nextprime(10000))
    while (p-1) % n:
        p = int(nextprime(p))
    q = pow(int(primitive_root(p)), (p-1)//n, p)
    assert pow(q, n, p) == 1 and all(pow(q, j, p) != 1 for j in range(1, n))
    return p, q


def test(n, centred, full=False):
    p, q = root(n)
    s = [min(i, n-i)**2 if centred else (2-pow(q, i, p)-pow(q, -i, p)) % p
         for i in range(n)]
    modes = [(a, b) for a in range(n) for b in range(n) if a or b]

    def term(u, v):
        a, b = u
        c, d = v
        return ((s[a]+s[b]-s[c]-s[d])*(pow(q, -b*c, p)-pow(q, -a*d, p))) % p

    if full:
        # Sparse modular column elimination of the entire differential.
        pivots = {}
        for v in modes:
            col = {}
            for a, b in modes:
                z = term((a, b), v)*(1+((17*a+31*b+7*a*b+11)**3 % 101)-50) % p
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
        assert len(pivots) == n*n-1 and (0, 0) not in pivots
        print("full", n, centred, p, q, len(pivots))
        return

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
    for n in range(4, 61):
        for centred in (True, False):
            if n == 4 and not centred:
                continue
            test(n, centred, n in (4, 6) or (not centred and n in (9, 12, 18)))
    for n in range(61, 211):
        assert any(gcd(n, i) == 1 for i in range(2, n//12+1))
    print("All exceptional sizes and Schur identities passed")
