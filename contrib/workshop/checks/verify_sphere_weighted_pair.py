"""Check the weighted pair in docs/SPHERE_WEIGHTED_PAIR.md. Requires SymPy and NumPy.

The link and Laplacian identities are exact. The finite tests for the actual
reshaped ladder and the seeded Gaussian design use floating point.
"""
import numpy as np
import sympy as sp


def exact_links():
    a, b, x, y = sp.symbols("a b x y", real=True)
    u, v = a*x-b*y, a*y-b*x
    assert sp.expand(a*u+b*v-(a*a-b*b)*x) == 0
    assert sp.expand(b*u+a*v-(a*a-b*b)*y) == 0
    assert sp.expand(u*u+v*v-2*a*b*(x-y)**2-(a-b)**2*(x*x+y*y)) == 0
    # If a=R_i^(2/3), b=R_j^(2/3), then R_i²=a³ and R_i^(4/3)=a².
    assert sp.cancel((a*a-b*b)/(a**3-b**3)-(a+b)/(a*a+a*b+b*b)) == 0
    for n in range(3, 10):
        # A general real multiple of each raising weight, including endpoints.
        r = sp.symbols(f"r0:{n-1}")
        s = [sp.sqrt((i+1)*(n-1-i)) for i in range(n-1)]
        e, weighted = sp.zeros(n), sp.zeros(n)
        for i in range(n-1):
            e[i+1, i], weighted[i+1, i] = s[i], s[i]*r[i]
        z = sp.diag(*(i-sp.Rational(n-1, 2) for i in range(n)))

        def bracket(p, q):
            return p*q-q*p

        lap = bracket(z, bracket(z, weighted))
        for p in (e, e.T):
            lap += bracket(p, bracket(p.T, weighted))/2
        g = [0]+[t*t*f for t, f in zip(s, r)]+[0]
        expected = sp.zeros(n)
        for i in range(n-1):
            expected[i+1, i] = s[i]*(2*g[i+1]-g[i]-g[i+2])
        assert (lap-expected).expand() == sp.zeros(n)
    print("Exact link identities and symbolic Laplacians at N=3..9 passed")


def cancellation_map(q, n):
    """Construct D on row-major coordinates. q[-1] and q[n-1] are zero."""
    out = np.zeros((n*n, 2*n*n))
    for i, j in np.ndindex(n, n):
        now = q[i]**2-q[j]**2
        prev = q[i-1]**2-q[j-1]**2
        if min(abs(now), abs(prev)) < 1e-4*n*n:
            continue
        row = out[n*i+j]
        if i+1 < n:
            row[n*(i+1)+j] = n*q[i]/now
        if j+1 < n:
            row[n*n+n*i+j+1] = n*q[j]/now
        if j:
            row[n*i+j-1] = -n*q[j-1]/prev
        if i:
            row[n*n+n*(i-1)+j] = -n*q[i-1]/prev
    return out


def numerical(n):
    rng = np.random.default_rng(202+n)
    eye = np.eye(n)
    norm = np.linalg.norm
    t = np.arange(1, n+1)
    s = np.sqrt(t*(n-t))
    z = 2*t/n-1
    w = n**(-2/7)
    radius = np.hypot(z, w)
    q = np.sqrt(s*s+(n/2)**2*w**(1/6)*(radius[-1]**(4/3)-radius**(4/3)))
    # Illustrative parameter for the finite check. The proof chooses
    # a sufficiently small fixed coefficient after the net cutoff.
    lam = 1+0.25*w**(1/6)*radius**(-2/3)
    assert lam@lam <= 12*n
    for i, j in np.ndindex(n, n):
        assert abs(q[i]**2-q[j]**2)+1e-11 >= abs(s[i]**2-s[j]**2)*(
            1+(2/3)*w**(1/6)*max(radius[i], radius[j])**(-2/3))
    e = np.diag(s[:-1], -1)
    b = np.diag(q[:-1], -1)
    axes = [(e+e.T)/2, (e-e.T)/(2j), np.diag(t-(n+1)/2)]

    def ad(x):
        return np.kron(x, eye)-np.kron(eye, x.T)

    lap = sum(ad(x)@ad(x) for x in axes)
    values, basis = np.linalg.eigh(lap)
    tr = basis[:, 1:]
    inv = (tr/values[1:])@tr.conj().T

    def stream(x):
        return (inv@x.ravel()).reshape(n, n)

    def field(x):
        p = stream(x)
        return p@x-x@p

    # Compare dense commutators with all local energy blocks including
    # the virtual links, and check annihilation on every matrix unit.
    stack = np.vstack([ad(b), ad(b.T)])
    test = cancellation_map(q, n)
    assert norm(test@stack) < 1e-9
    active = (norm(test, axis=1) > 0).reshape(n, n)
    assert all(active[edge].any() and active[:, edge].any() for edge in (0, -1))
    energy = np.zeros((n*n, n*n))
    for i in range(-1, n):
        for j in range(-1, n):
            x = n*i+j if min(i, j) >= 0 else None
            y = n*(i+1)+j+1 if max(i, j) < n-1 else None
            for r in (x, y):
                if r is not None:
                    energy[r, r] += q[i]**2+q[j]**2
            if x is not None and y is not None:
                energy[x, y] = energy[y, x] = -2*q[i]*q[j]
    assert np.allclose(stack.T@stack, energy)

    # Sum the tested commutator Gram over all elementary inputs in
    # just the first slot. Minimize over every complex traceless P.
    gram = np.zeros((n*n, n*n))
    for index, unit in enumerate(np.eye(n*n)):
        i, j = divmod(index, n)
        response = (lam[i]+lam[j])*test[:, :n*n]@ad(unit.reshape(n, n))
        gram += response.T@response
    # Orthonormalize the traceless coordinates in the weighted input norm.
    _, change = np.linalg.qr(np.repeat(lam, n)[:, None]*tr)
    weighted = tr@np.linalg.inv(change)
    least = np.linalg.eigvalsh(weighted.conj().T@gram@weighted)[0]/n
    assert least > 0.01

    # Reconstruct from the actual three velocities, including the mixed
    # probes' quadratic self-interaction, with a seeded physical state.
    def gaussian():
        raw = rng.normal(size=(n, n))+1j*rng.normal(size=(n, n))
        skew = (raw-raw.conj().T)/2
        skew *= (lam[:, None]+lam)/(128*n)
        return skew-np.trace(skew)*eye/n

    streams = [(b-b.T)/np.sqrt(2), 1j*(b+b.T)/np.sqrt(2)]
    det = [(lap@h.ravel()).reshape(n, n)/n**1.5 for h in streams]
    a = 1+max(map(norm, det))
    draws = [gaussian(), gaussian()]
    offsets = [(d/a+g)/2 for d, g in zip(det, draws)]
    assert max(map(norm, draws+offsets)) <= 1
    system = np.vstack([(ad(stream(d))-ad(d)@inv)@tr for d in offsets])
    state = 128*gaussian()
    rhs = np.concatenate([(field(state+d)-field(state)-field(d)).ravel()
                          for d in offsets])
    result, _, rank, singular = np.linalg.lstsq(system, rhs, rcond=None)
    assert rank == n*n-1 and norm(tr@result-state.ravel()) < 1e-9
    gain = singular[-1]*n**(17/14)
    assert gain > 1e-4
    print(f"N={n} numerical trace minimum/N {least:.4f}, scaled gain {gain:.4f}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    exact_links()
    for size in (5, 8, 12):
        numerical(size)
