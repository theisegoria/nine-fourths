"""Linear observation certificates over a prime field. Requires NumPy."""
import numpy as np

P = 1009


def reduce_matrix(a, invert=False):
    a = a.copy() % P
    rows, cols = a.shape
    if invert:
        assert rows == cols
        a = np.column_stack((a, np.eye(rows, dtype=np.int64)))
    rank = 0
    for j in range(cols):
        nz = np.flatnonzero(a[rank:, j])
        if not len(nz):
            continue
        i = rank+nz[0]
        a[[rank, i]] = a[[i, rank]]
        a[rank, j:] = a[rank, j:]*pow(int(a[rank, j]), -1, P) % P
        start = 0 if invert else rank+1
        active = np.flatnonzero(a[start:, j])+start
        active = active[active != rank]
        a[active, j:] = (a[active, j:]-a[active, j, None]*a[rank, j:]) % P
        rank += 1
    if invert:
        assert rank == rows
        return a[:, cols:]
    return rank


def check(n):
    # Rows of the batch index the input basis, final two axes are matrix entries.
    dim = n*n-1
    basis = np.eye(n*n, dtype=np.int64)[:-1].reshape(dim, n, n)
    basis[:, -1, -1] = -np.trace(basis, axis1=1, axis2=2)
    up = np.eye(n, k=-1, dtype=np.int64)
    down = np.diag([i*(n-i) for i in range(1, n)], 1)
    z = np.diag(2*np.arange(n)-n+1)

    def flat(x):
        return x.reshape(-1, n*n)[:, :-1]

    def comm(a, b):
        return (a@b-b@a) % P

    def lap(x):
        return ((comm(z, comm(z, x))+2*comm(up, comm(down, x))+
                 2*comm(down, comm(up, x)))*pow(4, -1, P)) % P

    inv = reduce_matrix(flat(lap(basis)), invert=True)
    pre = (inv@basis.reshape(dim, -1) % P).reshape(dim, n, n)
    assert np.array_equal(lap(pre), basis % P)

    def stream(x):
        return (flat(x)@pre.reshape(dim, -1) % P).reshape(n, n)

    j, k = np.indices((n, n))
    w = (17*j+31*k+7*j*k+11)**3 % 101-50
    w[-1, -1] -= np.trace(w)
    w %= P
    p = stream(w)
    y = comm(p, w)
    v = stream(y)
    acc = (comm(v, w)+comm(p, y)) % P
    jac = flat((comm(v, basis)+comm(pre, y)) % P).T
    extra = np.array([np.trace(basis@h, axis1=1, axis2=2) % P for h in (y, v, acc)])
    system = np.vstack((jac, extra))
    rhs = np.r_[flat(acc)[0], 0, 0, -np.trace(y@y)] % P
    assert np.array_equal(system@flat(w)[0] % P, rhs)
    assert (np.trace(w@stream(acc))+np.trace(y@v)) % P == 0
    if n <= 12 or n > 32:
        # Complete the first two conservation rows with an arbitrary
        # coordinate, independently of the measured acceleration.
        line = system[:-1]
        # Drop three dependent outputs using the spin constraints.
        keep = np.delete(line, [0, 1, n], axis=0)
        for row in np.eye(dim, dtype=np.int64)[:5]:
            square = np.vstack((keep, row))
            if reduce_matrix(square) == dim:
                break
        else:
            raise AssertionError("No tested normalizing coordinate worked")
        d = (reduce_matrix(square, invert=True)[:, -1] @ basis.reshape(dim, -1)
             % P).reshape(n, n)
        assert not np.any(line@flat(d)[0] % P)
        jd = flat((comm(stream(d), basis)+comm(pre, d)) % P).T
        assert reduce_matrix(jd) == dim-3
        assert reduce_matrix(flat(np.stack((y, comm(v, y))))) == 2
    return reduce_matrix(system), dim


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for size in range(5, 35):
        actual, expected = check(size)
        assert actual == expected, (size, actual, expected)
    print("Conservation system has full column rank at sizes 5 through 34")
    print("Kernel direction has maximal Jacobian rank at 5–12, 33 and 34")
