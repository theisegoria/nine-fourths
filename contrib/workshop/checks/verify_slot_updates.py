"""Independent finite cross-checks. Python 3.10+, standard library only."""
from itertools import combinations, product


def points(moduli):
    return product(*(range(m) for m in moduli))


def plus(x, y, moduli):
    return tuple((u + v) % m for u, v, m in zip(x, y, moduli, strict=True))


def check_orbits(A, B, shifts, indices):
    # Match orbits by breadth-first traversal, without constructing quotient groups.
    left, right = set(points(A)), set(points(B))
    label, inverse = {}, {}
    while left:
        pending = [(min(left), min(right))]
        while pending:
            x, y = pending.pop()
            if x in label or y in inverse:
                if label.get(x) != y or inverse.get(y) != x:
                    return False
                continue
            left.remove(x)
            right.remove(y)
            label[x], inverse[y] = y, x
            for i in indices:
                p, q = shifts[i]
                pending.append((plus(x, p, A), plus(y, q, B)))
    assert not right and len(label) == len(inverse)
    for x, y in label.items():
        for i in indices:
            p, q = shifts[i]
            assert label[plus(x, p, A)] == plus(y, q, B)
    return True


def slots(s):
    t, n = s**3, s**4
    A, B, D = (s, n, n), (t, t, t), (s, t, t)
    src = [(1, 0, 0), (0, s, 0), (0, 0, s)]
    dst = [(s*s, 0, 0), (0, 1, 0), (0, 0, 1)]
    alt = [(0, s*s, s*s), *dst[1:]]
    null = (0, 0, 0)
    for moves, count in [(dst, 1), (alt, s)]:
        shifts = list(zip(src, moves, strict=True))
        for pair in combinations(range(3), 2):
            assert check_orbits(A, B, shifts, pair)
        assert check_orbits(A, B, shifts, range(3)) == (count == 1)
        kernel = []
        for d in points(D):
            image = tuple(sum(v*i for v, i in zip(col, d, strict=True)) % t
                          for col in zip(*moves, strict=True))
            if image == null:
                kernel.append(d)
        assert len(kernel) == count
        if count > 1:
            assert all(all(d) for d in kernel if d != null)
        print(f"s={s} labels={s**9} updates={s**7} "
              f"pair tests=3/3 kernel={len(kernel)} joint={count == 1}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run Python without -O so assertions execute")
    for s in (2,3):
        slots(s)
