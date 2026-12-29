# SPDX-License-Identifier: Apache-2.0
"""Exact checks for RATIONAL_PRODUCT_FORM.md. Python standard library only."""
from fractions import Fraction
from itertools import combinations, product


if not __debug__:
    raise SystemExit("Assertions are required. Rerun without -O.")


def field(prime):
    """The controls use prime=0 for the rationals and small prime fields otherwise."""
    if prime == 0:
        return Fraction, lambda x: Fraction(1, x)
    return lambda x: x % prime, lambda x: pow(x, -1, prime)


def dot(a, b):
    return sum(v*w for v, w in zip(a, b, strict=True))


def extract(base, gates, outputs, prime):
    """Forward elimination with a single shared pair of linear forms per paid gate."""
    k, inverse = field(prime)
    n, total = len(base), len(gates)
    unit = lambda i, size: tuple(int(i == j) for j in range(size))
    zero = (0,)*total
    # A wire is a constant, a linear coefficient vector and a product coefficient row.
    wires = [(k(1), (0,)*n, zero)]
    wires += [(k(x), unit(i, n), zero) for i, x in enumerate(base)]
    pairs = []

    def affine(weights):
        assert len(weights) == len(wires)
        columns = zip(*wires)
        c, slopes, rows = columns
        return (k(dot(weights, c)),
                tuple(k(dot(weights, col)) for col in zip(*slopes)),
                tuple(k(dot(weights, col)) for col in zip(*rows)))

    for i, (op, left, right) in enumerate(gates):
        a, p, row = affine(left)
        b, q, col = affine(right)
        if op == "*":
            value = k(a*b)
            slope = tuple(k(a*y+b*x) for x, y in zip(p, q))
            coeff = tuple(k(b*x+a*y+e) for x, y, e in zip(row, col, unit(i, total)))
            pairs.append((p, q))
        else:
            assert op == "/"
            if b == 0:
                raise ZeroDivisionError(f"pole at gate {i}")
            inv = inverse(b)
            value = k(a*inv)
            slope = tuple(k((x-value*y)*inv) for x, y in zip(p, q))
            coeff = tuple(k((x-value*y-e)*inv) for x, y, e in zip(row, col, unit(i, total)))
            pairs.append((q, slope))
        wires.append((value, slope, coeff))
    return pairs, [affine(weights) for weights in outputs]


def rational_reference(base, direction, gates, outputs, prime):
    """Independent full polynomial arithmetic on an input line, no jet recurrences."""
    k, _ = field(prime)

    def add(a, b):
        return [k((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0))
                for i in range(max(len(a), len(b)))]

    def mul(a, b):
        out = [0]*(len(a)+len(b)-1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                out[i+j] = k(out[i+j]+x*y)
        return out

    wires = [([1], [1])] + [([k(x), k(y)], [1]) for x, y in zip(base, direction)]

    def affine(weights):
        num, den = [0], [1]
        for weight, (a, b) in zip(weights, wires, strict=True):
            if weight:
                num = add(mul(num, b), mul([weight], mul(den, a)))
                den = mul(den, b)
        return num, den

    for op, left, right in gates:
        a, b = affine(left)
        c, d = affine(right)
        if op == "/":
            c, d = d, c
        assert d[0] != 0
        wires.append((mul(a, c), mul(b, d)))
    return [affine(out) for out in outputs], mul


def check(base, gates, outputs, prime):
    k, _ = field(prime)
    pairs, readout = extract(base, gates, outputs, prime)
    assert len(pairs) == len(gates)
    n = len(base)
    # The unit directions and pair sums determine every quadratic coefficient,
    # including the diagonal terms in characteristic two.
    directions = [tuple(int(i in support) for i in range(n))
                  for degree in (1, 2) for support in combinations(range(n), degree)]
    for x in directions:
        reference, mul = rational_reference(base, x, gates, outputs, prime)
        products = [k(dot(p, x)*dot(q, x)) for p, q in pairs]
        for (a, b), (c, p, row) in zip(reference, readout, strict=True):
            jet = [c, k(dot(p, x)), k(dot(row, products))]
            assert b[0] != 0
            assert mul(b, jet)[:3] == (a+[0, 0])[:3]
    return pairs, readout


def rational_tests(prime):
    # Shared quotients with arbitrary affine inputs, constants and a free readout.
    count = 0
    for a, b in product((-1, 0, 1), repeat=2):
        for first, second in product("*/", repeat=2):
            gates = [(first, (a, 1, b), (1, -1, a)),
                     (second, (1, 0, a, -1), (1-a, b, 0, 1)),
                     ("/", (0, b, -1, 1, 2), (1, a, b, 0, 0))]
            check((0, 0), gates, [(1, a, -1, 3, b, 1), (-2, b, 0, 1, a, -1)], prime)
            count += 1
    assert check((1, 0), [], [(2, 1, 1)], prime)[0] == []
    return count


def matrix_product(prime):
    """Formal (X_ir*d)Y_rj / d with a shared d = X_00+Y_00."""
    k, _ = field(prime)
    gates = []

    def form(*indices):
        return tuple(indices.count(i) for i in range(9+len(gates)))

    def append(op, left, right):
        gates.append((op, left, right))
        return len(gates)+8

    shared = [append("*", form(i), form(1, 5)) for i in range(1, 5)]
    entries = []
    for i, j in product(range(2), repeat=2):
        parts = []
        for r in range(2):
            term = append("*", form(shared[2*i+r]), form(5+2*r+j))
            parts.append(append("/", form(term), form(1, 5)))
        entries.append(parts)
    outputs = [form(*p) for p in entries] + [form(*entries[0], *entries[3]), form(*entries[0])]
    try:
        extract((0,)*8, gates, outputs, prime)
    except ZeroDivisionError:
        pass
    else:
        raise AssertionError("the origin must be rejected even after formal cancellation")
    pairs, readout = check((1,)+(0,)*7, gates, outputs, prime)
    assert len(pairs) == 20
    for x, y in product(range(4), repeat=2):
        terms = [k(p[x]*q[4+y]+q[x]*p[4+y]) for p, q in pairs]
        value = [k(dot(row, terms)) for _, _, row in readout]
        expected = [int(x//2 == i and x%2 == y//2 and y%2 == j)
                    for i, j in product(range(2), repeat=2)]
        assert value == expected+[k(expected[0]+expected[3]), expected[0]]


def translation():
    # G_h(X) = X + h (X³/X) + h² X³. A regular constant base preserves
    # the leading h coefficient, a moving base 1/h changes it to 4h.
    gates = [("*", (0, 1), (0, 1)), ("*", (0, 1, 0), (0, 0, 1)),
             ("/", (0, 0, 0, 1), (0, 1, 0, 0))]
    for j in (1, 2, 5, 13):
        h = Fraction(1, j)
        for b in (2, 1/h):
            pairs, [(_, _, row)] = check((b,), gates, [(0, 1, 0, h*h, h)], 0)
            value = dot(row, [p[0]*q[0] for p, q in pairs])
            assert value == h+3*b*h*h
            if b == 1/h:
                assert value == 4*h


def finite_fields():
    # Degree-two extraction at zero misses the pointwise Boolean product X²Y.
    gates = [("*", (0, 1, 0), (0, 1, 0)), ("*", (0, 0, 0, 1), (0, 0, 1, 0))]
    pairs, [(_, _, row)] = check((0, 0), gates, [(0, 0, 0, 0, 1)], 2)
    for x, y in product(range(2), repeat=2):
        u = (x, y)
        assert x*x*y == x*y
        assert dot(row, [dot(p, u)*dot(q, u) for p, q in pairs]) % 2 == 0
    for q in (2, 3, 5, 7):
        # Build (X^q-X)/(X^q-X). Even after formal cancellation every
        # base-field run must reject its internal zero denominator.
        power = [("*", (0, 1), (0, 1))]
        for degree in range(2, q):
            power.append(("*", (0, 1)+(0,)*(degree-1), (0,)*degree+(1,)))
        divisor = (0, -1)+(0,)*(q-2)+(1,)
        program = power+[("/", divisor, divisor)]
        for x in range(q):
            try:
                extract((x,), program, [], q)
            except ZeroDivisionError:
                continue
            raise AssertionError("a forbidden finite-field base was accepted")


if __name__ == "__main__":
    count = 0
    for prime in (0, 2, 3, 5, 7):
        count += rational_tests(prime)
        matrix_product(prime)
    translation()
    finite_fields()
    print(f"{count} shared affine programs and 5 zero-gate controls passed")
    print("20-gate matrix product, 6 outputs, 80 polar basis checks passed")
    print("Regular-base translation and finite-field obstruction checks passed")
