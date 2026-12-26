# One torus evaluation from a large diagonal stream

For [#202](https://github.com/todd866/nine-fourths/issues/202) use the
[clock and shift conventions](https://github.com/todd866/workshop/blob/dd89ff7b1537c5123b92a3b954649188736da953/note/note.tex#L115-L125).
Take N ≥ 5 for the double commutator or N ≥ 4 for the centred symbol.
In the clock basis the following hold for Q(W) = [L⁻¹W,W].

* Every real skew-symmetric target is attained by a single traceless
  skew-Hermitian W. The stream can be imaginary symmetric with diagonal
  prescribed along any sufficiently large multiple of a generic direction.
* Every skew-Hermitian target with zero diagonal is in the closure of
  the single-evaluation image, with an explicit error of order r⁻²
  for inputs of size O(r).

This complements [the two-evaluation result](TORUS_SUM.md). No orbit,
spectrum or bounded input is imposed. These are algebraic inverse
statements, independent of the fluid trajectory.

## A simultaneous inverse on off-diagonal bands

Use Hermitian traceless X, stream iX, vorticity W = iLX and
f(X) = Q(W) = −[X,LX]. Extend f polynomially to complex matrices.
For traceless diagonal D the field vanishes, since L preserves the
diagonal. Its differential M at D preserves each band spanned by
E(a,b) = UᵃVᵇ for fixed b, as a ranges over residues. Write
λ(a,b) = s(a)+s(b), where s is either the centred square or
4 sin²(πa/N).

Fix b ≠ 0. The determinant of this band map is polynomial in D.
To prove it nonzero as a polynomial we may choose a **different**
complex D for each band. At D = Uʲ, direct differentiation gives

    M E(a,b) = (s(j)−λ(a,b))(1−q^(−bj)) E(a+j,b).

For b outside {0,1,−1} take j = 1. Then s(b) > s(1).
For b = ±1 take j = 2. Here s(2) > 2s(1) in the stated ranges
(for the sine symbol use 4 cos²(π/N) > 2). Thus s(2)−s(1) lies
strictly between s(1) and s(2), and cannot equal any s(a).
In each case bj is nonzero modulo N. The weighted permutation
is invertible, including when N is composite.

The product of all these determinants is a nonzero polynomial on
the complex traceless diagonal space. Real points are Zariski dense
there, so the same generic **real** D works on all bands at once.
For a finite search, use the first N−1 entries as independent variables
and set the last by the trace. The product has degree N(N−1), so
the grid 0 through N(N−1) in each variable suffices by interpolation.
This gives no efficiency or conditioning guarantee.

Both symbols are real and even separately in each index, so L
commutes with transpose and conjugation (these take E(a,b) to a
phase times E(a,−b) and to E(−a,b), respectively). Consequently M
maps zero-diagonal Hermitian matrices isomorphically to zero-diagonal
skew-Hermitian matrices, by injectivity and equal real dimensions.
It also maps the real symmetric zero-diagonal subspace isomorphically
to the real skew-symmetric matrices.

## Exact solution and a limit

Given a zero-diagonal skew-Hermitian T put H = M⁻¹T on the bands.
The full quadratic expansion gives, exactly,

    f(rD + H/r) = T + f(H)/r².

For real skew-symmetric T we can remove the remainder. On real
symmetric zero-diagonal h, f(h) is real skew-symmetric, so solve

    h = M⁻¹(T − f(h)/r²).

In Hilbert–Schmidt norm let a be the norm of this restricted inverse
and β = 2‖L‖. The commutator inequality gives ‖f(h)‖ ≤ β‖h‖² and
a Lipschitz constant 2βR on a radius R ball. Take R = 2a‖T‖ for
T ≠ 0 and r² ≥ 4aβR. The update maps the ball to the radius 3R/4
ball and contracts by at most 1/2. Its unique fixed point there
gives f(rD+h/r) = T. For T = 0 take h = 0. The correction varies
analytically near zero in 1/r² by the implicit function theorem.

For general Hermitian corrections the diagonal can obstruct this
same branch. At N = 6 for the double commutator take H with
H₀₁ = i, H₁₂ = 1, their conjugate reflections and all else zero.
Then (LH)₀₁ = 3i−1 and f(H)₀₀ = 2i. Fix any good D and T = MH.
No sequence r → ∞ with bounded zero-diagonal Hermitian corrections
h can give f(rD+h/r) = T exactly. The off-diagonal equation forces
h → H by invertibility, while the diagonal equation demands
diag f(h) = 0. This excludes only the specified asymptotic branch.
It leaves other preimages open.

## Checks

Run `python3 -B checks/verify_torus_diagonal.py` with SymPy from
the Workshop root. It checks both shell choices exactly by cyclotomic
reduction at N = 3 through 24, including failures of the proposed
j = 2 witness at N = 3 and for the double commutator at N = 4.
An independent calculation uses matrix entries, a centred powers-of-two
diagonal, and exact arithmetic at sizes 3, 4 and 6. It tests restricted
singular examples, two inverse solves, the quadratic expansion and
the nonzero diagonal obstruction. The all-size argument is a written
proof. No full single-evaluation surjectivity claim follows.
