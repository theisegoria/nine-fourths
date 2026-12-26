# How many light rays certify zero waste?

This is a written consequence of the public Dimensional Unification
[Horizons assumptions](https://github.com/todd866/dimensional-unification/blob/1fef1424a502c1cf667b154dde56a313e6859d15/DimensionalUnification/Gravity.lean#L148-L168).
Run `python3 -B checks/verify_null_waste.py` from the Workshop root for
independent exact arithmetic checks. The companion Lean file checks
the exact sufficiency direction and its converse.

**Result.** In dimension d ≥ 3, d linearly independent null vectors at
each point suffice to certify the field equation. Fewer do not suffice
in general. What makes this possible is the second law on **all** rays,
including the ones not tested. Workshop's [finite fan](../lean/mathlib/Unification/LedgerFromRecords.lean#L371-L384)
and [ledger theorem](../lean/mathlib/Unification/LedgerFromRecords.lean#L473-L485)
handle a signed quadratic discrepancy without this extra assumption.

## Kernel check

[NullWaste.lean](../checks/NullWaste.lean) imports the pinned Gravity
file directly. From that Dimensional Unification checkout with Workshop
in a sibling directory named workshop, run

```sh
lake build
python3 -B scripts/audit.py
lake env lean -R ../workshop/checks -o .lake/build/lib/lean/NullWaste.olean ../workshop/checks/NullWaste.lean
lake env leanchecker -v DimensionalUnification.Gravity
lake env leanchecker -v NullWaste
```

`NullWaste.proportional` works for symmetric forms G and A with a
common null basis, A nonnegative on the G cone and one basis vector
pairing nontrivially under G with each of the others. For basis
vectors u,v,w put a = G(u,v) ≠ 0, b = G(u,w), c = G(v,w). Then

    k(t) = −tc u + (a+tb)(v+tw)

lies on the G cone. The derivative of A(k(t),k(t)) at its minimum
t = 0 is 2a(a A(v,w) − c A(u,v)). Vanishing propagates a single
ratio across the basis. For the core metric two independent null
vectors cannot be orthogonal, since their span would then contain
a nonzero null vector with zero time coordinate.

`NullWaste.einstein_iff_basis` discharges this pairing condition and
applies the core equivalence for d ≥ 3 and a possibly different
null basis at each point. Both declarations use only propext,
Classical.choice and Quot.sound. The lower bound on the number of
tests, stability estimates and examples below are written arguments.

## Pointwise proof

Write m = d−1, η = diag(−1,1,…,1) and c = ħs/(2π) > 0. By
[waste_eq](https://github.com/todd866/dimensional-unification/blob/1fef1424a502c1cf667b154dde56a313e6859d15/DimensionalUnification/Gravity.lean#L173-L209),
waste on a null vector k is kᵀA k for A = T−cR, since 8πG = 1/c.
All nonzero null vectors are nonzero multiples of k(u) = (1,u) for
unit spatial u. The normalized waste q(u) = k(u)ᵀA k(u) is nonnegative.

We give the needed sphere version of the quadratic multiplier argument.
Choose a minimum u₀ on the unit sphere. Write
q(u) = a + 2bᵀu + uᵀCu. Stationarity gives Cu₀+b = λu₀. Thus

    q(u) = q(u₀) + (u−u₀)ᵀ(C−λI)(u−u₀)    for ‖u‖ = 1.

For every vector v with vᵀu₀ ≠ 0 the line u₀+tv meets the sphere
again at t = −2vᵀu₀/‖v‖². Minimality there implies
vᵀ(C−λI)v ≥ 0. Continuity handles the remaining directions.
Consequently q is a squared Euclidean norm ‖Lk(u)‖², where

    L(t,x) = (√q(u₀) t, (C−λI)^(1/2) (x−tu₀)).

Equivalently A−λ η = LᵀL by expansion. Every zero ray is in
the kernel of L. Hence zeros on a spanning set force zero waste
everywhere. Applying the core equivalence at all points supplies the
single Λ via its Bianchi assumption. The converse is immediate.

**Sharpness within the stated model.** If the tested rays do not
span, take a nonzero Euclidean covector ℓ annihilating them. Some
null vector escapes its kernel since (1,±eⱼ) span. On a one-point
base take R = I and T = cI + ℓℓᵀ. Use
[Crossing.every_amount](https://github.com/todd866/dimensional-unification/blob/1fef1424a502c1cf667b154dde56a313e6859d15/DimensionalUnification/Gravity.lean#L120-L129)
to choose, in one common state, a crossing recording s‖k‖² for
each k. This is positive on every nonzero null vector. Area counting
holds and waste is (ℓᵀk)². The Bianchi field holds on a singleton
by evaluating the required constant there. Thus all tests pass while
the field equation fails. For a deterministic waste-query procedure
one can take the rays on its all-zero path, giving the same lower
bound even for adaptive choices.

## Exact amplification of errors

Fix d normalized test vectors forming a basis. Express k(u) as
Σ βᵢ(u) k(uᵢ). If the test wastes are at most εᵢ ≥ 0 then

    q(u) ≤ (Σ |βᵢ(u)| √εᵢ)².

This follows by the triangle inequality for L. It is attained for
each chosen u by prescribing ℓᵀk(uᵢ) = sign(βᵢ(u)) √εᵢ on the basis
and using the singleton construction. Either sign is allowed at zero.

For a regular simplex of unit spatial vertices, Σ uᵢ = 0 and distinct
vertices have inner product −1/m. Then βᵢ = (1+m uᵢᵀu)/d by testing
inner products. For common ε the sharp worst factor is

    max_{r=0,…,d} (aᵣ + √(m(1−aᵣ²)))²,    aᵣ = (2r−d)/d.

Indeed maximize Σ signᵢ βᵢ over signs and unit u, then square the
maximum. For r positive signs the linear part has norm
√(m(1−aᵣ²)) by the simplex inner products. The factor is at most d
by Cauchy–Schwarz and equals d when √d is an integer. In spacetime
dimension four the four directions of a tetrahedron therefore certify
a sharp **4ε** bound. This is optimal among all four-ray bases.
Indeed the affine coordinates βᵢ at the spatial origin sum to one,
so some βᵢ(0) ≤ 1/4. Then βᵢ(−uᵢ) = 2βᵢ(0)−1 ≤ −1/2, forcing the
sum of absolute coordinates there to be at least two. The pointwise
sharpness construction supplies the matching adversary.

## Why no other basis improves the simplex in any dimension

Here is a direct proof of the interpolation bound, including a
quantitative penalty for asymmetry. No priority claim is intended.
Write βᵢ(u) = aᵢ + bᵢᵀu for an arbitrary normalized basis and let
M = max_{‖u‖=1} Σ |βᵢ(u)|. Thus M² is the sharp amplification.
Define the squared tangential defect

    D = Σ ‖bᵢ − (1−aᵢ)uᵢ‖².

For every r, with α = (2r−d)/d, we have

    M ≥ α + √((1−α²)(m + dD/m)).

To see this, take signs σ uniformly with exactly r plus signs.
For each such σ, maximizing the signed affine function on the sphere
gives ‖Σ σᵢ bᵢ‖ ≤ M − Σ σᵢ aᵢ. Square and average. For any
zero-sum family zᵢ,

    E ‖Σ σᵢ zᵢ‖² = (1−α²)d/m Σ ‖zᵢ‖²,

since the off-diagonal sign product has mean ((dα)²−d)/(dm)
by squaring the sign sum. Apply this to bᵢ and to aᵢ−1/d,
using Σ βᵢ = 1. The centered scalar sum has mean zero, so

    (M−α)² ≥ (1−α²)d/m (Σ ‖bᵢ‖² − Σ (aᵢ−1/d)²).

Now bᵢᵀuᵢ = 1−aᵢ, making the parenthesis D + m²/d.
This gives the bound since M ≥ 1.

A maximizing simplex sign count is interior (the antipode of
a vertex gives 3−4/d > 1). Hence matching the simplex requires
D = 0. Then for every i ≠ j, interpolation gives
(1−aᵢ)(1−uᵢᵀuⱼ) = 1. Exchanging i and j forces all aᵢ equal,
and the Gram matrix is exactly the regular simplex Gram matrix.
This uniqueness is up to orthogonal transformations and relabeling
in the fixed normalization. It concerns d tests with equal tolerances.

Without nonnegativity this fails. The signed form x²−y²
vanishes on the four vertices (±1,±1,±1)/√3 of positive sign product,
yet takes both signs on the sphere.

## Redundancy and missing directions

Suppose a finite set S of normalized rays survives, with common
positive tolerance ε. Write kᵢ = (1,uᵢ). The exact worst normalized
waste divided by ε is

    F(S) = max (|a| + ‖b‖)²  over  |a + bᵀuᵢ| ≤ 1 for i in S.

Use infinity if the rows fail to span. Indeed, for any target k(u)
project L/√ε onto the unit direction of Lk(u) when nonzero. This
gives a feasible covector (a,b) attaining the square root of the
target ratio there. Conversely the singleton construction with
ℓ = √ε (a,b) attains the displayed quantity by maximizing over u.
A missing span allows arbitrary rescaling of a nonzero annihilator.
For spanning rows the feasible polytope is bounded by the constraints
on any basis. Its vertices suffice by convexity. Each vertex has d
independent active rows, since otherwise a small displacement in
both directions along a common kernel preserves feasibility.

### Eight cube rays in d = 4

Use uᵢ = (±1,±1,±1)/√3 with all signs. The table counts loss
patterns by their sharp factor F. Here P = 7 + 2√6 and Q = 19 + 6√2.

| Lost | 3 | 4 | 9 | P | 25 | Q | Unbounded |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |
| 1 | 0 | 8 | 0 | 0 | 0 | 0 | 0 |
| 2 | 0 | 12 | 4 | 12 | 0 | 0 | 0 |
| 3 | 0 | 8 | 0 | 48 | 0 | 0 | 0 |
| 4 | 0 | 2 | 0 | 24 | 8 | 24 | 12 |
| ≥5 | 0 | 0 | 0 | 0 | 0 | 0 | 93 |

Run `python3 -B checks/verify_ray_losses.py` for the finite certificate.
It solves every independent four-row signed system over the rationals
in coordinates (a,b/√3), rejects vertices violating surviving tests
and orders the remaining amplitudes by exact squaring.

Two checks by hand help interpret the table. With no losses the
constraint is |a| + ‖b‖₁/√3 ≤ 1, so a single spatial axis attains
the maximum √3 in amplitude. Losing one vertex leaves an intact
tetrahedron, giving factor at most four. If the lost sign vector
is s, take a = 1/2 and b = √3 s/2. This is feasible and attains
amplitude two in the lost direction. Losing a whole face leaves
the opposite face in an affine plane and destroys every finite bound.

### Achieving the maximum possible number of tolerated losses

For every d ≥ 3 take any N ≥ d distinct positive rational parameters t.
Set z = (t,t²,…,t^(d−2)), h = ‖z‖² and use spatial directions

    u(t) = (2z, 1−h)/(1+h).

These have norm one. **Every d surviving rows span**, so any N−d
losses still allow a finite bound, and one more loss cannot be
tolerated by any N-ray design. To see this, clear denominators and
combine the time and last columns. The resulting columns evaluate
1,t,…,t^(d−2),h. A dependence with zero coefficient of h is
excluded by polynomial degree. Otherwise h agrees with a polynomial
of degree at most d−2 at d positive points. Repeated Rolle gives
a zero of the (d−1)st derivative of h between them. This derivative
is strictly positive there since h = Σ_{j=1,…,d−2} t^(2j).

For d = 4 the cleared determinant in the original column order is
−8 (Σ tᵢ) ∏_{i<j}(tⱼ−tᵢ), by subtracting the first column from
the last and reducing t⁴ modulo ∏(t−tᵢ). The script checks all 495
quadruples drawn from 1 through 12. The general proof guarantees
finiteness only. Clustering the parameters can give arbitrarily
large factors, as a covector vanishing at the limiting ray can be
rescaled by the reciprocal of its largest absolute sample value.

## What small waste does not control

Even arbitrarily small normalized waste on every ray need not give
one approximately valid cosmological constant under the stated
algebraic Bianchi hypothesis. Use two points, c = 1 (choose ħ = 2π
and s = 1), R = I and

    T(x) = I + f(x)η + ε e₁e₁ᵀ,    f(0) = 0, f(1) = M > 0,

where e₁ is spatial and ε > 0. Choose crossings as before. Waste
is εu₁² on normalized rays. The Bianchi implication is satisfied
vacuously. If αT−R were proportional to η, comparing spatial
diagonals 1 and 2 would force αε = 0, impossible since −I is
not proportional to η. For any proposed Λ the spatial diagonal 2
of R−½ tr(ηR)η + Λη − T differs by M between the two points.
Thus the maximum absolute entry over both points is at least M/2.

This last example concerns the exact conditional field in the cited
structure. A quantitative conservation or geometric hypothesis could
exclude it. It is not a counterexample to the Lean equivalence or a
claim about solutions of differential field equations.
