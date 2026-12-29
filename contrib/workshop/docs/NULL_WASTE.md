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

## What exact conservation adds on a periodic flat domain

Here is one way to strengthen the hypothesis in the last example.
Keep d ≥ 3, m = d−1 and c = ħs/(2π). Use a **static** field on
the unit spatial torus ℝ^m/ℤ^m with probability volume. Form

    B = T/c − R + ½ tr(ηR) η,      λ = tr(ηB)/d,      E = B − λη.

Then the desired equation is B = Λη. Assume the symmetric field B
is smooth and add the distributional conservation law

    Σ_{i=1,…,m} ∂ᵢ Bᵢⱼ = 0     for every column j = 0,…,m.

These are constant-frame derivatives and the sum omits the time
coordinate. This extra assumption is separate from the core's
conditional `bianchi`. For an actual flat metric R = 0 this is
static stress-energy conservation. No curved-space estimate is
inferred here.

Suppose 0 ≤ q(u) ≤ ε on all normalized rays at all points. Use
Frobenius norms for tensors. With δ = ε/c and Λ the spatial mean
of λ, we have

    ‖E‖∞ ≤ √(floor(d²/4)/d) δ,
    ‖B−Λη‖₂ ≤ √d ‖E‖₂,
    ‖B−Λη‖ₚ ≤ C_d p δ                            (2 ≤ p < ∞),
    ‖B−Λη‖∞ ≤ C_d log(2+K) δ                      (bandwidth K).

Here bandwidth K means Fourier support in maxᵢ |nᵢ| ≤ K.
The first two constants are separately sharp. For fixed dimension
the orders p and log(2+K) are sharp even allowing the best constant
Λ in each norm. There is no bandwidth-free uniform bound. The
simplex or surviving-ray estimates above can supply ε from
finitely many tests under the all-ray second law.

### Pointwise and mean-square estimates

For δ > 0 write B/δ in blocks with time entry a, mixed entries b
and spatial block C−aI. Its normalized null values are in [0,1]
since kᵀB k = q(u)/c. In an orthonormal eigenframe of C, testing
opposite directions gives 0 ≤ zᵢ ± 2bᵢ ≤ 1 for its eigenvalues zᵢ.
Hence 4bᵢ² ≤ min(zᵢ,1−zᵢ)² ≤ zᵢ(1−zᵢ). Since E is the orthogonal
remainder after projection onto η,

    ‖E‖²/δ² = Σ zᵢ² + 2‖b‖² − (Σ zᵢ)²/d
             ≤ ½Σ(zᵢ²+zᵢ) − (Σ zᵢ)²/d.

The right side is convex in each variable, hence maximized at
a vertex of [0,1]^m. With r ones its value is r(d−r)/d.
A constant field with C a rank-floor(d/2) projection and b = 0
attains the maximum. If δ = 0, E vanishes by the null-cone identity.

For a nonzero spatial frequency n put v = (0,n/|n|). Then B̂ v = 0
by conservation and symmetry, so

    λ̂ = −vᵀ Ê v,     |λ̂|² ≤ (1−1/d) ‖Ê‖².

Indeed Ê is orthogonal to η, and the squared norm of the projection
of vvᵀ off η is 1−1/d. Parseval and orthogonality give the second
bound, including the zero frequency where the scalar remainder
vanishes. The mean Λ is the least-squares optimum. For sharpness
take B = f(x₁)(e₁e₁ᵀ−η), e₁ spatial and f a nonnegative pulse
bounded by one. The null cost divided by c is f u₁². Equality in
the frequency bound holds at every nonzero frequency. For

    f(x₁) = |Σ_{j=0,…,K−1} exp(2πi j x₁)|² / K²,

the Fourier coefficients are (K−|n₁|)/K² for |n₁| < K. Thus the
squared transfer ratio is d − (d−1) 3K/(2K²+1), tending to d.

### Controlling large excursions

Here are details of the multiplier estimate for λ−Λ. It suffices
to treat one entry with Fourier symbol nᵢnⱼ/|n|² away from zero
and value zero there. Call the operator T₀. Use a smooth radial
cutoff χ, one up to radius one and zero from radius two. Split
the symbol at n ≠ 0 with factors

    χ(n/2ʲ) − χ(n/2^(j−1)),      j = 0,1,2,…

which sum to one on the nonzero integer lattice. The jth kernel
is the periodization of 2^(jm) ψ(2ʲ x), with ψ the inverse Fourier
transform of the smooth compactly supported annular symbol at
scale one. Integrating the periodization gives the specified Fourier
coefficients. Repeated integration by parts gives rapid decay of
ψ and its derivatives. Thus the L¹ norms of the kernels are uniformly
bounded. Only O(log(2+K)) scales act on frequencies up to K, giving
the uniform estimate.

For completeness a mean-oscillation argument removes the bandwidth
from every finite-p bound. Let g = T₀ f, ‖f‖∞ ≤ 1. Each kernel
gradient is bounded by C_d 2^(j(m+1))(1+2ʲr)^(−m−2), with r the
distance to zero on the torus, by summing the rapidly decaying
translates. Summing first below and then above 2ʲ = 1/r gives a
bound C_d r^(−m−1) on the total gradient away from zero, uniform
also for partial sums.

On any cube Q of side l from the dyadic subdivision, split f into
the part within 4√m l of the center and the rest. For the near part
the average absolute output on Q is bounded by C_d via Cauchy–Schwarz,
since T₀ has L² norm at most one and the input volume is ≤ C_d |Q|.
For the far part compare to the output at the center. On each
successive doubled annulus at radius r the difference costs at most
C_d l/r by the gradient bound. Sum the geometric series. These
arguments apply to finite partial sums, which converge in L². Thus
the average of |g−g_Q| on each cube is bounded by some D depending
only on dimension, where g_Q is the cube average.

Within Q select maximal dyadic subcubes on which the average of
|g−g_Q| exceeds 2D. Their total volume is at most |Q|/2, and
their means of g differ from g_Q by at most 2^(m+1) D by testing
their parents. Outside them the pointwise difference is at most
2D almost everywhere by differentiation. Iterate from the full
torus, whose mean is zero. After n selections the surviving volume
is ≤ 2^(−n), and elsewhere |g| ≤ (n+1)2^(m+1)D. Integrating this
exponential tail gives ‖g‖ₚ ≤ C_d p for p ≥ 2. Apply to the
spatial entries of E after normalization and sum the finitely many
terms in the formula for λ̂. This proves the third estimate.

### Conserved examples with logarithmic growth

For J ≥ 1 put nested shells [rⱼ,2rⱼ] around the origin with
rⱼ = 2^(−j)/8, j = 1,…,J. Let F(r) equal φ(r/rⱼ) on each
shell and zero elsewhere, where φ(t) = t(t−1)(2−t) on [1,2].
Then 0 ≤ F ≤ 1/2. For u = x/r in the ball, put

    p(r) = −(m−1) ∫_r^∞ F(s) ds/s,       ρ(r) = 1/2 − p(r),
    B₀₀ = ρ,    B₀ᵢ = 0,    B_spatial = pI + F(I−uuᵀ).

Off the ball and at the origin take the anisotropic term zero.
These continuous periodic fields are weakly conserved since
p′ = (m−1)F/r cancels the divergence of F(I−uuᵀ) and there is
no jump at any boundary. For every unit spatial direction v,
the null value is 1/2 + F(1−(uᵀv)²) in [1/2,1]. The energy
density ρ dominates the absolute spatial eigenvalues |p|,|p+F|.
Each shell contributes (m−1)/6 to −p at every smaller radius,
since ∫₁² φ(t) dt/t = 1/6. Thus ρ is 1/2 + J(m−1)/6 inside the
innermost ball while its mean stays bounded independently of J
by summing the shell contributions times O_d(2^(−jm)).

To get smooth fields of bandwidth K, convolve all components with
the product of m Fejér kernels of order K+1. These are positive
averages, preserving conservation, mean, the ray bounds and
ρ ≥ ‖B_spatial‖op. In one coordinate the mass outside distance
a ≤ 1/2 from zero is at most C/((K+1)a), by integrating the
bound 1/(4(K+1)t²) on |t| ≤ 1/2. Thus K = ceil(C_d 2^J) for a
large enough fixed constant puts at least half the product mass
within radius r_J/2 of zero. On that same ball the smoothed ρ
is at least 1/2 + J(m−1)/12.

For every constant Λ the time entry of B−Λη is ρ+Λ. Its Lᵖ
norm is at least ½‖ρ−mean(ρ)‖ₚ by subtracting the mean and
using the triangle inequality. The high ball has
volume comparable to 2^(−Jm). For large J the resulting lower
bound is c_d J 2^(−Jm/p), including p = ∞. Taking J comparable
to p proves the finite-p order. For uniform error take the largest
J allowed by K. This proves the logarithmic order and rules out a
bandwidth-free estimate even for smooth conserved fields.

**Realization in the core.** In all examples take R = 0, T = cB
and choose crossings of entropy zero in a common state via
`Crossing.every_amount`. The Bianchi implication holds since if
a scalar multiple of T equals a function times η, conservation makes
that function constant. For positive entropy in the algebraic model,
instead take R = I and T = c(B + I − ½ tr(η) η). This leaves B
unchanged and permits entropy s‖k‖² on every nonzero null ray.
The same divergence argument applies. The latter choice does not
identify I with the Ricci tensor of a flat metric.

Run `python3 -B checks/verify_waste_conservation.py` for rational
checks of the projection estimate, Fourier pulse ratios and shell
divergence and energy inequalities. The bounds, sharpness arguments
and conservation hypothesis here are separate from the Lean result.
