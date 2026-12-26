# Sharp stability for triangle phases

This extends the [anchored recovery proof](https://github.com/theisegoria/nine-fourths/blob/488fa6fb3b2fe4656e022c6a0cb2be83d48c5d3a/contrib/workshop/lean/mathlib/Unification/TrianglePhases.lean#L76-L100)
for [#415](https://github.com/todd866/nine-fourths/issues/415). The target is
[triangleWireTensor](https://github.com/todd866/workshop/blob/dd89ff7b1537c5123b92a3b954649188736da953/lean/mathlib/Unification/TripodRecord.lean#L132-L138).
This is a written proof. Run `python3 -B checks/verify_triangle_stability.py`
from the Workshop root for independent exact checks.

## Two sharp bounds

Take measurable unit complex arrays A, B, C on the same probability space.
Write D(i,j,k) = A(i,j) B(j,k) C(k,i). Fix one anchor o. Suppose every D
with at least one index o satisfies Re E D ≥ 1 − ε, with 0 ≤ ε ≤ 2.
Put α = arccos(1 − ε). No independence is required.

* Every matched triple satisfies
  **1 − Re E D ≤ 1 − cos(min(7α, π)) ≤ 49ε**.
  The first bound is attained at every ε for n ≥ 2.
* Reconstruct vertex phases below. If the expected joint product ratio
  for a particular off-wire entry has modulus at most η in [0,1], the
  actual entry has modulus at most **cos(max(0, arccos η − 7α))**.
  In particular, orthogonal joint products give **sin(min(7α, π/2))**.
  The bound for each η is attained at every ε for n ≥ 2. At η = 0
  the example has all joint products orthogonal.

These are population means under a common law. They require no specific
flow or time window. The deficit measures the real part. A phase of
constant modulus one can have a nonzero deficit.

## Proof

For unit phase functions use the angle
d(F,G) = arccos Re E(F conjugate(G)). This is the unit-sphere angle
in real L², modulo equality almost everywhere. For angles a and b to
a common unit vector, projecting onto that vector and applying
Cauchy–Schwarz to the two remainders bounds the mutual inner product
below by cos a cos b − sin a sin b. This proves the triangle inequality
when a+b ≤ π, and otherwise it is automatic. Multiplication by the same
phase and simultaneous conjugation are isometries. Thus angles to 1
add as an upper bound for a product, including inverse factors.

The alternating product around each cube cancels edge by edge. In detail,

    D(i,j,k) = D(i,j,o) D(o,j,k) D(i,o,k) D(o,o,o)
               / (D(o,j,o) D(i,o,o) D(o,o,k)).

This gives the first angular bound. Also
‖D−1‖₂² = 2(1−Re E D). Telescoping the seven factors and using the
L² triangle inequality gives the linear bound 49ε for the deficit.
Equivalently the sharp envelope is ≤ 49ε by the same chord inequality
for seven equal angles capped at π.

Use the original recovery formulas

    u(i) = 1/C(o,i),   v(j) = B(j,o),   w(k) = C(k,o) u(o).

Divide each observed edge by its reconstructed quotient. Direct cancellation gives

    A(i,s) / (u(i)/v(s)) = D(i,s,o),
    B(j,t) / (v(j)/w(t)) = D(o,j,t) / D(o,j,o),
    C(k,r) / (w(k)/u(r)) = D(r,o,k) D(o,o,o) / (D(r,o,o) D(o,o,k)).

Consequently the product F on these three edges is within angle 7α of
G = u(i)v(j)w(k) / (u(r)v(s)w(t)). For a unit constant z in the direction
of E F (arbitrary if zero), d(G,z) ≥ arccos η while d(F,z) = arccos |E F|.
The reverse triangle inequality gives the second bound. Each of the seven
angles may instead be bounded separately for unequal errors, cancelling
repeated factors first.

## Equality examples

Write x, y, z for the indicators that i, j, k differ from o.
Let σ be a fair sign and q = exp(i σ θ). Take

    a(i,j) = q^(1 − 2x − 2y + 4xy),
    b(j,k) = q^(−2z + 4yz),
    c(k,i) = q^(4zx).

The exponent of abc is 1, −1, 1, 7 as the number of nonanchor labels
runs from zero to three. Thus all tested means are cos θ. Taking
θ = min(α, π/7) attains the first bound. As θ tends to zero the deficit
ratio tends to 49. This example also works if the hypothesis is strengthened
to |1 − E D| ≤ ε.

For the second example take labels 0 (anchor) and 1. Put β = arccos η
and θ = min(α, β/7). Take another independent fair sign τ. Multiply
a,b,c by U(i)/V(j), V(j)/W(k), W(k)/U(i), respectively, where

    U(0) = τ exp(−i σ β),    U(1) = 1,
    V(0) = 1,                V(1) = τ.

Take all remaining U, V and W to be independent fair signs independent
of σ and τ. The matched products are unchanged. Since c(0,i) = b(j,0)
= c(k,0) = 1, reconstruction gives U,V,W up to the common pointwise
factor 1/W(0). This cancels in joint ratios.

Among the four U(i)V(j) products on these two labels, the values are
τ exp(−i σ β), exp(−i σ β), 1 and τ. For distinct pairs, the mean
of their ratio is zero or cos β. A differing extra label or a differing W
index gives zero by an independent sign. With equal extra labels the
common factors cancel, and distinct remaining single labels are
orthogonal. Thus every off-diagonal joint correlation has magnitude
at most η, including exact orthogonality when η = 0.

Use edges (0,0), (1,1), (1,1). Their residual exponents are 1, 2 and 4.
The joint ratio is exp(−i σ β), so the observed product has mean
cos(β − 7θ). This attains the stated bound, including the plateau at 1.
Hence a uniform linear bound in ε for off-wire leakage is impossible
even with exact orthogonality of the reconstructed products. Without
orthogonality, constant edges already give leakage one at zero error.

The geometry of the three edge arrays is assumed throughout. No tensor
rank or physical scaling law follows from the stability estimates alone.

## Optimal test budget, including adaptive choices

Suppose n ≥ 2. A tester can query at most m matched means and must
accept whenever all its queried means have real part at least 1 − ε.
It may choose the next triple deterministically from the previous complex
answers. For each tester take the worst possible **maximum matched
deficit** over accepted phase arrays. The minimum of this quantity over
testers is exactly

| Query budget | Best worst deficit |
| --- | --- |
| m < n³ − (n−1)³ | 2 |
| n³ − (n−1)³ ≤ m < n³ | 1 − cos(min(7α, π)) |
| m ≥ n³ | ε |

Here a query returns the population mean. The same table holds for a
pass rule |1 − E D| ≤ ε. The constructions below even allow the tester
to know **every off-wire mean is zero**.

The upper bounds follow from unit modulus, the anchored tests and
testing all triples, respectively. For the first lower bound follow the
all-ones transcript. By the [sign lower bound](https://github.com/theisegoria/nine-fourths/blob/488fa6fb3b2fe4656e022c6a0cb2be83d48c5d3a/contrib/workshop/lean/mathlib/Unification/TrianglePhases.lean#L243-L306),
fewer than n³ − (n−1)³ matched tests admit constant edge signs giving +1
on every query and −1 somewhere else. Indeed the signs on the anchored
faces can be prescribed independently. Two different prescriptions
must agree on the smaller set of queries after extension. Taking their
quotient gives the required signs. The tester follows the same path.

For the middle row, follow the constant transcript cos θ with
θ = min(α, π/7). Choose any omitted triple (I,J,K). In the first equality
example above **replace** the three indicators by

    x = [i = I],    y = [j = J],    z = [k = K].

Only the omitted triple has exponent 7. Every other triple has exponent
±1 and hence exactly the announced mean. This constructs a single fixed
law realizing the entire transcript, so adaptivity cannot help. For the last
row a common phase exp(i σ α) on all A edges, with B and C constant one,
gives deficit ε everywhere.

Finally multiply every edge by a vertex quotient as in the second example,
now using fresh independent fair signs for all vertices in the three
separate lists. They cancel identically on matched products. Every unmatched
product contains a sign appearing once, independent of the initial law,
so its expectation vanishes. Thus the obstruction persists even when
all off-wire entries already equal the target. It concerns worst-case
certification under the specified pass rule. Randomizing the choice of queries gives a different guarantee.

## Randomized detection with exact means

Let L = 1 − cos(min(7α, π)), assume 0 < ε < 2, and fix a threshold
ε ≤ h < L. Promise that some matched deficit is strictly greater than h.
With 0 ≤ m ≤ n³ queries, the largest guaranteed probability of detecting
a failed test is exactly **m/n³**. The law is fixed before the random
choices. The tester rejects when a queried mean fails the pass rule.

Sampling m distinct triples uniformly detects any particular violating
triple with probability m/n³. Conversely choose the exceptional triple
uniformly in the middle-row construction. For any fixed random seed,
the path with constant answers contains at most m distinct queries.
Until the exceptional triple is queried the answers follow that path.
Hence the probability of hitting the exception, averaged over its
location and the tester's seed, is at most m/n³. Some fixed location
therefore has detection probability at most m/n³. The same argument
works for the complex-distance pass rule because the exceptional mean
is real. The restriction h < L matters. At h ≥ L, the anchored frame
already detects every promised violation with certainty.

This concerns randomized selection of exact means. No assertion about
estimating an individual expectation from finitely many samples is needed.

## Fresh samples and the value of adaptivity

Let N = n³ and n ≥ 2. In one query choose one matched triple and
observe its **complex product** on a fresh independent draw from the
same law. The tester sees neither the edges nor other entries on that
draw. For 0 < Δ ≤ ε ≤ 1/16 and 0 < δ ≤ 1/4 distinguish

* every matched deficit at most ε, from
* some matched deficit at least ε+Δ.

Require both error probabilities at most δ. Up to absolute constants,
the optimal worst-case number of queries is

| Choice of triples | Budget |
| --- | --- |
| Adaptive | N ε Δ⁻² log(1/δ) |
| Fixed in advance, possibly randomized | N ε Δ⁻² log(N/δ) |

The bounds hold even if all off-wire means are promised zero. They do
not cover shared samples, simultaneous access to a whole array, or
dependent observations along a single trajectory.

### Upper bounds

For each observation let X = 1 − Re D. Then 0 ≤ X ≤ 2 and
Var X ≤ 2μ for μ = E X. Keep a triple when the batch average is at
least ε+Δ/2. On either promised side of the threshold its probability
of wrong classification after b draws is at most

    exp(−b Δ²/(40 ε)).

Indeed the one-sided Bernstein inequality gives exponent at least
b s²/(4μ + 4s/3) for distance s to the threshold. On the low side
μ ≤ ε and s ≥ Δ/2. On the high side μ = ε+Δ/2+s and the ratio
increases with s, so substitute Δ/2 and μ = ε+Δ ≤ 2ε. A union bound
with per-triple risk δ/N gives the fixed design.

For the adaptive design start with all triples. At round r ≥ 1 set
pᵣ = δ/2^(r+1). Take ⌈40 ε Δ⁻² log(1/pᵣ)⌉ fresh samples per survivor
and keep only those passing the threshold. If more than half survive,
immediately declare a violation. If none survive, declare the low case.

Under the low hypothesis, conditional on any history the expected
surviving fraction is at most pᵣ. Markov bounds early rejection by
2pᵣ. Under the high hypothesis fix one violating triple. Missing it
requires discarding it in some round, of conditional probability at
most pᵣ while active. Summing gives the claimed risks without any
promise on intermediate means. Every continuing round halves the
population, so the sample cap follows by summing N/2^(r−1) times
the batch size. This is a deterministic cap, including on atypical data.

### A hidden alternative with common support

Use a fair sign to choose q = (12 ± 5i)/13. Write d = 1/13 and
e = 1 − Re(q⁷) = 121066009/62748517, so 1 < e < 2.
Under the null take a common matched product equal to 1, q or q⁷
with probabilities 1−a−b, a, b where

    b = ε/4,     a = (ε−be)/d,     ρ = Δ/(e−d).

These are valid since 13ε/2 < a < 13ε and ρ < 2ε. Put the common
phase on every A edge and take B,C constant one. To hide a violation
at location h, replace mass ρ of the q component with the indicator
edge construction above for h. Its output is q⁷ at h and q or its
conjugate everywhere else. Fairness gives exactly the same single-query
law elsewhere. At h the probabilities change to 1−a−b, a−ρ, b+ρ.
The null deficit is ε and the exceptional deficit is ε+Δ. As above
independent vertex signs can erase every off-wire mean.

Let P and Q be the null and exceptional single-query laws. The two
signs in each nonconstant component are equiprobable and the three
supports disjoint. Both chi-square divergences are at most
K = 20 Δ²/ε. Indeed they are ρ² times either 1/a + 1/b or
1/(a−ρ) + 1/(b+ρ), each sum at most 5/ε. This also bounds both
relative entropies by log x ≤ x−1.

### Lower bounds

Include the random seed in the transcript. Under the null let Tₕ
count queries of h. The chain rule for relative entropy from null to
alternative h gives E₀ Tₕ times KL(P‖Q), since other answers have the
same law. One may pad a stopped transcript with deterministic blanks.
By data processing to the verdict this is at least

    (1−2δ) log((1−δ)/δ) ≥ ¼ log(1/δ).

Summing over h proves the adaptive lower bound.

For a nonadaptive budget m, condition on the seed and choose h uniformly
independently. At least 3N/4 locations receive at most 4m/N samples.
Mix the alternatives uniformly on these light locations. Under the
null their likelihood ratios are independent with mean one and second
moments at most (1+K)^(4m/N). Thus the light mixture's chi-square
divergence is at most (exp(4mK/N)−1)/(3N/4). Total variation is at
most half its square root. The full uniform mixture is within this
bound plus 1/4 of the null, since the heavy locations have mass at
most 1/4. The bound survives averaging over seeds, whereas the required
verdict probabilities differ by at least 1−2δ ≥ 1/2. Consequently

    m ≥ N log(1+3N/16)/(4K).

Combine this with the adaptive lower bound to obtain the second row.
The probability inequalities prove the rates. The exact regressions
check the phase laws, divergences and mixture identity on finite cases.
