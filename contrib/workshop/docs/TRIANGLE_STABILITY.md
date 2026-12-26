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

## Shared snapshots and the cost of reading them

Keep the same testing problem, now with 0 < Δ ≤ ε/2. A snapshot is
one independent draw of the entire phase array. One read returns one
matched product from that draw. Fix the sets of reads in advance,
allowing randomization, with at most b reads per snapshot. Let

    B = min(b,n²),    H = ε Δ⁻² log(n³/δ),    b ≥ 1.

Up to absolute constants the optimal snapshot count is **n³ H/B^(3/2)**
and the optimal total read count is **n³ H/√B**. One schedule attains
both. At b ≥ n² this gives order H independent draws with order n²
reads per draw. The snapshot lower bound there holds even for adaptive
access to the full edge arrays. The read lower bound below concerns
fixed schedules only. As before, off-wire means can all be zero.

### Upper bounds by local reconstruction

Partition each label set into groups of at most
s = max(1,⌊√(B/3)⌋), using ⌈n/s⌉ groups. For each product of three
groups read the anchored faces, with one anchor per group. The same
cube cancellation holds with three different anchors. The cost is
at most 3s², or one when s = 1. Reconstruct all matched products in
this box on that draw. Repeat each box on ⌈40H⌉ independent snapshots.
The single-triple Bernstein bound and a union bound suffice regardless
of dependence within a snapshot. There are O(n³/B^(3/2)) boxes.

### Lower bounds by a hidden parity

With probability 1−ε all edge signs are +1. On the remaining active
draws use independent uniform signs on the 3n² edges under the null.
Under alternative h tilt the active law by the density

    1 − λ D(h),    λ = Δ/ε ≤ 1/2.

Distinct triple products are orthogonal sign characters. Thus all null
deficits are ε, only h changes, and its deficit becomes ε+Δ. Independent
vertex signs as above preserve all matched answers and eliminate
off-wire means. We can even reveal the activation flags. For full-array
lower bounds reveal the original signs and the independent masks too.

Represent each triple by its three-edge incidence row over the binary
field. On active draws the conditional expectation of D(h) given the
chosen signs of products is D(h) when its row is in the queried span,
and zero otherwise. In the first case multiply the corresponding answers.
In the second, flipping along a vector orthogonal to the span but
pairing to one with h preserves the transcript and swaps the sign.

How many triples can one set of r reads expose this way? Each of the
three edge projections of the exposed triples has at most r elements,
since a fresh edge cannot occur in a row sum. Write U,V,W for the
zero-one matrices of these projections in cyclic order. The number
exposed is at most

    tr(UVW) ≤ ‖U‖F ‖V‖F ‖W‖F ≤ r^(3/2),

by Frobenius Cauchy–Schwarz and submultiplicativity. It is also at most
n³. Consequently the sum of exposure counts Tₕ over all locations
is at most C = min(number of snapshots × B^(3/2), total reads × √B),
using worst-case budgets. For full-array access simply use C equal
to n³ times the snapshot count.

Put K = ελ². On exposed snapshots the observable likelihood ratio is
1 on inactive draws and 1−λD(h) otherwise. Its null second moment is
1+K. On unexposed snapshots it is identically one. For h ≠ g the null
expectation of the product of their ratios is one, even if both are
exposed, by orthogonality. Independence across snapshots gives the
same cross moment for the complete transcript conditional on the seed.
No independence between different locations is needed.

The null-to-alternative divergence per exposure is
−ε log(1−λ²)/2 ≤ K. The verdict bound above forces
C ≥ n³ log(1/δ)/(4K). Conditional on each seed, at least 3n³/4
locations have Tₕ ≤ 4C/n³. Their uniform mixture has chi-square
divergence at most (exp(4CK/n³)−1)/(3n³/4) by the cross moments.
The same heavy-location and total-variation argument gives
C ≥ n³ log(1+3n³/16)/(4K). This proves both rates. An adaptive
observer of whole arrays can always be simulated from the fixed
sequence of full draws, so the latter lower bound applies there too.

### One dependent observation model

Suppose the first snapshot has the target law and at each subsequent
tick an independent visible flag refreshes the whole array with
probability γ in (0,1]. Otherwise the old array is repeated. With
full snapshots, the optimal fixed observation horizon is **Θ(H/γ)**.
Put H′ = ε Δ⁻² log(2n³/δ).
For the upper bound wait for ⌈40H′⌉ fresh arrays. Taking ⌈100H′/γ⌉
additional ticks makes the probability of too few refreshes at most
exp(−100H′/8) ≤ δ/2 by the binomial lower-tail bound. The Bernstein
error for the fresh arrays is at most δ/2 by the union bound.

For the lower bound, condition on the flags. The independent draw
count at horizon T is R = 1+Binomial(T−1,γ). Repeated arrays add no
information. Null-to-alternative divergence is at most K E R and
the uniform mixture chi-square divergence equals

    ((1+K)(1+γK)^(T−1)−1)/n³,

by averaging the second moments. The same verdict and variation
bounds force 1+(T−1)γ of order at least H, hence T = Ω(H/γ)
(the initial one is absorbed since K ≤ 1/64 and δ ≤ 1/4).
This models observed refreshes only. A general physical trajectory
need not have such a mechanism.

### Hidden transitions and a stationary Markov bound

Keep the full-snapshot testing problem with 0 < Δ ≤ ε/2 ≤ 1/32
and H as above. Suppose the observable arrays are measurable functions
of a stationary Markov chain with invariant law π and transition P.
Assume a known γ in (0,1] with

    ‖Pf‖₂ ≤ (1−γ) ‖f‖₂   whenever Eπ f = 0.

The norm is in L²(π). The optimal worst-case horizon over this class
is **Θ(H/γ)**. Neither the states nor transition flags need be
observed. No reversibility is required. The independent refresh model
has P = (1−γ)I + γΠ with Π projection onto constants. Its lower bound
even with the flags revealed therefore still applies. The upper bound
uses only the anchored matched products on retained ticks, since the
cube identity reconstructs the full matched array pointwise.

**A single block.** For a fixed triple let X = 1 − Re D and μ = Eπ X.
At lag k the covariance is bounded in modulus by (1−γ)^k Var X
by centering and Cauchy–Schwarz. Hence the variance of an average
over L consecutive ticks is at most 2 Var X/(γL) ≤ 4μ/(γL).
Use threshold ε+Δ/2 and take L = ⌈1536 ε/(γΔ²)⌉.
On either promised side Chebyshev bounds the probability of a wrong
vote by 1/64. Indeed μ divided by its squared distance to the
threshold is at most 6ε/Δ², with the maximum on the high side at
ε+Δ. Intermediate triples need no bound.

**Many blocks.** Use an odd number m ≥ log₂(n³/δ) of blocks, rounding
up to the next odd integer. Leave at least 2g transitions from the last
tick of a block to the first of the next, with g = ⌈log(64)/γ⌉
using natural log. Reject if any triple has a strict majority of
high votes. To control dependent errors, for the fixed triple write

    Af(x) = E[1{wrong block vote} f(S_last) | S_first = x].

Here S denotes the hidden state. Conditional Jensen and stationarity
give ‖A‖ ≤ 1 and ‖ΠAΠ‖ ≤ 1/64. Since ‖P^g − Π‖ ≤ 1/64,
subtracting ΠAΠ in two steps gives ‖P^g A P^g‖ ≤ 3/64.

For any specified k blocks the probability all k votes are wrong
is the matrix element between constant ones of k copies of A
separated by the appropriate transition powers. This follows by
conditioning at each block boundary. Pad the outside with g transitions
at each end, which preserves the matrix element by stationarity and
P1 = 1. Group g transitions on each side of every A. The remaining
transition powers are contractions, giving probability at most
(3/64)^k. A union bound over subsets bounds majority error by
2^m (3/64)^(m/2) ≤ 2^(−m). Union over triples in the low case,
or use just one violating triple in the high case. The horizon is
at most m(L+2g), as required. This bound uses joint path control
beyond the covariance estimate for a single block.

### Why pairwise independence does not suffice

Take independent uniform U,V on the unit circle in additive coordinates
and let Zₜ = U+tV modulo one at integer ticks. This process is stationary
by translation of U conditional on V. At distinct ticks s,t, Zₛ is
uniform independent of V, and (t−s)V is uniform, hence Zₛ and Zₜ
are independent. Put B,C identically one and every A edge equal to
−1 on Zₜ in [0,(ε+Δ)/2), +1 otherwise. Every deficit equals ε+Δ.
Compare with the low process having all original edges +1. Both
can use independent fresh vertex masks at each tick for zero off-wire
means and pairwise independent arrays.

On U in [1/4,1/2) and V in [0,1/(4T)), ticks 0 through T−1
all have original edges +1. This event has probability 1/(16T).
Even with full edges the conditional transcript then has exactly the
low law, since the masks are independent. A tester with low-case
error at most δ must therefore miss with probability at least
(1−δ)/(16T). Thus for fixed n, ε and Δ the required horizon can
grow at least as 1/δ despite independence of every pair of snapshots.
This example does not assert that any specific physical flow has
either dependence structure.
