# A lower bound at every noise level for arbitrary adaptive offsets

Use the [spherical observation model](SPHERE_ADAPTIVE.md). The
state W is an unrestricted traceless skew-Hermitian N by N matrix.
The three answers are Q(W), Q(W+d₁), Q(W+d₂), each corrupted by
an adversarial error of Frobenius norm at most ε. Each offset
has Frobenius norm at most M and may depend deterministically on
the preceding noisy answers. No regularity is assumed for either
rule or the decoder. For all sufficiently large N and all M,ε>0,
the worst-case error is at least

    c N^(97/82) ε/M.

Since 97/82−7/6=2/123, this rules out the four-evaluation order
even at an individual noise level. The [sharper bounds](SPHERE_ADAPTIVE.md)
give power 55/46 for continuous rules or for ε ≤ M² N^(−37/46).
The present argument leaves a gap of 55/46−97/82=12/943 for
arbitrary discontinuous rules at larger noise. The [last
section](#sharp-order-for-switching-between-finitely-many-continuous-rules)
closes that gap for switching among a bounded number of
continuous policies.

## A sign experiment

Write Q(W)=[L⁻¹W,W] with L the positive Hoppe–Yau Laplacian,
J(d)v=[L⁻¹d,v]+[L⁻¹v,d]. We will construct a finite collection
of physical states V_r **before** knowing the offsets. It has
two properties.

1. For r≠s, [L⁻¹V_r,V_s]=0 exactly.
2. For any pair d₁,d₂ in the budget, a subset S has sum
   V=Σ_{r∈S} V_r with ‖V‖≥c and
   maxᵢ ‖J(dᵢ)V‖ ≤ C M N^(−97/82).

Take δ=c₀ N^(97/82) ε/M and X=δ Σ_r V_r. Run the strategy on
the exact answers at X. For the resulting pair of offsets use
property 2 and set X′=X−2δV. This flips the signs in S.
Property 1 gives Q(X′)=Q(X). At each offset d the two exact
answers differ by −2δJ(d)V, of norm ≤ε for sufficiently small
absolute c₀. Thus the exact transcript at X is feasible at X′,
even if either rule is discontinuous. At least one state error
is ≥δ‖V‖. This uses the absence of a norm constraint on X.

We first construct localized scalar packets and prove property 2
with the [coherent quantization](SPHERE_TWO_PROBES.md#spin-quantization-and-a-uniform-commutator-estimate).
We then perturb the matrices by a negligible amount to ensure
property 1 exactly. Approximate cancellation alone would not
suffice for arbitrary ε.

## Scales and gradient estimates

Set t=N^(−1/41), w=t¹³. Norms of symbols are for probability
area μ on the unit sphere. Unsubscripted matrix norms are
Frobenius, and op denotes operator norm. For a proposed pair,
use [the same stream decomposition](SPHERE_TWO_PROBES.md#reducing-to-two-scalar-stream-symbols)

    L⁻¹dᵢ=i(M/√N) T_{hᵢ}+Hᵢ,high,
    ‖Hᵢ,high‖≤M/N,      ‖hᵢ‖_{H²}≤C.

Smooth hᵢ at radius w as in [(5)](SPHERE_TWO_PROBES.md#constructing-the-packets)
to obtain uᵢ. Write G²=Σᵢ|∇uᵢ|², F={u₁,u₂},
H=maxᵢ osc(uᵢ). Fix a maximal w/8-separated grid with size
comparable to w⁻². At grid point a put gᵢ=∇uᵢ(a), Gₐ=G(a),
Fₐ=F(a), and let sₐ be the smaller singular value of the pair
of tangent rows gᵢ. All gradients can be compared in three-space.
Write Eₐ for the integral of Σᵢ (|∇²hᵢ|²+|∇hᵢ|²) over B(a,w).
Then

    Σₐ Eₐ ≤ C,     ∫_{B(a,w)} Σᵢ |∇hᵢ−gᵢ|² dμ ≤ C w² Eₐ.         (1)

The first bound follows by bounded overlap and the second is
the smoothing estimate. A thin rectangle in normal coordinates
at a, contained in B(a,w/4) and of width b in some direction,
satisfies

    ∫_{rectangle} Σᵢ |∇hᵢ−gᵢ|² dμ ≤ C b w Eₐ.                     (2)

Indeed take coordinates parallel and transverse to the rectangle.
On each transverse segment of the enclosing square [−w/2,w/2]²,
the squared supremum of a component of ∇hᵢ−gᵢ is at most
C/w times its squared L² norm plus C w times the squared L²
norm of its derivative, by the fundamental theorem of calculus
and Cauchy–Schwarz. Integrate over the long coordinate and
use (1) and the derivative bound from Eₐ, including the normal
component of the ambient derivative.

The [large-gradient and level-set argument](SPHERE_TWO_PROBES.md#controlling-large-gradients)
applies for this w. There are two cases.

* If a maximal 4w-separated family in {F=0,G≤L₀} has at least
  R=ceil(t⁻¹²) points, take R and move them to nearest grid
  points. The resulting points are distinct, and their averages
  satisfy

      average Gₐ² ≤ C,       average sₐ² ≤ C t¹².                  (3)

  Indeed compare the smoothed gradients at each original and
  moved center to ∇hᵢ on the intersection of their w-balls,
  of area comparable to w². By (1), also valid off the grid,
  and bounded overlap the sum of squared differences is O(1).
  The original smaller singular values vanish and singular
  values are Lipschitz in the matrix norm.

* Otherwise H≤C w R≤Ct and ∫|F|≤Ct². These are exactly the
  [few-center estimates](SPHERE_TWO_PROBES.md#the-two-cases).
  In detail, the exceptional high-gradient set is covered by
  disks of total radii O(H) and accounts for at most H/2 in
  the scalar range of the function with oscillation H. The
  other critical levels are covered by fewer than R disks of
  radius 4w, each with oscillation O(w). Thus H≤CwR. Now all
  zeros of F are covered by disks of total radii O(t). Merge
  overlapping disks to keep that bound. Their connected
  complement has constant sign. By Stokes' theorem ∫F=0, which
  together with
  ‖F‖₂≤CH gives the stated estimate.

  A positive fraction of the grid then satisfies

      Gₐ ≤ C√t,       |Fₐ| ≤ C t².                                 (4)

  Indeed ∫G²≤(∫G⁴)^(1/2)≤CH. By (1) and
  ‖∇uᵢ−∇hᵢ‖₂≤Cw the sum over the grid balls of the integrated
  squared differences between ∇uᵢ and gᵢ is O(w²). Thus
  average Gₐ²≤Ct by bounded overlap. By bilinearity and
  Cauchy–Schwarz the sum of the integrals of |F−Fₐ| on those
  balls is O(w), including the O(w) change of the sphere normal.
  Hence average |Fₐ|≤Ct² and (4) follows by Markov's inequality.

## A fixed family of thin rectangles

Choose a sufficiently small fixed γ>0. At every grid point use
the following families of packets, all placed in advance. The
columns give the disk radius ℓ, number m of possible angles,
frequency k and amplitude A. Take K a sufficiently large fixed
constant after γ. First choose γ small enough for the disk
packing and the spin correction below, then K, then N sufficiently
large depending only on these fixed constants.

| family | ℓ | m | k | A |
|---|---:|---:|---:|---:|
| High | γ w | ceil(t⁻⁶) | K t⁻¹⁹ | t⁻¹⁰ |
| Low, λ | γ w/λ | λ² | K λ t⁻¹⁴ | λ² |

Here λ ranges over powers of two from 1 through the first one
≥C₁ t^(−1/2), with C₁ large enough for (4). Use a separate
disk for each family, in the normal chart at the grid point.
The sum of their radii is ≤3γ w. They fit disjointly along a
line within radius 10γ w of the grid point. Choose γ so this
lies within w/40. The disks across grid points are disjoint.

Inside each disk use m radial rectangles at angles 2πj/m
for 0≤j<m. With local Cartesian coordinates x along the ray
and y perpendicular to it, measured from the disk center, take

    ℓ/3 < x < 2ℓ/3,         |y| < b=ℓ/(100m).

The rectangles are separated by at least a constant times ℓ/m
within each disk, by their angular spacing. Each is also away
from the disk boundary by a fixed fraction of ℓ. This includes
m=1 where only the boundary condition matters. All distinct
packet supports are thus separated by ≥cγ t¹⁹ for large N.
The constants here can be chosen independent of small γ.

On each rectangle r place a smooth packet

    p_r = A χ(x/ℓ) ψ(y/b) cos(k y),       f_r=−Δp_r/k²,

with fixed real cutoffs supported in the displayed open ranges
after rescaling, equal to one on nontrivial middle intervals.
Extend by zero. In both families kb is bounded below by as
large a fixed constant as desired by choosing K, since
λ²≤C t⁻¹. Thus, with implicit constants allowed to depend on
the fixed choices,

    ‖p_r‖∞+‖f_r‖∞ ≤ C A,
    ‖∂ₓ f_r‖∞ ≤ C A/ℓ,        ‖∂ᵧ f_r‖∞ ≤ C A k,
    ‖f_r‖₂² ≍ A² ℓ b.

For the derivative bounds differentiate the local Laplacian,
whose coefficients and first derivatives are bounded uniformly.
The longitudinal derivative hits only a cutoff or coefficient.
For the lower bound integrate sin²(k y) on the middle intervals
to get ‖∇p_r‖₂²≥c k² A² ℓ b, then integrate by parts against p_r.
In particular ‖f_r‖₂² is comparable to t¹² in the high family
and w² in every low family.

## Selecting the signs after both offsets are known

In (3) select one high packet at each of the R points. In (4)
use the low family with the smallest dyadic λ≥max(1,Gₐ/t)
at each qualifying point, selecting one packet there. The
collection itself contains **all** the alternatives, independent
of which case and directions occur.

Choose the angle so the unit transverse direction n in the
chart has oriented products with the two gᵢ bounded by
C(sₐ+Gₐ/m). This is possible by rotating a minimizing right
singular vector by π/2 and rounding the resulting direction
to the angular grid. In the low case

    Gₐ ≤ λt,       sₐ ≤ C t/λ.

For λ=1 use Gₐ≤t. Otherwise Gₐ>λt/2 and
sₐ≤√2 |Fₐ|/Gₐ. In particular Gₐ/m≤t/λ.

For the selected set S put

    p=Σ_{r∈S} p_r/k_r²,      f=Σ_{r∈S} f_r=−Δp,
    V⁰ = i T_f/√N.

By disjointness and the packet norm estimates ‖f‖₂≍1 and
‖∇f‖₂≤C t⁻¹⁹=o(√N). As in the fixed-probe proof, discard
degrees above √N, of L² norm o(1), and apply the coherent
norm ratio on the remaining degrees. Thus ‖V⁰‖≥c. Also

    ‖p‖∞≤C t²⁸,     ‖f‖∞≤C t⁻¹⁰,      ‖∇f‖∞≤C t⁻²⁹.

We claim ‖{hᵢ,f}‖₂≤C t⁻¹³ for each offset. Replacing ∇hᵢ
by gᵢ on each selected rectangle costs, in squared norm,
at most

    C Σ_{r∈S} A² k² b w Eₐ.

For a high rectangle A² k² b w≤C t⁻²⁶. For low ones
A² k² b w≤C λ³ t⁻²≤C t⁻²⁶. Use (2) and Σ Eₐ≤C.
For the terms with gᵢ, the squared norm is bounded by

    C Σ_{r∈S} A² ℓ b [ k² (sₐ+Gₐ/m+wGₐ)² + Gₐ²/ℓ² ].

Here the direction of the transverse derivative and the surface
normal incur O(w) changes in the chart. In the high family
use (3) and A²ℓb≍1/R. The resulting bound is
C(k² t¹²+w⁻²)≤C t⁻²⁶. In the low families the bracket is
pointwise ≤C t⁻²⁶ since k t/λ=K t⁻¹³, wλ²≤C t and
Gₐ/ℓ≤C t λ²/w≤C/w. The weights A²ℓb sum to O(1).
This proves the claim.

The same commutator estimate [(2) there](SPHERE_TWO_PROBES.md#spin-quantization-and-a-uniform-commutator-estimate)
and the high-stream split give

    ‖J(dᵢ)V⁰‖/M ≤ C [N^(−3/2)(t⁻¹³+t⁻¹⁰)+N⁻²t⁻²⁹+t²⁸/√N]
                 ≤ C N^(−97/82).

The final term uses L⁻¹V⁰=i T_{p−∫p}/√N. This proves property
2 before the small correction.

## From separated supports to exact cancellation

Let P_r=T_{p_r/k_r²}, so i L P_r/√N is the original packet
state. We construct Hermitian P′_r with

    Σ_r ‖P′_r−P_r‖ ≤ N⁻⁹⁰,                                       (5)
    P′_r P′_s=0,        P′_r Sᵢ P′_s=0      for r≠s.              (6)

This step uses only the finite spin space. Write B₀=I and
Bᵢ=Sᵢ/N for the three spin matrices, all of operator norm ≤1.

### Approximating each packet by small spin subspaces

Let ρ=γ² t¹⁹, choosing γ small enough that distinct supports
are separated by at least 20ρ. Cover their union by ρ-balls
centered at a maximal ρ-separated set in that union. Assign
each point to one covering center, breaking ties by a fixed
order, to form measurable cells. Each cell belongs to a single
packet. The number of cells is ≤C γ²/ρ², since their centers
have disjoint ρ/2-balls lying within O(γ w) of the O(w⁻²)
grid points. All constants in this count are independent of γ.

For a cell centered at a, let U be the isometry with columns
the first 1+ceil(Nρ²) spin basis vectors for axis a, counting
down from the highest weight. Write Π_a=UU†. The total number
D of columns over all cells satisfies D≤C γ² N, since
Nρ²=γ⁴ t⁻³→∞. Fix γ small enough that D≤10⁻⁶ N.

For dist(x,a)≤ρ the coherent vector eₓ obeys
‖(I−Π_a)eₓ‖≤C exp(−cNρ²). For dist(x,a)≥8ρ one has
‖Π_a⁺ eₓ‖≤C exp(−cNρ²), where Π_a⁺ is the projection onto
the first 2+ceil(Nρ²) vectors. Indeed in this basis the squared
coefficients have binomial distribution with N−1 trials
and probability sin²(dist(x,a)/2), directly from the spinor
tensor power. Its mean is at most Nρ²/4 in the first case
and at least 5Nρ² in the second for large N. The estimates
follow by the binomial Chernoff bounds. Each Bᵢ maps the first
space into the enlarged one by the spin ladder formulas.
For columns u_j,u_l of cells from different packets, the
8ρ-balls are disjoint, so the coherent identity resolution
gives

    |u_j† Bᵢ u_l|≤C N exp(−cNρ²)         (0≤i≤3).                 (7)

Indeed in the integral N∫(u_j† eₓ)(eₓ† Bᵢ u_l)dμ at least one
factor is exponentially small. No separation of columns from
the same packet is required.

For a cell C in packet r, let P_C=T_{1_C p_r/k_r²}. It may
be replaced by Π_a P_C Π_a with error ≤C N μ(C) exp(−cNρ²)
in Frobenius norm by the first coherent estimate. Summing the
errors gives less than any fixed inverse power of N for large N.

### Making the mixed matrix elements zero

We first give the columns good conditioning while preserving
(7). Successively choose unit vectors r_j so the four vectors
Bᵢ r_j are orthogonal to all B_b u_l and to all B_b r_l for
l<j, where 0≤i,b≤3 and the first condition uses every l.
Require also that their four-by-four Gram matrix be ≥I/32.

For existence of each choice work in the orthogonal complement
of all Bᵢ B_b u_l and preceding Bᵢ B_b r_l. Its projection P
has rank d≥N−32D. Take the sum of an orthonormal basis of
this complement with independent uniform random signs, divided
by √d. For each T=Bᵢ B_b its quadratic form on this unit vector
has expectation tr(PT)/d, differing from tr(T)/N by at most
2(N−d)/d. Its mean square deviation from expectation is ≤2/d,
by expanding the products of signs and using ‖PTP‖²≤d.
The normalized traces form the diagonal matrix with entries
1 and three copies of (N²−1)/(12N²)≥1/16. By Chebyshev's
inequality and a union bound all 16 entries can be within
1/256 of those traces for sufficiently large N, giving the
required Gram bound.

Set τ=N⁻¹⁰⁰ and form the matrix U_* with columns u_j+τr_j.
By orthogonality the horizontal concatenation

    A_*=[B₀U_*  B₁U_*  B₂U_*  B₃U_*]

has least singular value ≥τ/√32. The off-packet matrix
elements in (7) are unchanged. Let off remove the diagonal
blocks indexed by packets, and put

    F(Z)=(off((U_*+Z)† Bᵢ (U_*+Z)))_{i=0}³.

Use the square-sum Frobenius norm for tuples. The real derivative
at zero onto tuples Y of Hermitian matrices with vanishing
diagonal blocks has a linear right inverse R of norm ≤C/τ.
Indeed solve A_*† Z=stackᵢ(Yᵢ/2) by minimum norm, so the
adjoint term supplies the other half. The quadratic remainder
G(Z) satisfies ‖G(Z)‖≤2‖Z‖². By (7), ‖F(0)‖ is smaller than
any fixed inverse power of N. Consequently

    Z ↦ −R(F(0)+G(Z))

maps the closed Frobenius ball of radius τ² into itself for
large N. Brouwer's theorem gives a fixed point, at which
F(Z)=0. Thus every original column changes by at most 2τ and
all off-packet conditions hold exactly.

In each cell replace U by the corresponding corrected columns
U′, using U′ (U† P_C U) U′† in place of Π_a P_C Π_a.
The correction has Frobenius norm ≤C √D τ ‖P_C‖ since
‖U′−U‖op≤2√D τ. As Σ_C ‖P_C‖≤C N by the coherent integral,
summing the corrected matrices within each packet gives (5).
The vanishing off-packet matrix elements imply (6).

### Exact packet states

Finally set V_r=i L P′_r/√N. These are physical states and
L⁻¹V_r differs from iP′_r/√N by a scalar matrix. Since

    L P′_s = 2j(j+1) P′_s − 2 Σᵢ Sᵢ P′_s Sᵢ,      j=(N−1)/2,

(6) gives property 1. By (5) and ‖L‖≤N², every selected sum
differs from V⁰ by at most N⁻⁸⁸. Since ‖J(d)‖≤2M in induced
Frobenius norm, property 2 persists. This completes the
all-noise argument.

## Sharp order for switching between finitely many continuous rules

Fix an integer B≥1 independently of N. Suppose that on every
exact input X the actual pair can be generated by one of B
deterministic policies with continuous offset rules A_b(y),
D_b(y,z), defined on the full answer spaces and valued in
the budget ball. Here y is the first answer, z the second.
The switching decision is arbitrary and can depend on all
answers available when a choice is made. A finite menu at
each query satisfies this hypothesis by taking all ordered
pairs of menu rules. The rules themselves may depend on N,
M and ε.

Then for every ε>0 the worst-case error is at least

    c_B N^(55/46) ε/M.

Thus even discontinuous switching under this hypothesis admits
the [sharp order](SPHERE_POLAR_PAIR.md). Constants and the
threshold for N can depend on B.

Write t=N^(−1/23), w=t⁷ for this section only. For a proposed
B-tuple of offset pairs T=(T₁,…,T_B), apply the [continuous
choice of packets](SPHERE_ADAPTIVE.md#a-continuous-choice-of-packets)
separately to each T_b. Allocate all 6B disk slots per grid point
in advance, with individual radius γ_B w small enough that
their doubled disks are disjoint and contained within distance
w/40 of the grid point. The scalar symbols and streams for
each branch are continuous in its pair of offsets, and all
previous norm bounds hold up to constants depending only on B.
The product of frequency and disk radius still tends to infinity.

To ensure exact cancellation between branches, apply the
[spin subspace correction](#from-separated-supports-to-exact-cancellation)
to the unions of the fixed closed slot disks for each branch,
using cell radius ρ=γ_B² w. Choose γ_B sufficiently small so
distinct branch supports are ≥20ρ apart and the total area
of the ρ-neighborhoods of all slots is as small a fixed
constant as needed. The column count is at most C B γ_B² N
and Nρ² grows as a positive power of N. All cell decompositions
and corrected columns can thus be fixed before T is varied.
The correction is linear in the scalar stream on each branch
and obeys the same negligible error estimate uniformly since
the supremum norms are bounded. Consequently we have continuous
physical states V_b(T_b) satisfying

    c_B ≤ ‖V_b‖ ≤ C_B,     max_{d∈T_b} ‖J(d)V_b‖ ≤ C_B M N^(−55/46),
    [L⁻¹V_b,V_a]=0     for a≠b.

Set δ=c′_B N^(55/46) ε/M. Define

    X(T)=δ Σ_b V_b(T_b),     y(T)=Q(X(T)),
    a_b(T)=A_b(y(T)),        z_b(T)=Q(X(T)+a_b(T)),
    Φ_b(T)=(a_b(T),D_b(y(T),z_b(T))).

This uses the actual second answer at the entire sum X.
Brouwer gives T=Φ(T) on the product of the closed budget balls.
Run the original switching policy on the exact answers for
X=X(T). The resulting offsets agree with T_b for some b
by the hypothesis and fixed-point equation. The state
X−2δ V_b(T_b) has exactly the same baseline velocity and
the differences at those two offsets have norms ≤ε if c′_B
is sufficiently small. Thus even discontinuous switching
follows the same transcript. This proves the lower bound.

In fact the conclusion also allows the actual pair to be
within C M N^(−55/46) of one of the pairs
(A_b(y),D_b(y,Q(X+A_b(y)))) on each exact input X, for
a fixed C, by the uniform upper bounds on ‖V_b‖ and
‖J(d)‖≤2‖d‖. This formulation compares against the
hypothetical second answer of the same continuous policy.

## Verification

Run `python3 -B checks/verify_sphere_signs.py` with SymPy.
The checker uses two nonsteady physical streams at N=13. It
verifies the mixed commutators, the four sign choices, the
exact answer differences at a baseline and two offsets, and
the right inverse and quadratic remainder for complex columns.
It also checks all 16 spin Gram entries and their random-sign
moments on a four-dimensional complex subspace at N=7, and
checks the exponents at the dyadic endpoints. These are exact
algebra and finite examples. The analytic bounds, existence
and fixed-point arguments are written proofs.
