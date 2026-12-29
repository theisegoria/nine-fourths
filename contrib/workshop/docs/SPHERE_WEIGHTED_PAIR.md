# A weighted pair of spherical probes

Use the [same finite-spin model and adversarial noise](SPHERE_TWO_PROBES.md)
on traceless skew-Hermitian matrices. Write P=L⁻¹W and
J(t)W=[L⁻¹t,W]+[P,t]. Norms without a subscript are Frobenius.
For each chosen change t, subtract the baseline Q(W) and the
known Q(t) from Q(W+t) to observe J(t)W with error at most 2ε.

For all sufficiently large N the baseline and two **fixed** changes
admit worst-case state error O(N^(17/14) ε/M). This improves the
[N^(13/10) order](SPHERE_OBSERVATION.md#what-happens-if-we-drop-the-third-mixed-probe)
for deleting the third mixed probe. The order 17/14 is sharp
for the equatorial design below. The [polar pair](SPHERE_POLAR_PAIR.md)
improves this to O(N^(55/46) ε/M), matching the
[universal lower bound](SPHERE_TWO_PROBES.md#lower-bound).
That lower bound holds for all ε > 0 with fixed probes.
The [adaptive extension](SPHERE_ADAPTIVE.md) covers continuous
deterministic offset rules at every ε > 0, and arbitrary
deterministic rules when 0 < ε ≤ M² N^(−37/46).

The design strengthens the two transverse spin commutators near
the equator, where their response is weakest. A matching weight
on the random terms controls the remaining stream directions.

Use zero-based indices. Write w=N^(−2/7), k=w^(−3/2) and

    sⱼ = √((j+1)(N−1−j)),     zⱼ = 2(j+1)/N−1,     R(z)=√(z²+w²),
    r(z)² = 1+w^(1/6) [R(1)^(4/3)−R(z)^(4/3)]/(1−z²),
    qⱼ = sⱼ r(zⱼ).

Use the positive root, extending continuously to ±1.
Allow the two virtual links j=−1,N−1 with zero weights. Let B be
the weighted raising shift with entries B_{j+1,j}=qⱼ. Form the
two skew-Hermitian streams and deterministic vorticity probes

    H₁=(B−B†)/√2,      H₂=i(B+B†)/√2,
    dᵢ=N^(−3/2) L Hᵢ,      a=1+maxᵢ ‖dᵢ‖.

Weight the random probes using the positive diagonal matrix Λ,

    Λⱼⱼ = λⱼ = 1+τ w^(1/6) R(zⱼ)^(−2/3),

with a sufficiently small fixed 0 < τ ≤ 1 specified by the proof.
For independent standard real Gaussian matrices Gᵢ in an
orthonormal basis of **all** skew-Hermitian matrices form tᵢ by
taking the traceless part of

    (ΛGᵢ+GᵢΛ)/(C₁ N).

Here C₁ is a sufficiently large absolute constant. Reject norms
above one. Use offsets M(dᵢ/a+tᵢ)/2. This respects both budgets.
With probability tending to one, equal-weight least squares after
baseline and self-interaction subtraction has the stated guarantee.
The random choices are made just once, independently of the input.

The estimates below use absolute constants independent of τ unless
indicated. How large N must be may depend on all fixed parameters.
We use

    1 ≤ λⱼ ≤ 2τ w^(−1/2),     Σ λⱼ² ≤ C N,    |λⱼ₊₁−λⱼ| ≤ C λⱼ/(Nw).

The second follows by comparing the monotone halves of R^(−4/3)
with its integral O(w^(−1/3)) and the last by logarithmic
differentiation. Use C₁=128. Indeed
Σ λⱼ² ≤ 2N+2w^(1/3)(w^(−4/3)+4Nw^(−1/3)) ≤ 12N.
A standard Gaussian G satisfies ‖G‖op ≤ 16√N with probability
tending to one, by a 1/4-net of size ≤ 9^(2N) on the complex
unit sphere. Each fixed unit vector gives a variance-one real
normal quadratic form for iG and the net costs at most a factor
two in operator norm. Thus
‖ΛG+GΛ‖ ≤ 2‖Λ‖ ‖G‖op ≤ 32√12 N. This suffices since
32√12 < 128.

## Cost of reshaping

Write E for the standard raising shift with weights sⱼ. Then LB
is the shift with weights sⱼ bⱼ where

    bⱼ=2sⱼ² r(zⱼ) − s_{j−1}² r(z_{j−1}) − s_{j+1}² r(z_{j+1}).

This follows by expanding the three double commutators of L.
It is the negative centered second difference quotient of
g(z)=(1−z²)r(z) with step 2/N. Uniformly on [−1,1],

    ‖g″‖₂ ≤ C,    ‖g″‖∞ ≤ C w^(−1/2),    ‖g‴‖∞ ≤ C w^(−3/2).

Indeed r is bounded above and below by absolute positive
constants. On |z| ≥ 1/2 the quotient in r² is a divided difference
of the smooth function t ↦ (t+w²)^(2/3) for t in [1/4,1], with
derivatives uniformly bounded through order three. Near zero
the derivatives of order h=1,2,3 of R^(4/3) are O(R^(4/3−h)).
The second derivative cost is bounded in L² because
w^(1/3)∫R^(−4/3) dz is bounded.

Each bⱼ is an average of −g″ with a triangular kernel of width
two steps, so Σ bⱼ² ≤ C N by Cauchy–Schwarz and bounded overlap.
Thus a is bounded. The sup bounds imply |bⱼ| ≤ C w^(−1/2)
and |bᵢ−bⱼ| ≤ C w^(−3/2)|i−j|/N. Extend to the last column by
repeating b_{N−2}. Since LB=E diag(b), for any physical unit W
and P=L⁻¹W with p=‖ΛP‖ we have

    ‖[LB,P]‖ ≤ C w^(−3/2) ‖L^(1/2)P‖ ≤ C w^(−3/2) √p.

Use the product rule, ‖E‖op ≤ N/2 and the diagonal Lipschitz
bound against ‖[Z,P]‖, followed by the Casimir formula and
‖L^(1/2)P‖²=⟨P,W⟩. Adjoints give the same bound for B†.
Consequently the second terms of J(dᵢ)W have stacked norm

    O(N^(−3/2) w^(−3/2) √p) = o(N^(−17/14)+p/√N).              (1)

For the last comparison split at p=w^(5/2)=N^(−5/7).

## Deterministic gain when the weighted stream is small

A unitary change of the two output coordinates sends commutation
by H₁,H₂ to commutation by B,B†. Put U=[B,W], V=[B†,W].
With out-of-range entries set to zero, each link pair i,j gives

    U_{i+1,j}=qᵢ W_{ij}−qⱼ W_{i+1,j+1},
    V_{i,j+1}=qᵢ W_{i+1,j+1}−qⱼ W_{ij}.

Thus the stacked squared norm is the sum, including virtual
links, of

    2qᵢqⱼ |x−y|² + (qᵢ−qⱼ)² (|x|²+|y|²),                    (2)

where x=W_{ij}, y=W_{i+1,j+1}. It separates over m=i−j. The
key estimate is

    |qᵢ²−qⱼ²| ≥ |sᵢ²−sⱼ²|(1+c w^(1/6) max(R(zᵢ),R(zⱼ))^(−2/3)).

Apply the mean-value theorem to the power 2/3 in the variable
z²+w². Since qⱼ and sⱼ are comparable, (2) dominates a constant
times the standard ladder energy whose multiplier on degree ℓ,
weight m is 2(ℓ(ℓ+1)−m²). Therefore on |m| ≥ w⁻² it controls
w⁻² times all the squared mass.

For k ≤ |m| < w⁻², write z=(zᵢ+zⱼ)/2. We have
|sᵢ²−sⱼ²|=N |m z| and |m|/N ≤ w. Thus outside |z| < w,

    (qᵢ−qⱼ)² ≥ c m² w^(1/3) |z|^(2/3) ≥ c w⁻².

In the central strip |z| < w shift both
indices upward by h=ceil(Nw), taking |z| to between w and 4w.
All these indices are interior for sufficiently large N and
qᵢqⱼ ≥ c N² along the path. By telescoping, |x|² is bounded
by twice its shifted squared magnitude plus 2h times the sum
of squared forward differences along the path. Summing on
the strip counts each difference at most h times. Thus the
central mass costs at most twice the exterior mass plus
C w² times the energy on this band. Hence with E₀=‖U‖²+‖V‖²,

    ‖W_{|m|≥k}‖² ≤ C w² E₀.

To control the remaining bands let W₀,P₀ denote the projections to
|m| < k. They satisfy LP₀=W₀ and ‖ΛP₀‖ ≤ p by disjoint entries.
Write ∇ for the three commutators with the Hermitian spin axes.
We claim

    ‖Λ^(−1/2)∇W₀‖² ≤ C τ⁻¹ w^(−1/2)(E₀+w⁻²),
    ‖Λ^(1/2)∇P₀‖² ≤ C(p+w⁻² p²).                               (3)

For the first, the two transverse derivatives are controlled
by standard ladder energy since Λ ≥ I. For the Z derivative
each entry contributes m²|W_{ij}|²/λᵢ. In |z| < w this costs
at most C τ⁻¹ √w k² per unit mass. Outside that strip,
λᵢ⁻¹ ≤ C τ⁻¹ w^(−1/6)|z|^(2/3) and the preceding potential
estimate (its first inequality also holds below k) gives
m²/λᵢ ≤ C τ⁻¹ w^(−1/2)(qᵢ−qⱼ)². This proves the first claim.
For the second, expand ⟨∇P₀,∇(ΛP₀)⟩ = ⟨W₀,ΛP₀⟩ by the product
rule. Differentiating Λ costs at most C p/w in Frobenius norm
after multiplication by P₀, by the adjacent λ estimate and
‖E‖op ≤ N/2. Absorb the resulting cross term by Cauchy–Schwarz
and Λ ≥ I.

Consequently if p ≤ ητ w^(5/2) with a sufficiently small absolute
η > 0 then E₀ ≥ c w⁻². Otherwise, taking E₀ below a small fixed
multiple of w⁻² gives ‖W₀‖² ≥ 1/2, whereas applying (3) to
⟨∇W₀,∇P₀⟩ bounds this same quantity by C√η.

## A bounded test that cancels the deterministic commutators

For a pair of arbitrary complex matrices U,V use the preceding
link equations to estimate each cell from both neighboring
links. Call a link (i,j) good when |Δᵢⱼ| ≥ δN², where
Δᵢⱼ=qᵢ²−qⱼ² and δ is a sufficiently small fixed positive constant.
At a good link form

    Xᵢⱼ=(qᵢ U_{i+1,j}+qⱼ V_{i,j+1})/Δᵢⱼ,
    Yᵢⱼ=(qⱼ U_{i+1,j}+qᵢ V_{i,j+1})/Δᵢⱼ.

Define D(U,V)_{ij}=N(Xᵢⱼ−Y_{i−1,j−1}) at every valid cell
where both links are good, and zero elsewhere. Then ‖D‖op ≤ C
by bounded coefficients and overlap, and D([B,W],[B†,W])=0.

The following trace estimate explains why random directions
survive this test. For the matrix units E_{ab} and **any**
traceless P,

    Σ_{a,b} (λₐ+λ_b)² ‖D([E_{ab},P],0)‖² ≥ cN ‖ΛP‖².            (4)

Call (r,s) selected if r lies between N/100 and 99N/100 and
|s_{r−1}²−s_s²| ≥ 2δN². For each column s at least 3N/4 rows
are selected for large N. Indeed the difference factors as the
product of r−1−s and N−1−r−s, so outside O(√δ N+1) rows both
factors have magnitude at least √(2δ) N. For each selected
entry the link (r−1,s) and the previous two parallel links
are good whenever their indices are ≥ −1, by the key estimate
and O(N) change of the standard squared weights per step.

Each matrix U=[E_{ab},P] has at most two nonzero entries per
diagonal, lying on row a or column b. For a selected nonzero
U_{rs}, D(U,0)_{r−1,s} contains it with coefficient of modulus
at least c, since q_{r−1} ≥ cN, and at most one other term
involving U_{r−1,s−1}. If that term is nonzero then s ≥ 1
and D(U,0)_{r−2,s−1} detects U_{r−1,s−1} with coefficient
of modulus at least c. A third nonzero entry on that diagonal
is impossible. This includes s=1 by the virtual-link convention. Squaring and summing with
bounded overlap shows that ‖D(U,0)‖² controls the selected
squared mass of U.

Summing over matrix units gives at each selected entry (r,s)

    Σ_{a,b} (λₐ+λ_b)² |[E_{ab},P]_{rs}|²
      ≥ Σ_{b≠s} λ_b² |P_{bs}|² + λ_s² |P_{ss}−P_{rr}|².

The first term controls 3N/4 times all off-diagonal squared mass
of ΛP after summing the selected entries. For any two columns s,t,
at least N/2 rows r are selected for both. Use

    λ_s² |P_{ss}−P_{tt}|²
      ≤ 2λ_s² |P_{ss}−P_{rr}|² + 2λ_s² |P_{tt}−P_{rr}|²

and sum over these rows and all s,t. The left side after summing
is at least (N²/2) Σ_s λ_s² |P_{ss}|² by tracelessness. The right
side costs at most C N times the selected diagonal-difference sum
since Σ_s λ_s² ≤ C N and λ_t ≥ 1. This proves (4).

## Concentration in the weighted norm

Let D₀ denote the unitary output change from H₁,H₂ to B,B†
followed by D, and T(P)=([tᵢ,P])ᵢ. For a fixed C₀ ≥ 1 put
K=ceil(C₀ k). By choosing τ small enough **after** C₀, with
probability tending to one we have for every physical P through
degree K

    ‖D₀ T(P)‖ ≥ c ‖ΛP‖/√N,          ‖T(P)‖ ≤ C ‖ΛP‖/√N.           (5)

First fix ‖ΛP‖=1. Before the scaling 1/(C₁ N), the sum of
squared singular values of the real Gaussian map to the tested
output is at least c N by (4). Indeed the real skew-Hermitian
orthonormal basis is also a complex orthonormal basis of all
matrices. Thus the sum of squared output norms agrees with that
of the complex-linear extension in any complex orthonormal basis.
Undo the output change on the pair of input matrices and retain
just the matrix units in the first transformed slot. Scalar
removal does not affect commutation. For the untested output
the sum is at most C N. Expand the two products of each
[E_{ab},P] separately and use Σ λₐ² ≤ C N, ‖P‖ ≤ 1 and
‖PΛ‖=‖ΛP‖=1.

For both maps the largest squared singular value is bounded by

    B₀ = C τ² w⁻¹ K²/N,

using ‖Λ‖op ≤ 2τ w^(−1/2) and the low-degree operator bound
‖P‖op² ≤ K(K+2) ‖P‖²/N. This follows by summing the basis
adjoint-products over degrees 1 through K, which gives K(K+2)I/N
by rotational invariance and trace. The [Gaussian estimate](SPHERE_OBSERVATION.md#five-evaluations-with-one-gaussian-probe)
gives failure probability ≤ exp(−c N/B₀) for a lower threshold
of order N on the tested squared norm and similarly for a large
upper threshold of order N on the untested squared norm. For
the latter use exponential Markov with parameter 1/(4B₀)
and −log(1−x) ≤ 2x on [0,1/2].

Use a fixed sufficiently fine net on the low unit sphere in
the norm ‖ΛP‖. Its log size is O(K²), while

    N/B₀ ≥ c τ⁻² C₀⁻² k²

because N²w=k⁴. Choose τ sufficiently small, depending on C₀
and absolute constants. Pass from the net first for the upper
bound by the triangle inequality and absorption, then for the
lower bound by ‖D₀‖op ≤ C. This proves (5) after scaling,
with constants independent of C₀ and τ.

Two other bounds used below are

    ‖tᵢ‖op ≤ C τ w^(−1/2)/√N,       ‖L⁻¹tᵢ‖op ≤ N^(−7/5).

The first follows from the Gaussian operator bound including at
most a doubling for scalar removal. For the second use
E ‖Π_ℓ tᵢ‖² ≤ C(2ℓ+1)/N² on every positive degree. Indeed,
for an orthonormal basis A of that degree the numerator before
scaling is Σ_A ‖ΛA+AΛ‖² ≤ 4 (2ℓ+1) tr(Λ²)/N by the scalar
adjoint-product sum. Apply the same degree-wise basis bound to get
E ‖L⁻¹tᵢ‖op ≤ C N^(−3/2) Σ_{ℓ=1}^{N−1}(2ℓ+1)/(ℓ(ℓ+1)),
then use Markov's inequality. The norm-rejection probability
tends to zero, so these simultaneous conclusions hold after
rejection.

## Recovery and sharpness for these probes

For any physical unit W take P=L⁻¹W, p=‖ΛP‖. The part P′
above K has ‖P′‖ ≤ K⁻², hence

    ‖ΛP′‖ + √N ‖T(P′)‖ ≤ C τ w^(5/2)/C₀².

Combining with (5) yields, now for the full P,

    √N ‖D₀ T(P)‖ ≥ c p − C τ w^(5/2)/C₀²,
    √N ‖T(P)‖ ≤ C(p+τ w^(5/2)/C₀²).

Choose η sufficiently small for the deterministic conclusion
after (3), then C₀ sufficiently large and finally τ sufficiently
small for (5).

* If p ≤ ητ w^(5/2), the deterministic stream commutators have
  gain at least c N^(−3/2) w⁻¹ = c N^(−17/14) after rescaling
  by a. The random commutators with P cost at most
  C(η+C₀⁻²) N^(−17/14), so a positive fraction remains.
* Otherwise apply D₀. This removes the deterministic stream
  commutators exactly and leaves gain at least c p/√N from the
  random commutators with P, hence ≥ c′ ητ N^(−17/14) even
  after accounting for ‖D₀‖op.

In each case (1) and the random inverse-stream bound cost
o(N^(−17/14)+p/√N). For the second case the implicit constants
in the gain can depend on the fixed η and τ. The factor M/2 in the actual offsets
multiplies the gain and the baseline-subtracted stacked noise
is at most 2√2 ε, proving the recovery guarantee.

Take one band m=ceil(k) with entries χ(z/w) for a fixed nonzero
smooth cutoff supported in (−1,1), using the link midpoint z
from (2). Subtract its adjoint and normalize to a physical unit W.
Before normalization the band has squared norm comparable to Nw.
Its forward differences are O(1/(Nw)), and on its support
|qᵢ−qⱼ| ≤ C m √w by the upper mean-value estimate on the shape
factor and qᵢ+qⱼ ≥ cN. Thus the normalized energy in (2) is
O(w⁻²+m²w)=O(w⁻²). Also p ≤ 2τ w^(−1/2)/(m(m+1)).
By (1) and the random bounds the whole gain is O(M N^(−17/14)).
The states ±c N^(17/14) ε W/M therefore permit identical answers
by averaging the two velocities at each offset, including the
baseline. This proves the matching order for these fixed probes
without requiring Q(W)=0.

## Verification and scope

Run `OPENBLAS_NUM_THREADS=1 python3 -B checks/verify_sphere_weighted_pair.py`
with SymPy and NumPy. The checker expands the link identities
symbolically and computes LB by direct double commutators at
N = 3–9 with arbitrary weights. At N = 5,8,12 it separately
tests the dense energy operator, cancellation including the
virtual links, the minimum weighted trace over all traceless
inputs and recovery from the actual quadratic observations.
These are numerical examples with δ = 10⁻⁴ and τ = 1/4.
The proof chooses sufficiently small constants in a specific
order. These examples do not certify those constants.

This is a written asymptotic argument for a specific randomized
construction fixed before any state is observed. The matching
obstruction is specific to this construction. The polar pair
achieves the smaller power by changing both the ladder profile
and the Gaussian weights.
