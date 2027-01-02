# A three-evaluation design with a polar turning point

We use the [controlled initial changes](SPHERE_OBSERVATION.md#controlled-initial-changes)
model for the spherical matrix field. An unknown traceless
skew-Hermitian W is probed at W and at W plus each of two known
traceless skew-Hermitian offsets with Frobenius norms at most M.
Each returned velocity has adversarial Frobenius error at most ε,
with M,ε positive. The velocity and the linear response are

    Q(W)=[L⁻¹W,W],
    J(d)W=Q(W+d)−Q(W)−Q(d)=[L⁻¹d,W]−[d,L⁻¹W].

Here L is the positive sum of the three spin double commutators
in the [Hoppe–Yau normalization](https://github.com/todd866/workshop/blob/12ee25dc0340120aedd90e29d6cfc455306bcca3/note/note.tex#L92-L114).
Thus ∇, the triple of commutators with the Hermitian spin axes,
satisfies L=∇†∇ on the space of complex matrices. On traceless
matrices there is one degree ℓ for each ℓ=1,…,N−1 with weights
−ℓ,…,ℓ under the third-axis commutator and L eigenvalue ℓ(ℓ+1).
In the ladder basis, weight m means row minus column equals m.
Norms without subscripts are Frobenius, including for stacks
of matrices, and op denotes operator norms.

For all sufficiently large N the baseline and two **fixed**
offsets admit worst-case state error

    O(N^(55/46) ε/M).

The [universal lower bound](SPHERE_TWO_PROBES.md#lower-bound)
matches this rate. Thus the optimal worst-case order for the
baseline and two fixed offsets is Θ(N^(55/46) ε/M) for every
ε > 0. The [adaptive bounds](SPHERE_ADAPTIVE.md) give the
same order for continuous deterministic offset rules at every
ε > 0, and for arbitrary deterministic rules when
0 < ε ≤ M² N^(−37/46). The order for discontinuous rules
at larger noise remains unresolved here. The fixed design
improves the [equatorial design](SPHERE_WEIGHTED_PAIR.md),
which has power 17/14.

The design moves the maximum of the raising weights towards
one pole and concentrates part of the random variance there.
The two probes are drawn once and then fixed, with the guarantee
simultaneous over all physical states and admissible errors.
Constants below are absolute unless stated. Write

    t=N^(−1/23),     a=t²,     h=t⁸,      R(x)=√((x−a)²+h²).

The ladder profile has its maximum at x=a. Its squared height F
on [0,1] is defined by F(0)=0 and

    F′(x)=a(a+x)^(−5/6) (a−x) R(x)^(−2/3) + C₀ χ(x/a).

Use χ(u)=max(1−2u,0)^4 for u≥0 and choose C₀ to make F(1)=0.
Use xⱼ=(j+1)/N and define

    qⱼ=N√F(xⱼ),    sⱼ=N√(xⱼ(1−xⱼ)),    zⱼ=R(xⱼ),
    Λ=diag(λⱼ),     λⱼ=1+(a/zⱼ)^(2/3).

Here j ranges from 0 to N−1 with virtual q_{−1}=s_{−1}=0,
and q_{N−1}=s_{N−1}=0 as well. Let B be the weighted raising
shift with entries B_{j+1,j}=qⱼ. Form

    H₁=(B−B†)/√2,      H₂=i(B+B†)/√2,
    dᵢ=N^(−3/2) L Hᵢ,      A=1+maxᵢ ‖dᵢ‖.

Take independent standard real Gaussians G₁,G₂ in an orthonormal
basis of all skew-Hermitian matrices. The two random probes gᵢ are
the traceless parts of

    (ΛGᵢ+GᵢΛ)/(C₁ N),

where C₁=256. Reject draws with ‖gᵢ‖ > 1. Use offsets
M(dᵢ/A+gᵢ)/2. This respects both budgets.
With probability tending to one equal-weight least squares after
baseline and self-interaction subtraction attains the stated rate.

## Profile bounds and the cost of the deterministic probes

Here ≍ means two-sided bounds by positive constants, uniformly for
large N. For x ≥ 2a the first term of F′ is negative with modulus
comparable to a/√x, and on [0,2a] it is O(√a). Consequently
C₀ ≍ 1 by integration. Here ∫₀¹ χ(x/a) dx=a/10. The derivative
is positive before a and
negative after a. Its size is bounded everywhere, with

    F(x) ≍ x                  on [0,a],
    F(x) ≍ a(1−x)             on [a,1],
    |F′(x)| ≳ t³              when |x−a| ≥ h/8.

For the first estimate use the bump on [0,a/4] and monotonicity.
The second follows by integrating from 1 for x≥2a and extending
to [a,2a] using the derivative bound. For the last use
|F′| ≳ a^(1/6)|x−a|^(1/3) within [0,2a] away from the indicated
strip, and |F′| ≳ a beyond. Also

    1 ≤ λⱼ ≤ 2t⁻⁴,    Σ λⱼ² ≤ C N,    |λⱼ₊₁−λⱼ| ≤ C λⱼ/(Nh).

Indeed ∫₀¹ R^(−4/3) ≤ 8 h^(−1/3) by splitting at distance h
from a. Comparing the two monotone pieces with this integral,
using a^(4/3)h^(−1/3)=1 and allowing two nearest grid points,
gives Σ λⱼ² ≤ 2N+2a^(4/3)(8Nh^(−1/3)+2h^(−4/3)) ≤ 22N.
The difference bound follows by logarithmic differentiation.

Write Z=S₃ and let E=S₁+iS₂ be the ordinary raising shift
with entries sⱼ. Put
b(x)=√(x(1−x) F(x)). Expanding L in double commutators gives

    LB=E diag(uⱼ),    uⱼ=−N²(b(xⱼ₋₁)−2b(xⱼ)+b(xⱼ₊₁))

on 0 ≤ j ≤ N−2. Indeed the coefficient on the center entry
of LB is 2sⱼ² qⱼ, and its neighbors contribute
−sⱼ(sⱼ₋₁ qⱼ₋₁+sⱼ₊₁ qⱼ₊₁). Use sⱼ qⱼ=N²b(xⱼ).
Repeat the final u value on column N−1. We use

    ∫₀¹ x(1−x) |b″(x)|² dx ≤ C,     ‖b″‖∞ ≤ C t⁻⁵,     ‖b‴‖∞ ≤ C t⁻¹³.     (1)

Here are details for all three regions.

* On [0,a/4] the rescaled F(au)/a has bounded derivatives through
  order four and is comparable to u. Dividing by u yields a smooth
  positive factor with bounded derivatives through order three by
  integration of the first derivative. Thus b(au)/a has bounded
  derivatives through order three. The costs for b″ and b‴ are
  O(1/a) and O(1/a²), with bounded weighted integral.
* On [a/4,2a] one has F ≍ a, |F′| ≤ C. Differentiation yields
  |F″| ≤ C(a⁻¹+a^(1/6)R^(−2/3)) and
  |F‴| ≤ C(a⁻²+a^(1/6)R^(−5/3)). The same estimates hold for b
  by the product rule, since x ≍ a. They imply (1) using
  a·a^(1/3)∫R^(−4/3) ≤ C.
* On [2a,1/2], F ≍ a and |F^(r)| ≤ C a x^(1/2−r) for r=1,2,3
  by differentiation. Thus |b^(r)| ≤ C t x^(1/2−r) for r≤3.
  Integrate C t² x⁻². On [1/2,1] use the smooth positive factor
  F(x)/(a(1−x)) with uniformly bounded derivatives through order
  three, as at zero, obtaining |b^(r)| ≤ C t.

By triangular averaging of b″ and bounded overlap,
Σ sⱼ² uⱼ² ≤ C N³. On the first and last nonvirtual links one
can bound directly by C N t⁻¹⁰ ≤ C N³, elsewhere x(1−x) is
comparable to its sampled value throughout the averaging interval.
So A ≤ C. The sup bounds give |uⱼ| ≤ C t⁻⁵ and
|uᵢ−uⱼ| ≤ C t⁻¹³ |i−j|/N.

For a physical unit W write P=L⁻¹W, p=‖ΛP‖. The product rule,
‖E‖op ≤ N/2 and the diagonal Lipschitz bound against ‖[Z,P]‖ give

    ‖[LB,P]‖ ≤ C t⁻¹³ ‖L^(1/2)P‖ ≤ C t⁻¹³ √p,

using ‖L^(1/2)P‖²=⟨P,W⟩. Adjoints give the B† estimate. Thus
the second terms of J(dᵢ)W have stacked norm

    O(N^(−3/2) t⁻¹³ √p) = o((t¹⁶+p)/√N).                              (2)

Compare at p=t¹⁶. Here t¹⁶/√N = N^(−55/46).

## Ladder energy at small weighted stream norm

The unitary change (u,v) ↦ ((u−iv)/√2,(−u−iv)/√2) sends
commutation by H₁,H₂ to commutation by B,B†. Put U=[B,W]
and V=[B†,W]. For
−1 ≤ i,j ≤ N−1 set out-of-range entries to zero. Then

    U_{i+1,j}=qᵢ W_{ij}−qⱼ W_{i+1,j+1},
    V_{i,j+1}=qᵢ W_{i+1,j+1}−qⱼ W_{ij}.

Thus E₀=‖U‖²+‖V‖² is the sum over links, including virtual
links, of

    2qᵢ qⱼ |u−v|² + (qᵢ−qⱼ)² (|u|²+|v|²),                           (3)

with u=W_{ij}, v=W_{i+1,j+1}. Each valid U entry occurs once
at (i,j)=(row−1,column), each valid V entry once at
(i,j)=(row,column−1). At j=−1 or i=N−1 the U side vanishes,
and at i=−1 or j=N−1 the V side vanishes, as do the
corresponding right sides. The sum separates over m=i−j.

First consider |m| ≥ t⁻⁹. We prove the energy on each such band
is at least c t⁻¹⁴ times its squared mass. By symmetry take m>0.
For x=xᵢ,y=xⱼ to the same side of a and max(|x−a|,|y−a|) ≥ 2h,
at least a fixed fraction of [y,x] lies outside |x−a| < h/8.
There |F′| ≥ c t³ and its sign is constant throughout [y,x].
Since qᵢ+qⱼ ≤ C Nt this gives |qᵢ−qⱼ| ≥ c m t² ≥ c t⁻⁷.

* If m/N ≤ h/2, the remaining cells lie in |x−a| ≤ 3h.
  Shift both indices up by H=ceil(6Nh) into the preceding
  potential estimate. Along the path qᵢ qⱼ ≳ N²t². For each
  cell |u|² is at most twice its shifted squared magnitude
  plus 2H times the sum of squared differences along the path.
  Each difference is used at most H times. Since H²/(N²t²)
  is O(t¹⁴), summing proves the estimate.
* If m/N > h/2, the same-side estimate applies everywhere
  on that side by the same argument, since a fraction at least
  1/2 lies outside the smaller strip. On the remaining crossing
  interval x ≥ a ≥ y, the difference F(x)−F(y) decreases
  with slope of modulus ≥ c t³ as x,y move together. In fact
  at least one is at distance ≥ h/4 from a. Call a crossing
  cell bad if |qᵢ−qⱼ| ≤ t⁻⁷. If there are bad cells let d
  be their diameter in index steps and Q the maximum of both
  weights over bad cells. Every bad weight is positive since
  each positive weight is ≥ c t√N ≫ t⁻⁷, and a valid cell
  with m>0 cannot have both weights zero. The slope bound
  between the first and last bad cells gives

      d ≤ C Q t⁻¹⁰/N.

  Shift the bad cells upward by d+1 steps. If d=0 this is
  possible since qᵢ>0 implies i≤N−2. The single difference
  costs O(Q⁻²) ≤ C t¹⁴ since the two weights are comparable.
  If d≥1, each squared weight changes by at most C N per step,
  including up to either endpoint. Thus over 2d+1 steps the
  changes are at most C Q t⁻¹⁰ = o(Q²) as Q ≥ c t√N and
  t√N=t^(−21/2). At the maximum site the two weights differ
  by at most t⁻⁷, so all shifts stay interior and both weights
  are comparable to Q along the paths. The shifted cells are
  outside the bad set, and summing the same telescoping bound
  costs O(d²/Q²) ≤ C t⁻²⁰/N² = C t²⁶ ≤ C t¹⁴. This proves
  the estimate also for widely separated indices straddling
  the maximum.

Consequently ‖W_{|m|≥t⁻⁹}‖² ≤ C t¹⁴ E₀. Write W₀,P₀ for
the projections to the remaining bands, so LP₀=W₀ and
‖ΛP₀‖ ≤ p. Let ∇ denote the three commutators with the
Hermitian spin generators. We will use

    ‖Λ^(−1/2)∇W₀‖² ≤ C t⁻² (E₀+t⁻¹⁴),
    ‖Λ^(1/2)∇P₀‖² ≤ C (p+h⁻² p²).                               (4)

For the second expand ⟨∇P₀,∇(ΛP₀)⟩=⟨W₀,ΛP₀⟩. Differentiating
Λ costs at most C p/h after multiplication by P₀ by the adjacent
weight estimate and ‖E‖op ≤ N/2. Absorb the cross term by
Cauchy–Schwarz and Λ ≥ I.

For the first estimate in (4), in these bands |xᵢ−xⱼ|≤t¹⁴=o(h),
so λᵢ and λⱼ are comparable, including adjacent indices using
endpoint extension. Use (3) with s instead of q for the two
transverse derivatives, weighting each link by C/λᵢ to account
for the possible output rows. The differences are controlled by
t⁻² E₀ since qᵢ≥c t sᵢ. For the potential and the third axis
we need to bound ((sᵢ−sⱼ)²+m²)/λᵢ.

* If either index has coordinate within 2h of a, then λᵢ ≳ t⁻⁴,
  |sᵢ−sⱼ| ≤ C |m|/t and the expression is O(t⁻¹⁶).
* Otherwise, for both coordinates in [a/4,2a], the distance d₀
  from a is comparable at both and throughout their interval.
  There |F′| ≳ a^(1/6)d₀^(1/3). Hence
  |qᵢ−qⱼ|² ≳ m² a^(−2/3)d₀^(2/3) and
  1/λᵢ ≤ C(d₀/a)^(2/3). The desired expression is bounded by
  C t⁻²(qᵢ−qⱼ)² using |sᵢ−sⱼ| ≤ C |m|/t.
* On [0,a/4] the derivative F′ is bounded below by a positive
  constant. On [2a,1] its modulus is at least c a/√x. Comparing
  the derivatives of √F and √(x(1−x)) gives
  |qᵢ−qⱼ| ≥ c t (|m|+|sᵢ−sⱼ|) in either region, also for
  virtual links by continuity. The same estimates extend slightly
  past a/4 and 2a, so these cases cover cells crossing either cut.

Sum over links with the entry weights in (3), noting each valid
cell occurs only twice. This proves (4). Consequently

    p ≤ η t¹⁶    implies    E₀ ≥ c t⁻¹⁴                             (5)

for a small fixed η>0. Indeed if E₀ is below a sufficiently small
multiple of t⁻¹⁴ then ‖W₀‖² ≥ 1/2. But (4) bounds this same
quantity ⟨∇W₀,∇P₀⟩ by C√η, a contradiction.

## Separating the random responses

Write T(P)=([gᵢ,P])ᵢ. We need a bounded map D₀ removing
commutation by the deterministic streams while retaining enough
of T. On arbitrary matrices U,V call a link (i,j) good when
|Δᵢⱼ| ≥ δ N²t², for Δᵢⱼ=qᵢ²−qⱼ² and sufficiently small fixed δ.
At a good link form

    Xᵢⱼ=(qᵢ U_{i+1,j}+qⱼ V_{i,j+1})/Δᵢⱼ,
    Yᵢⱼ=(qⱼ U_{i+1,j}+qᵢ V_{i,j+1})/Δᵢⱼ.

Both numerators use **plus** because the coefficient matrix
of the two link equations has diagonal qᵢ and off-diagonal −qⱼ.
For U=[B,W], V=[B†,W] we recover Xᵢⱼ=W_{ij}, Yᵢⱼ=W_{i+1,j+1}
where the link is good, with the same zero-extension convention.
Define D(U,V)_{ij}=Nt(Xᵢⱼ−Y_{i−1,j−1}) at each valid cell
where both links are good, zero elsewhere. The coefficients
have modulus ≤ C/δ since qᵢ≤CNt. Each entry occurs at most twice.
Thus ‖D‖op ≤ C. The link equations give D([B,W],[B†,W])=0
including boundary indices. Take D₀ to be the unitary output
change from H₁,H₂ to B,B† followed by D.

Fix K=ceil(C₂ t⁻¹⁰) for any fixed C₂≥1. We prove that with
probability tending to one, for all physical P through degree K,

    ‖D₀ T(P)‖ ≥ c ‖ΛP‖/√N,       ‖T(P)‖ ≤ C ‖ΛP‖/√N.              (6)

The constants do not depend on C₂. To check norm rejection,
follow the [five-evaluation Gaussian estimate](SPHERE_OBSERVATION.md#five-evaluations-with-one-gaussian-probe).
For any unit complex vector z the real form z†(iGᵢ)z is standard
normal. On a 1/4-net of at most 9^(2N) unit vectors, all these
forms are bounded by 8√N in modulus with probability tending to
one by the Gaussian tail and union bound. Passing to the sphere
costs at most half the operator norm, so ‖Gᵢ‖op ≤ 16√N. Thus
‖ΛGᵢ+GᵢΛ‖ ≤ 32√N ‖Λ‖ ≤ 32√22 N < C₁ N.
All net sizes here use the bound (1+2/r)^d from packing disjoint
balls of radius r/2 about a maximal r-separated subset of a
unit sphere in a real space of dimension d.

**Uniform upper bound.** With high probability every restriction
of ΛGᵢ to an interval of at most 2K+1 columns has operator norm
≤ C √N. For a fixed complex unit vector z in that interval,
E‖ΛGᵢ z‖²=tr(Λ²) ≤ C N. Indeed a skew-Hermitian orthonormal
real basis is also a complex orthonormal basis of all matrices,
so the sum of squared image norms can be evaluated on matrix
units. The largest squared singular value of the Gaussian map
is at most ‖Λ‖op² ≤ 4t⁻⁸. If the squared singular values are bⱼ,
the squared output norm is a sum of bⱼ times independent squared
standard normals. At θ=t⁸/16 its log moment generating function
is −Σ log(1−2θbⱼ)/2 ≤ 2θ Σ bⱼ ≤ 44θ N. Exponential Markov
therefore gives tail exp(−cNt⁸) at 88 N. A 1/2-net and union
over intervals cost exp(O(K+log N)), absorbed since Nt⁸=t⁻¹⁵.
Each column of low-degree P has this interval support by weight.
Thus ‖ΛGᵢP‖ ≤ C √N ‖P‖, and ‖GᵢΛP‖ ≤ C √N ‖ΛP‖.
Adjoints and scaling prove the second bound in (6).

**Uniform lower bound.** An ordinary largest-singular-value
estimate can lose too much for this variance profile. We show
directly that a positive fraction of the squared trace needed
for concentration occurs at bounded singular values.

Fix a physical P with ‖ΛP‖=1, initially without degree restriction.
Consider the unscaled Gaussian map to the tested output,

    ℳ(G₁,G₂)=D₀(([ΛGᵢ+GᵢΛ,P])ᵢ).

Its real Hilbert–Schmidt norm is O(√N). Indeed in a complex
matrix-unit basis before testing, sum (λᵢ+λⱼ)² times the squared
norms of E_{ij}P and PE_{ij} separately. Use Σλᵢ² ≤ CN,
‖ΛP‖=‖PΛ‖=1 and ‖P‖≤1. As above these sums give the same
trace on the skew-Hermitian real basis.

We work first with the extension ℳ to arbitrary complex inputs.
Select cells (r,s) with r/N in [ρ,1−ρ] for small fixed ρ,
where both (r−1,s) and (r−2,s−1) are good. For each s the
selected fraction can be made at least 1−γ for any prescribed
small fixed γ>0. Indeed on the indicated bulk interval enlarged
slightly, F falls with slope of modulus ≥ c a. Thus the excluded
count per column is at most 2ρN+CδN+O(1). Choose γ first,
then ρ and δ. At a selected cell

    D(U,0)_{r−1,s}=c_{rs} U_{rs}+d_{rs} U_{r−1,s−1},
    c_{rs}=Nt q_{r−1}/Δ_{r−1,s},    d_{rs}=−Nt q_{s−1}/Δ_{r−2,s−1}.

We have |c_{rs}| ≥ c > 0 by q_{r−1} ≥ c Nt and |d_{rs}| ≤ C.
For s=0 the second term is zero.

Rotate the input pair by the same unitary change used in D₀,
so ℳ in these coordinates applies D directly to the corresponding
two weighted commutators. Denote the first rotated input by G.
Define an auxiliary complex-linear map S supported on the selected
output cells by

    S_{r−1,s} = c_{rs}⁻¹ Σ_{b≠s−1} G_{r b} λ_b² P_{bs}/(λ_r+λ_b).

It has operator norm ≤ C and Hilbert–Schmidt norm ≤ C √N:
on each row the squared sum of its coefficients is bounded
by C Σ_{b,s} λ_b² |P_{bs}|² = C.

Pair S and ℳ in the complex Hilbert–Schmidt inner product,
summing over matrix units of the rotated inputs. The product
(ΛG+GΛ)P at (r,s) contributes

    Σ_{selected r,s} Σ_{b≠s−1} λ_b² |P_{bs}|² ≥ (1−γ)N/3.

Indeed the omitted entries belong to a single strict adjacent
diagonal. Since P is skew-Hermitian and adjacent weights have
ratio 1+o(1), the opposite diagonal has the same mass up to
1+o(1). Thus at least 1/3 of the weighted mass remains.

The product P(ΛG+GΛ) at the same site costs in absolute value

    |Σ_s λ_s² conjugate(P_{ss}) Σ_{r selected for s} P_{rr}|
       ≤ C √γ N,

since P is traceless, the omitted sum is bounded by √(γN)‖P‖,
and Σ λ_s² |P_{ss}| ≤ C√N. This constant is independent of
ρ and δ as the c coefficients cancel. In the neighboring term
the first product uses row r−1 of G and contributes nothing.
The second could overlap only in column s−1, which was excluded
in S. Fix γ sufficiently small to obtain Re⟨S,ℳ⟩ ≥ cN.

Restrict S to the original real input space and take the real
part of the output inner product. The lower pairing and both
norm bounds persist because the real skew-Hermitian basis is a
complex orthonormal basis in the complexification, and the input
rotation is complex unitary. No independence of the two rotated
inputs is assumed on the original real Gaussian space.
For singular values σ of the real ℳ above a fixed threshold B₀,
their total contribution to the pairing is at most

    ‖S‖op Σ_{σ>B₀} σ ≤ C ‖ℳ‖HS² / B₀ ≤ C′N/B₀.

Take B₀ sufficiently large. By Cauchy–Schwarz with ‖S‖HS the
remaining singular values satisfy Σ_{σ≤B₀} σ² ≥ c N.
At θ=1/(4B₀²),

    log E exp(−θ ‖ℳ(G₁,G₂)‖²)
      ≤ −Σ_{σ≤B₀} log(1+2θσ²)/2 ≤ −(θ/2)Σ_{σ≤B₀}σ².

Thus exponential Markov gives failure probability exp(−c′N)
at a sufficiently small positive multiple of N in squared norm.
Now use a fixed fine net on the low unit sphere in ‖ΛP‖,
of log size O(K²)=o(N). Pass from the net by the uniform
upper bound and ‖D₀‖op ≤ C. This proves (6).

## Recovery and matching order for this design

With high probability also

    ‖gᵢ‖op ≤ C t⁻⁴/√N,      ‖L⁻¹gᵢ‖op ≤ N^(−7/5).

The first follows from the Gaussian operator estimate, including
at most a doubling for scalar removal. For a positive degree ℓ
the expectation E‖Π_ℓ gᵢ‖² ≤ C(2ℓ+1)/N² follows by summing
‖ΛH+HΛ‖² over a degree-ℓ orthonormal basis H and using the
scalar adjoint-product sum with tr(Λ²) ≤ CN. Indeed
Σ_H H†H=Σ_H HH†=(2ℓ+1)I/N by rotation invariance. Thus
‖X‖op ≤ √((2ℓ+1)/N) ‖X‖ for degree ℓ, by Cauchy–Schwarz
on its basis expansion. As in the [eight-evaluation estimate](SPHERE_OBSERVATION.md#eight-evaluations-suffice-asymptotically),
summing over ℓ with the eigenvalues of L⁻¹ gives
E‖L⁻¹gᵢ‖op ≤ C N^(−3/2) log N. Apply Markov's inequality.

For arbitrary physical unit W let P′ denote the part of P=L⁻¹W
above degree K. Since ‖P′‖ ≤ K⁻²,

    ‖ΛP′‖ + √N ‖T(P′)‖ ≤ C t¹⁶/C₂².

Combining with (6) gives for the full P

    √N ‖D₀ T(P)‖ ≥ c p − C t¹⁶/C₂²,
    √N ‖T(P)‖ ≤ C(p+t¹⁶/C₂²).

Choose η sufficiently small for (5), then C₂ sufficiently large.

* If p ≤ η t¹⁶ the deterministic stream commutators have gain
  at least c N^(−3/2) t⁻⁷ = c N^(−55/46) after rescaling by A.
  Random commutation with P costs at most C(η+C₂⁻²) N^(−55/46),
  so a positive fraction of the gain remains.
* Otherwise apply D₀ to remove the deterministic stream terms.
  The random commutators with P then have gain at least c p/√N,
  hence at least c′ η N^(−55/46) even after accounting for
  ‖D₀‖op.

In both cases (2) and the random inverse-stream terms cost
o((t¹⁶+p)/√N). The factor M/2 in the actual offsets multiplies
the gain, and the stacked noise after baseline subtraction is
at most 2√2 ε. This proves the upper bound.

For this particular design the order is sharp. Set
m=ceil(C₃ t⁻⁸) with a sufficiently large fixed C₃. Take W
supported on band m with entries ψ(xⱼ) at (j+m,j)
for a fixed nonzero smooth cutoff on (1/3,2/3), subtract its
adjoint and normalize. In (3), the differences before normalization
are O(1/N) and |qᵢ−qⱼ| ≤ C t m by the bulk derivative bound.
Thus E₀ ≤ C t²(1+m²)=O(t⁻¹⁴). The stream P has the same two
bands and ‖P‖ ≤ m⁻². To ensure the weighted bound p ≤ C t¹⁶,
expand ⟨∇P,∇(Λ²P)⟩=⟨W,Λ²P⟩. The product-rule error is bounded
by C p ‖Λ∇P‖/h using the adjacent-weight estimate and each
spin generator having at most two adjacent entries per row.
Since ‖ΛW‖ ≤ C and the third-axis term is m²p², this
gives m²p² ≤ C p + C p²/h². The last term can be absorbed by the
choice of C₃. Thus p ≤ C m⁻². The full gain is then at most
C M N^(−55/46). The states ±c N^(55/46) ε W/M permit the same
answers by averaging both velocities at each offset including
the baseline. No assumption on Q(W) is needed for this fixed pair.

## Reproducing the checks

Run `OPENBLAS_NUM_THREADS=1 python3 -B checks/verify_sphere_polar.py`
with SymPy and NumPy. The bump mass and algebraic link identities
are checked exactly. At N=3 through 9, direct symbolic checks
cover both output coordinates on all links, including virtual
endpoints, and the double-commutator formula for arbitrary weights.
The profile quadrature comparison at t=1/2,1/4,1/8 is numerical.
The checker also tests the cancellation operator on matrix units,
compares the auxiliary pairing on complex units and the real
Gaussian basis, and reconstructs from three velocities at
N=5,8,12 numerically. For these small sizes the unadjusted
asymptotic parameter would give C₀<0. The finite demonstration
therefore uses t=min(1/2,N^(−1/23)), identical to the stated
parameter for N≥2²³. The demonstration uses a fixed link cutoff
and all rows with a valid first coefficient for the pairing
identity. The numerical tests leave the uniform estimates and
large-N probability statement to the written proof.
