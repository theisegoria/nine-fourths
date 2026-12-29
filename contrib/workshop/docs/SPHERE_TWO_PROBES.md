# Three velocity evaluations cannot attain the unrestricted noise rate

Consider the [spherical Euler–Zeitlin field](https://github.com/todd866/workshop/blob/12ee25dc0340120aedd90e29d6cfc455306bcca3/note/note.tex#L92-L114)
on traceless skew-Hermitian N by N matrices. Use the positive
Hoppe–Yau Laplacian L = Σᵢ [Sᵢ,[Sᵢ,·]] with the three Hermitian
spin generators. Write

    Q(W) = [L⁻¹W,W],     J(t)v = [L⁻¹t,v]+[L⁻¹v,t].

Observe Q(W) and then Q(W+t₁), Q(W+t₂). Each offset may be
chosen from the earlier noisy answers. The goal is recovery of W.
In the [same observation model](SPHERE_OBSERVATION.md#four-evaluations-by-mixing-the-probes)
three offsets plus the baseline suffice for error O(N^(7/6) ε/M).

## Lower bound

For the baseline and two offsets, **no degree or symmetry assumption**
is needed to rule out the unrestricted-query noise exponent 7/6.
For all sufficiently large N put

    D_N = N^(55/46).

With fixed offsets of Frobenius norm at most M > 0, the worst-case
state error is at least c D_N ε/M for every ε > 0, even for a
nonlinear decoder. The argument here also covers deterministic
adaptive offsets under the same budget when 0 < ε ≤ M² / D_N.
The [adaptive extension](SPHERE_ADAPTIVE.md) improves this to

    0 < ε ≤ M² N^(−37/46),

and covers every ε > 0 for continuous deterministic offset rules.

Each additive velocity error may be adversarial with Frobenius
norm at most ε. States are unrestricted. In particular a uniform
O(N^(7/6) ε/M) guarantee for all noise levels is impossible,
since 55/46 − 7/6 = 2/69. The constants are independent of
N, M, ε and the offsets. A randomized design fixed in advance
also obeys this bound for each realized pair. This is not an
expected-risk bound against a state chosen before the draw.
The [polar pair](SPHERE_POLAR_PAIR.md) improves the [equatorial
pair](SPHERE_WEIGHTED_PAIR.md) from O(N^(17/14) ε/M) to
O(N^(55/46) ε/M). Together these estimates give the optimal
worst-case order Θ(N^(55/46) ε/M) for fixed probes at every
positive noise level. The same order holds in both adaptive
regimes above. The optimal order for arbitrary discontinuous
offset rules at larger noise remains unresolved here. Exact
recovery at zero noise is consistent with these estimates.

For the bounds proved on this page it suffices to show that for
**every** pair t₁,t₂ in the budget
there is a physical unit state v with

    maxᵢ ‖J(tᵢ)v‖ ≤ C M / D_N,     ‖L⁻¹v‖op ≤ C / D_N.          (1)

Indeed Q(v) has norm at most 2C/D_N since ‖v‖ = 1. Put δ = c D_N ε/M.
At t = 0,t₁,t₂ the true answers for states ±δv are
Q(t)+δ²Q(v)±δJ(t)v. With fixed offsets, report their midpoint.
For adaptive offsets use t₁,t₂
on the path of the exact zero-state answers and give those very
answers Q(t) on both inputs. In the latter case the noise required
is at most C c ε + 2C c² D_N ε²/M², at most ε for small enough
absolute c when ε ≤ M² / D_N. Thus one error is at least δ.
No continuity of the offset choices is needed.

## Spin quantization and a uniform commutator estimate

Here are details of the analytic estimates used in (1). Norms of
symbols are for the unit two-sphere with probability area μ, and
matrix norms without subscripts are Frobenius. Write j=(N−1)/2.
Use the spin-j representation on the symmetric (N−1)st tensor
power of the two-dimensional spinor. At x on the sphere take
a unit spinor u with projector

    u u† = (1/2) [[1+x₃, x₁−i x₂], [x₁+i x₂, 1−x₃]],

and let eₓ be its (N−1)st tensor power. Choose phases measurably.
The coherent symbol map is

    T_f = N ∫ f(x) eₓ eₓ† dμ(x).

Rotations conjugate these projectors to those of the rotated
points, directly by the spinor rotation matrices. Thus T₁ = I
by irreducibility and trace, and tr(T_f) = N∫f. Equivalently
ψ ↦ √N eₓ†ψ is an isometry into L²(μ). Denote its range
projection by Π and scalar multiplication by M_f. Then T_f is
the compression ΠM_fΠ on this range, with

    |Π(x,y)| = N ((1+x·y)/2)^j ≤ C N exp(−c N dist(x,y)²).

In particular ‖T_f‖op ≤ ‖f‖∞ and ‖T_f‖ ≤ √N ‖f‖₂.
For the Hermitian spin generators Sᵢ one has

    T_{xᵢ} = Sᵢ/(j+1),       [Sᵢ,T_f] = −i T_{Rᵢ f},
    Rᵢ = (eᵢ × x)·∇,         L T_f = T_{−Δ f}.

Here eᵢ denotes a coordinate vector. The first equality follows
by rotational covariance and multiplicity one, since
eₓ† Sᵢ eₓ = j xᵢ and tr(Sᵢ²)=Nj(j+1)/3. Differentiate rotation
covariance for the second, then use Δ=Σ Rᵢ² for the third.

On spherical harmonics of degree d < N the squared norm ratio
‖T_f‖²/(N‖f‖₂²) equals

    b_d = ∏_{r=1}^d (N−r)/(N+r).

Indeed by the kernel formula this is the eigenvalue of convolution
with N((1+x·y)/2)^(N−1). Evaluate on the zonal harmonic P_d(z)
at the pole, with Legendre normalization P_d(1)=1. Substituting
z=2t−1 gives N∫₀¹ t^(N−1) P_d(2t−1) dt. Rodrigues' formula
P_d(2t−1)=(d/dt)^d[t^d(t−1)^d]/d!, integration by parts and
the integer beta integral give the product. Thus b_d is bounded
below by an absolute positive constant for d ≤ √N (sum the
logarithms). Distinct degrees map orthogonally. The map onto
each matrix degree d < N is surjective by dimensions and the
positive norm ratio.

For smooth real h,f we need the following estimate with an
absolute constant, including when the symbols depend on N.

    ‖[T_h,T_f] − i T_{ {h,f} }/(j+1)‖
        ≤ C N⁻¹ ‖h‖_{H²} ‖∇f‖∞,                                   (2)
    {h,f} = x·(∇h × ∇f).

Here H² counts derivatives through order two in L², using the
spherical metric. To prove (2) let D_g=[Π,M_g], with kernel
Π(x,y)(g(y)−g(x)), and gᵢ=(∇h)ᵢ in ambient coordinates. Use
Hilbert–Schmidt norm on L² operators. The kernel bound gives

    ‖D_f‖op ≤ C N^(−1/2) ‖∇f‖∞,       ‖D_g‖HS ≤ C ‖∇g‖₂,
    ‖D_h−Σ M_{gᵢ} D_{xᵢ}‖HS ≤ C N^(−1/2) ‖h‖_{H²},
    ‖[D_f,M_g]‖HS ≤ C N^(−1/2) ‖∇f‖∞ ‖∇g‖₂.

For the first use the row and column integral bounds (Schur's
test). For the others average over unit-speed geodesics of
length r with uniform starting point and direction. The mean
squared difference of g at the ends is at most r² ‖∇g‖₂² by
Cauchy–Schwarz and rotation invariance. The mean square of
h(y)−h(x)−∇h(x)·(y−x) is at most C r⁴ ‖h‖_{H²}² by the
second derivative along the geodesic and |r−sin r| ≤ C r².
For the last bound use also |f(y)−f(x)| ≤ r ‖∇f‖∞.
Integration against C N² exp(−c N r²) sin r dr gives the bounds.

Now Π[D_h,D_f]Π=[T_h,T_f] since the multipliers commute.
Substitute Σ M_{gᵢ} D_{xᵢ} and move M_{gᵢ} past D_f, incurring
at most the right side of (2) by these estimates and
Σ ‖∇gᵢ‖₂ ≤ C ‖h‖_{H²}. Each D is off-diagonal relative to Π,
so the resulting expression is Σ T_{gᵢ}[T_{xᵢ},T_f].
Use the rotation formula and replace T_{gᵢ} T_{Rᵢ f} by
T_{gᵢ Rᵢ f}. Before division by j+1 each product error is
bounded by ‖D_{gᵢ}‖HS ‖Rᵢ f‖∞ by inserting I−Π.
Finally Σ gᵢ Rᵢ f = −{h,f}. This proves (2).

## Reducing to two scalar stream symbols

Split Hᵢ=L⁻¹tᵢ at degree √N, writing

    Hᵢ = i(M/√N) T_{hᵢ} + Hᵢ,high,       ‖Hᵢ,high‖ ≤ M/N,

where hᵢ is real, mean zero and has degrees ≤ √N. The lower
bound on b_d applied to −Δhᵢ gives ‖Δhᵢ‖₂ ≤ C. In particular

    ‖hᵢ‖_{H²} ≤ C.                                                (3)

Indeed on a unit degree-d harmonic the L² gradient norm is √λ,
λ=d(d+1), and the squared Hessian norm is λ²−λ by integrating
by parts and commuting derivatives (unit sphere Ricci curvature
one). These integrated identities are diagonal by degree.
The mean-zero condition controls the function norm as well.

For packets below, use a smooth real p with frequency parameter
k=o(√N) and amplitude A satisfying

    ‖p‖₂ ≤ C,   ‖∇p‖₂ ≥ c k,   ‖∇³p‖₂ ≤ C k³,
    ‖∇^r p‖∞ ≤ C A k^r     (0 ≤ r ≤ 3).

Put P=i T_{p−∫p}, W=LP and v=W/‖W‖. Then ‖W‖ ≥ c √N k².
Indeed ‖Δp‖₂ ≥ c k² by integration by parts, and the norm of
the part of Δp above degree √N is at most
‖∇Δp‖₂/√N ≤ C k³/√N = o(k²). Apply the lower b_d bound.
Thus ‖v‖op ≤ C A/√N, ‖L⁻¹v‖op ≤ C A/(√N k²). Apply (2)
to hᵢ and f=−Δp/k², so ‖∇f‖∞ ≤ C A k. Using the high-stream
bound and the operator bound on L⁻¹v for the other commutator
in J yields

    ‖J(tᵢ)v‖/M ≤ C [ N^(−3/2) (‖{hᵢ,f}‖₂ + A)
                      + N^(−2) A k + A/(√N k²) ].                  (4)

## Constructing the packets

Let w=N^(−7/23). Use R disjoint geodesic balls of radius w
with centers a and choose unit tangent directions ξₐ there.
In normal coordinates y around each a put

    p = A χ(y/w) cos(k ξₐ·y),     A=1/(w√R),

adding the disjoint summands. Here χ is a fixed smooth real
cutoff supported in the unit disk, one on the disk of radius
1/2. In each use below kw tends to infinity. The packet bounds
above follow by differentiation and bounded distortion in these
charts. In particular on the inner disks the mean of sin²(k ξₐ·y)
is bounded below uniformly by integrating over an inscribed
square aligned with ξₐ. On each ball ∇f is a scalar of size
O(Ak) times the parallel translate of ξₐ plus a vector of size
O(A/w). Indeed in −∇Δp/k² the term with three phase derivatives
has direction ∇(ξₐ·y), differing from the parallel translate
by O(w) in normal coordinates. Here k w² ≤ 1, and terms with
at least one derivative on a coefficient or cutoff cost O(A/w).

The packet centers will be selected using **smoothed** versions
uᵢ of hᵢ, to avoid a pointwise Sobolev loss. Write t=N^(−1/23),
so w=t⁷. Average hᵢ over rotations through angles ≤ w, with a
smooth probability density bounded by C w⁻³ in Haar measure.
Such a density follows by rescaling a fixed smooth bump in
exponential coordinates. For any center a its rotated image has
density at most C w⁻² on B=B(a,w). In local coordinates for
rotations over points near a the remaining fiber is rotation
about a, of length O(w), with uniformly bounded Jacobian by
rotational invariance. Averaging rotations preserves the H²
bound. Moreover, using ambient gradient vectors,

    ∫_B |∇hᵢ−∇uᵢ(a)|² dμ
        ≤ C w² ∫_B (|∇²hᵢ|²+|∇hᵢ|²) dμ.                         (5)

Indeed subtract the mean of ∇hᵢ on B and apply the rescaled
disk Poincaré inequality (uniform metric comparison in normal
coordinates). The gradient at a of the smoothed symbol averages
the same vectors rotated back, costing an additional O(w)
times their norm. Use the density bound and Jensen's inequality.
Also ‖∇uᵢ−∇hᵢ‖₂ ≤ Cw by integrating the rotation derivative
along each rotation arc, whose speed is ≤w on a unit time
interval. The derivative of the gradient vector is bounded
in L² by Cw ‖hᵢ‖_{H²}, including the rotation of the vector
itself. Both estimates need only the H² bound (3).

### Controlling large gradients

Let H=maxᵢ osc(uᵢ), G²=Σᵢ|∇uᵢ|² and F={u₁,u₂}. We have H≤C
by H² embedding. Equivalently use Cauchy–Schwarz with weights
λ² and the convergent sum Σ_{d≥1}(2d+1)/λ², since the sum of squared
values of an orthonormal harmonic basis in degree d is the
constant 2d+1 by rotation invariance. On the sphere

    ∫ G⁴ dμ ≤ C H²,       ∫ |∇(G³)| dμ ≤ C H.

For the first integrate div(|∇uᵢ|² ∇uᵢ) against uᵢ minus its
mean. This bounds ∫|∇uᵢ|⁴ by C H ‖∇²uᵢ‖₂ ‖∇uᵢ‖₄² by
Cauchy–Schwarz. Apply (3) and sum over the two symbols. For
the second apply Cauchy–Schwarz to C G² Σᵢ|∇²uᵢ|.

For a sufficiently large absolute B₀, choose regular values
Lⱼ ∈ [2^j B₀,(3/2)2^j B₀] with level-set lengths

    length{G=Lⱼ} ≤ C H/(2^j B₀)³,       j≥0.

This follows from coarea for G³ and Sard's theorem (positive
levels are smooth away from G=0). Only finitely many levels
are nonempty. Each regular level is a finite union of closed
smooth curves. Cover the curves at L=L₀ by closed geodesic
disks of radii equal to their lengths. Merge any intersecting
disks into one disk of radius the sum with center on the segment
between centers, until disjoint. Their total radii are O(H/B₀³),
so their area is small. The complement is connected and avoids
the level. Since μ{G≥L} ≤ C H²/B₀⁴ is small, the complement
must have G<L. Hence the high set {G≥L} is covered.

We also claim that the length of the scalar image uᵢ({G≥L})
is at most C H/B₀². For each strip Lⱼ<G<Lⱼ₊₁ every connected
component, including its closure, lies in a single small disk
of the cover with bounded-distortion planar coordinates. Its
intrinsic diameter allowing boundary paths is at most a constant times
its boundary length. To see this in local coordinates with
bounded distortion, the Euclidean diameter is bounded by the
perimeter by projecting onto a line through any two points.
Join interior points by a segment and replace excursions outside
the component by arcs of its boundary curves. Each boundary
curve is a simple closed curve. The component lies entirely on one side, and the curves are disjoint. Thus by
Jordan separation the path must return across the same curve
before reentering the component. At the first exit take an
arc directly to the last return on that curve, so no curve is
needed twice. One may perturb the segment slightly to arrange
transverse crossings. Thus the path length is at most
the diameter plus the perimeter. Consequently the oscillation
on the component is at most C Lⱼ₊₁ times its perimeter. Sum over
the strips. Each boundary loop occurs at most twice, and its
own image length is at most the gradient bound on that loop
times its length. The resulting geometric series gives the claim.
Choose B₀ large enough that this scalar image length is ≤H/2.
When H=0 the same conclusions hold with an empty high set.

### The two cases

Take a maximal 4w-separated family in {F=0, G≤L}.

* **Many centers.** If there are at least t⁻⁶, use that many
  rounded up and k=t⁻¹⁰. At each center choose ξₐ parallel
  to both smoothed gradients, arbitrary when both vanish.
  The leading Poisson term with those gradients vanishes at
  the center. Using (5) and summing over disjoint disks, the
  combined L² gradient error costs O(w), and the changes from
  parallel transport and the position vector cost O(w) also
  because G≤L at the centers. The cutoff error is O(1/w)
  since the combined L² size of the center gradients on the
  disks is O(w√R) and A=1/(w√R). Therefore

      ‖{hᵢ,f}‖₂ ≤ C (1/w + A k w) ≤ C t⁻⁷.

  Here A≤t⁻⁴.

* **Few centers.** Otherwise H≤Ct. To see this, choose the uᵢ
  with oscillation H. Each of its levels contains a zero of F.
  Maximize the other function on that level and use Lagrange
  multipliers, or a vanishing gradient if the point is critical.
  Levels attained only at zeros with G>L account for scalar
  length at most H/2 by the image bound. The rest are covered
  by the values on the 4w disks of our family. Each such disk
  has oscillation O(w). Indeed by (5), bounded center gradients
  and the H² estimate, ‖∇hᵢ‖₂ on the concentric 6w disk is O(w).
  Apply Poincaré there about its mean and compare that mean to
  the mean on the w disk. The smoothing density bound gives
  ‖∇uᵢ‖∞ ≤ C on the 4w disk. Thus H/2 ≤ C w t⁻⁶ = C t.

  All zeros are now covered by disks of total radii O(t), using
  also the high-set cover above. Merge to disjoint disks as before.
  Their area is O(t²). The complement is connected and F has
  constant sign on it. Since ∫F dμ=0 by Stokes' theorem
  (4πF dμ=d(u₁ du₂)) and ‖F‖₂ ≤ C H, this gives

      ∫ |F| dμ ≤ C t H ≤ C t².

  Use a maximal 4w-separated family on the whole sphere, so
  R is comparable to w⁻² by area and A=O(1). Put k=t⁻⁸.
  On each ball choose a point b satisfying both

      |F(b)| ≤ 4 average_B |F|,
      Σᵢ |∇uᵢ(b)−(∇uᵢ)_B|² ≤ 4 average_B Σᵢ |∇uᵢ−(∇uᵢ)_B|².

  Such a point exists by Markov's inequality. The matrix
  with rows the two tangent gradients at b has smaller singular
  value ≤ √|F(b)| since the absolute determinant is |F(b)|.
  Choose a tangent direction whose oriented products with both
  gradients have magnitude ≤ √|F(b)| (rotate a minimizing right
  singular vector by π/2), and parallel transport it to the center.
  The combined L² norm of the gradient variations about the
  chosen values is O(w) by disk Poincaré and (3), including the
  O(w) error replacing ∇uᵢ by ∇hᵢ. The center values as piecewise
  constant vectors on the balls have bounded L² norm, so changes
  from transport and position also cost O(w). The integral of
  the squared leading coefficient at the chosen values costs
  at most C k² Σ_B μ(B)|F(b)| ≤ C k² ‖F‖₁. Hence

      ‖{hᵢ,f}‖₂ ≤ C (1/w + k ‖F‖₁^(1/2) + k w) ≤ C t⁻⁷.

In both cases A/(√N k²) ≤ C N^(−55/46), A k ≤ C N^(14/23)
and 3/2−7/23=55/46. Substituting into (4) proves (1).
The argument uses only the finite-spin operator, the probe
budget and the observation model above. No continuum fluid
approximation or genericity assumption is used.

## Verification

Run `python3 -B checks/verify_sphere_two_probes.py`. The checker
uses only rational arithmetic from the standard library. It
integrates coherent matrix entries by the beta integral. For
u = x₁+i x₂, z = x₃, E = S₁+i S₂, Z = S₃ the controls are

    T_{u^m} = 2^m E^m / ((N+1)⋯(N+m)),
    T_{z²} = (4Z² + (N+1)I) / ((N+1)(N+2)),
    T_{zu^m} = (Z T_{u^m} + T_{u^m} Z) / (N+m+1).

In particular [T_{z²},T_{u^m}] equals the leading Poisson term
4m T_{zu^m}/(N+1) times **(N+m+1)/(N+2)**. This tests the sign
and a nonzero correction when 1 < m < N−1. Use the complex
linear extension for this check. The checker tests all 496 bands
1 ≤ m < N at N = 2,…,32, including their Casimir eigenvalues
and bₘ, and separately checks the powers of N in (4).
The packet argument and uniform inequalities are written proofs.
