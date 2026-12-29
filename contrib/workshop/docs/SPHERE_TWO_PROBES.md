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

    D_N = N^(55/46) / √(log N).

With fixed offsets of Frobenius norm at most M > 0, the worst-case
state error is at least c D_N ε/M for every ε > 0, even for a
nonlinear decoder. For deterministic adaptive offsets subject to
the same budget the bound holds for

    0 < ε ≤ M² / D_N.

Each additive velocity error may be adversarial with Frobenius
norm at most ε. States are unrestricted. In particular a uniform
O(N^(7/6) ε/M) guarantee for all noise levels is impossible,
since 55/46 − 7/6 = 2/69. The constants are independent of
N, M, ε and the offsets. A randomized design fixed in advance
also obeys this bound for each realized pair. This is not an
expected-risk bound against a state chosen before the draw.
A [weighted pair](SPHERE_WEIGHTED_PAIR.md) gives an upper bound
of order N^(17/14) ε/M. The optimal exponent and the adaptive
large-noise regime remain open. It does not obstruct
exact recovery at zero noise.

It suffices to prove that for **every** pair t₁,t₂ in the budget
there is a physical unit state v with

    maxᵢ ‖J(tᵢ)v‖ ≤ C M / D_N,     ‖L⁻¹v‖op ≤ C / D_N.          (1)

Indeed Q(v) has norm at most 2C/D_N since ‖v‖ = 1. Put δ = c D_N ε/M.
At t = 0,t₁,t₂ the true answers for states ±δv are
Q(t)+δ²Q(v)±δJ(t)v. With fixed offsets, report their midpoint.
For adaptive offsets use t₁,t₂
on the path of the exact zero-state answers and give those very
answers Q(t) on both inputs. In the latter case the noise required
is at most C c ε + 2C c² D_N ε²/M², at most ε for small enough
absolute c in the stated regime. Thus one error is at least δ.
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

    ‖hᵢ‖_{H²} ≤ C,     ‖∇hᵢ‖∞ ≤ C √log N,     ‖∇²hᵢ‖∞ ≤ C √N.      (3)

Indeed on a unit degree-d harmonic the L² gradient norm is √λ,
λ=d(d+1), and the squared Hessian norm is λ²−λ by integrating
by parts and commuting derivatives (unit sphere Ricci curvature
one). These integrated identities are diagonal by degree.
On an orthonormal basis of degree d the pointwise sums of the
squared derivative norms are constant by rotation invariance,
so equal (2d+1) times the respective integrals for a single
unit harmonic. Cauchy–Schwarz with coefficient weights λ² gives
the last two estimates using Σ_{d≤√N, d≥1}(2d+1)/λ = O(log N)
and Σ_{d≤√N}(2d+1)=O(N).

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

Two elementary controls on the gradient of h=hᵢ will be useful.
For a ball B of radius w, the mean squared oscillation of the
ambient vector g=∇h from its average g_B satisfies

    ∫_B |g−g_B|² dμ ≤ C w² ∫_B |∇g|² dμ.

This is the disk Poincaré inequality in normal coordinates with
uniformly comparable measures and metrics. For estimates at the
center a, telescope means across concentric annuli of radii
[r/2,r], r=w,w/2,… down to r ≤ N⁻⁸. First compare the
outer annulus to the ball. The squared difference of consecutive
means is bounded by C times the integral of |∇g|² on their union
by the rescaled Poincaré inequality on [r/4,r]. These unions have
bounded overlap, and at the final scale use (3) to compare with
the center value. This gives

    ∫_B |g−g(a)|² dμ ≤ C w² [ log N ∫_B |∇g|² dμ + N^(−10) ].    (5)

Uniform Poincaré constants here need only the fixed unit disk
and fixed annulus. Parallel transport of a unit vector changes
its ambient value by O(w), and the same holds for x over B.
The resulting O(Akw √log N) error is absorbed by O(A√log N/w).

Set F={h₁,h₂}. Choose a maximal 4w-separated set of zeros of F.
Such zeros exist since ∫ F dμ=0 by Stokes' theorem (in the usual
orientation 4πF dμ = d(h₁ dh₂)).

* **Many zeros.** If there are at least N^(6/23) centers, use
  that many rounded up and k=N^(10/23). At each center pick ξₐ
  on the line of the nonzero gradients, choosing any direction
  if both vanish. The leading Poisson terms at a vanish. Estimate the
  variation by (5) and sum over disjoint balls using (3).
  The variation term costs at most C A k w √log N in L².
  The cutoff term costs C A w √R √log N / w. Thus

      ‖{hᵢ,f}‖₂ ≤ C √log N (1/w + k/√R) ≤ C √log N N^(7/23).

  Here A ≤ N^(4/23).

* **Few zeros.** Otherwise the zeros are covered by closed balls
  of radius 4w with total radii ≤4 N^(−1/23). Merge any two
  intersecting balls into a ball of radius the sum, taking the
  center along a minimizing geodesic. Iterate until the closed
  balls are pairwise disjoint. Their total area is O(N^(−2/23)).
  Their complement is connected (paths can detour around finitely
  many disjoint disks) and F has constant sign there. Since
  ∫F=0 and ‖F‖∞ ≤ C log N, this gives

      ∫ |F| dμ ≤ C N^(−2/23) log N.

  Use a maximal 4w-separated family on the whole sphere, so
  R is comparable to w⁻² by area and A=O(1). Put k=N^(8/23).
  On each ball choose a point b satisfying both

      |F(b)| ≤ 4 average_B |F|,
      Σᵢ |∇hᵢ(b)−(∇hᵢ)_B|² ≤ 4 average_B Σᵢ |∇hᵢ−(∇hᵢ)_B|².

  Such a point exists by Markov’s inequality. The matrix
  with rows the two tangent gradients at b has smaller
  singular value at most √|F(b)|
  since the absolute determinant is |F(b)|. Choose a tangent
  direction whose oriented products with both gradients have
  magnitude ≤ √|F(b)| (rotate the minimizing right singular
  vector by π/2), and parallel transport it to the center.
  The combined L² norm of the gradient variations about the
  chosen values is O(w) by the disk Poincaré estimate and (3). The
  integral of the squared leading coefficient at those values
  costs at most C k² Σ_B μ(B)|F(b)| ≤ C k² ‖F‖₁. Thus

      ‖{hᵢ,f}‖₂ ≤ C (√log N / w + k ‖F‖₁^(1/2) + k w)
                  ≤ C √log N N^(7/23).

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
