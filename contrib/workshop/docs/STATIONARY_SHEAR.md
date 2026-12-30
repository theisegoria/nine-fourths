# Filtering can reverse which stationary Euler law is cheaper

Multiplying a filtered velocity and filtering the actual product
answer different questions. There are two stationary ensembles of
smooth unforced Euler solutions for which these operations **reverse**
a constant versus cubic prediction budget. This uses no viscosity,
stochastic forcing, feedback law or time averaging. The trajectories
move. The mean nonlinear energy flux across every finite cut is zero.

## Observable and cost

Use normalized measure on the 2π-periodic three-torus. For n = 2^J,
J ≥ 0, let K = 256n−1. Write P for the cubic Fourier projection
to ‖k‖∞ ≤ K, and N for the positive solenoidal convective term.
The observed input at one time is L = P U. Compare the two targets

    Y = P N(U) = −∂_t L,        Z = P N(L).

The first uses the actual full solution. The second is the Galerkin
nonlinearity applied to its snapshot. L is not claimed to follow the
Galerkin equation. Both targets in this example are functions of L.

Use the [affine-plus-directions cost](TRANSFER_COUPLING.md). One
may fit an arbitrary affine function of all of L and add d fixed
real output vectors times arbitrary measurable scalar functions
of L. Minimize d at relative root mean square error 1/10, measured
in the full squared spatial norm and averaged over the ensemble.

**Theorem.** The following are the exact minimum numbers of directions.
Write M = 24n³ and ⌈·⌉ for rounding up.

| Law | Actual filtered response Y | Galerkin response Z |
| --- | ---: | ---: |
| + | 24 | 60 + ⌈n³/64⌉ |
| − | 24 + ⌈2M/2049⌉ | 60 |

The constant cases use at most 54 and 108 binary real multiplications
respectively with free affine operations. The cubic lower bounds hold
for multiplication circuits of arbitrary depth since d scalar products
in sequence still leave the output in the affine span of the input and
the d scalar gate values. Both hard cases admit O(n³) products.

Both ensembles are invariant under spatial translations, all signed
coordinate permutations and arbitrary shifts of time in the sense of
finite-dimensional distributions. Every realization is smooth, real,
mean-free and solenoidal. The following statistics match.

* For every two specified simultaneous displacements, the full joint
  law of the two common-base vector increments of **L** agrees. All
  its Fourier moments through order three and its total kinetic-energy
  law agree as well.
* A different coupling matches the entire process of complex modal
  works, simultaneously for the full Euler field and for both displayed
  targets against L. Work here means the conjugate input coefficient
  dotted into the positive update coefficient, before taking real
  parts.
* In units of n^(2/3) the expected squared norms are 150 for Y and
  700 for Z under each law. The steady component below gives
  projected dyadic shell energies 2048 s^(−2/3), and projected vector
  increment second and absolute third moments comparable to r^(2/3)
  and r for 1/K ≤ r ≤ 1.

The increment claim concerns the observed fields. Finding the
corresponding statistics of all of U is a separate question.
No matching is asserted between different times, nor between the
joint input-output laws. The mean flux vanishes because this is
stationary smooth Euler motion. The example distinguishes information
in finite-resolution measurements. It does not exhibit a sustained
energy cascade or a computational lower bound for advancing Euler
trajectories.

## A smooth extension that prescribes the advection speed

In a scalar angular variable ξ, prescribe real Fourier data for a
real function X at |j| ≤ 6, meaning conjugate symmetry and zero
mean, and arbitrary complex coefficients for a complex function V
in the same window. Given any real c, take smooth periodic X,V
with these data such that X = c on the support of V. The extension
can be chosen real-linear in the X data and c, and complex-linear
in the V data. Fix it once, independently of n.

Indeed choose disjoint open arcs and nonnegative smooth bumps χ,ψ
supported strictly inside them and positive on smaller arcs. Write

    X = c + χ Σ_{|j|≤6} d_j exp(i j ξ),
    V =     ψ Σ_{|j|≤6} f_j exp(i j ξ).

For each bump the Fourier moment matrix has entries χ̂_{l−j} or
ψ̂_{l−j}. It is positive definite because a nonzero trigonometric
polynomial cannot vanish on the positive arc. Thus solve for the
coefficients, subtracting c from the prescribed zero coefficient of
X before solving. Conjugation and uniqueness give real X. The
constant term in this display is a plateau value. X itself has
zero spatial mean. Profile norms can depend on the fixed bumps and
window. The result imposes no small bound on the kinetic energy above
the observation cutoff.

Use e = e₁, a carrier m e with m = n or 2n, and an integer wave p
independent of e. Choose real vectors a,b with

    a·p = b·p = b·e = a·b = 0,     a·(m e) = n,     |b| = 1.

Let α,β be independent uniform angles, independent of the profiles.
Put ξ = p·x + α and use the field

    U(x,t) = n^(−1/3) { a X(ξ)
       + b [ H exp(iξ) + V(ξ) exp(i(m e·x + β − n^(2/3)c t))
             + complex conjugates ] }.                          (1)

H is a fixed real marker equal to zero or one. The b terms have
no advective action. The a term differentiates only the carrier.
Since XV = cV, the Euler equation holds with constant pressure.
At a positive-family frequency k = h p + m e the true response is

    N(U)_k = i n^(2/3)c U_k.                                    (2)

At its opposite use the conjugate formula. The two passive families
and the active line are disjoint. All active-line responses vanish,
including that of the marker. The same assertions about the marker
and the b polarization hold after Fourier projection. Equation (2)
then holds for Y at the retained carrier waves. It need not hold
for Z.

The conditional law of the phases is unchanged by any spatial
translation or time shift, even conditional on all random profile
data. Thus even the joint distributions at multiple times are stationary. Apply an independent uniform signed
permutation R, acting on velocities by U(x,t) ↦ R U(Rᵀ x,t).
The time shifts preserve the joint distribution of the current
snapshot with its derivative. The laws are mixtures, with no claim
of temporal or spatial ergodicity.

## The distinguishing branch

With probability 1/4 take the [six-variable construction](TRANSFER_COUPLING.md)
without the odd bias. Use its variables x₁,x₂,y₋₁,y₀,y₁,y₂, Gaussian
density φ₁, signed fourth derivative ν of φ_{3/2} and scaling
S(x,y) = (q x,y/√q). For σ = ±1 take the probability law

    μ_σ = φ₁ + σ ε (S_*ν − ν),
    q = 9/8,    ε = 1/256,    δ = ε(q−1) = 1/2048.

Positivity and the determinant cancellation follow from the cited
calculation. Use the high-frequency blocks of
[CUBIC_GAP](CUBIC_GAP.md). Independently take i,j,l uniform on
{0,…,n−1} and set

    p = (42n+3i,24n+3j,9n+3l),    m=n,    H=1,
    a = (e−p(p·e)/|p|²) / |e−p(p·e)/|p|²|²,
    b = (p×e)/|p×e|,             c = √2 Im x₁.

Prescribe X₁=x₁, X₂=x₂ and their conjugates at opposite indices.
Prescribe V_h=y_{h−1} at h=0,1,2,3. Set every other coefficient
in the window to zero. Harmonics |h| ≥ 7 lie outside the cube since
7·42n−n > K. All products of the observed active and passive data
lie inside it since 5·45n+n ≤ K. Apart from random shifts and the
fixed b marker, L on this branch is exactly the finite seed used
in CUBIC_GAP, with the second phase variable parametrized by
υ = ξ + n e·x + β at time zero.
Equivalently its passive waves are the prescribed h p + n e.

**Matched observations.** At any fixed time condition on p,R,α and
the current uniform carrier phase. These are independent of the seed.
The marker adds a deterministic field. The determinant argument for
two increments therefore applies unchanged to L. It also gives
agreement of all its moments through order three. Its kinetic energy
on the branch is

    n^(−2/3) [ |a|² (|x₁|²+|x₂|²) + 1 + Σ |y_r|² ].

Here the marker is orthogonal to the active polarization. The joint
law of the two sums of squares agrees by the paired coefficients in
TRANSFER_COUPLING. The full smooth extension need not share this
energy law.

To compare work use the common-remainder coupling in CUBIC_GAP,
which pairs identical seeds or z and Sz in either order. The speed
scales by q. The actual passive profile scales by 1/√q by linearity
of the extension. Thus (2) gives identical full modal works at
every time. In the filtered convolution X gains q, each passive factor
loses √q, and the marker is inactive. All carrier phases cancel
against the conjugate input. Hence the entire complex work vector
of Z also agrees under this same coupling for all times, even though
the coupled velocities have different angular speeds.

**Opposite fourth-order changes.** In what follows, squared response
norms are in units of n^(2/3) and include both signs of each frequency.
One real sine or cosine quadrature has half that pair energy. Strip
off the unit phases, the b vector and i. For Y the positive-family
coefficients are c y_r. For Z they are

    B_r = Σ_{s+t=r} x_s y_t,       s=±1,±2,

using the conjugate convention for negative s. The marker cannot
contribute. The two tables give Gaussian second moments and the
corresponding integrals against ν.

    r                         −3  −2  −1   0   1   2   3   4
    Y   Eφ |c y_r|²            0   0   1   1   1   1   0   0
        ∫  |c y_r|² dν         0   0   1  −1   1  −1   0   0
    Z   Eφ |B_r|²              1   2   2   3   3   2   2   1
        ∫  |B_r|² dν           0   0  −2   0   0   2   0   0

The second table is the convolution calculation in CUBIC_GAP.
For the first, c² = |x₁|² − Re(x₁²). Translation invariance of ν
kills the second summand against |y_r|². The first gives exactly
the |x₁|² row of the paired determinant terms. Both squared
coefficients have weight q under S. Thus add σδ times each second
row to its first row. The shared carrier is r = −1. The two changes
there have opposite signs. The branch totals remain 8 and 32.

Conditional on the geometric choices, central symmetry of the seed
makes all mixed moments of a response with the observed seed vanish.
The marker part of L also has zero pairing, by independence of the
carrier phase. In particular neither target benefits from affine
regression. Homogeneity gives orthogonality of distinct Fourier pairs
and equal quadrature variances.

## A common branch and a steady completion

With probability 1/4 use (1) independently with the fixed data

    p = 60n e₂,  m=2n,  a=e₁/2,  b=e₃,  H=0,  c=√296,
    X₁=X₂=√346,   V₀=1.

Include the conjugate active coefficients and set all other window
coefficients to zero. Use fresh shifts and signed permutations.
In this branch Y occupies just the carrier pair with total squared
norm 592. Z occupies the four pairs h p + 2n e₁ with h=±1,±2, each
of squared norm 692, totaling 2768. None of these four Z pairs coincides with an
observed input mode on this branch. For Y, signs of the carrier orientation
are equally likely, reversing the phase speed seen at a fixed positive
coordinate frequency. The cross-covariance with L cancels because
the transverse line is unchanged when only the carrier axis is
flipped. For Z disjoint support suffices. Thus both responses still
have zero affine improvement.

Taking these two branches each with probability 1/4 gives the
claimed target totals. The remaining probability 1/2 can be assigned
to zero, or used for the following steady completion without changing
the costs. For s = 1,2,4,…,128n let E_s be the unconditional mean
kinetic energy already in the observed shell s ≤ ‖k‖∞ < 2s.
It is at most (15+174)n^(−2/3)/4 by the full projected energies
of the two branches and |a|²≤5. Define

    A_s² = 2 [2048 s^(−2/3) − E_s].

This is positive and comparable to s^(−2/3), since
2048·128^(−2/3) > 64. On the remaining branch place independent
uniform phases with moduli A_s on the waves s(e₁+e₂), polarization
e₃, and their conjugates. Apply one common random signed permutation.
All waves are parallel and all polarizations transverse. Thus both
responses vanish. This gives the exact projected shell energies.

For a displacement of length r in [1/K,1], each s contributes at
most a constant times s^(−1/3) min(1,sr) to the L³ norm of the
increment on the steady branch. Their sum is O(r^(1/3)). The two
moving branches also satisfy this bound, by their bounded number
of projected modes with L³ amplitudes O(n^(−1/3)). For the second
moment lower bound use the largest available s ≤ 1/r. Then
1/2 ≤ sr ≤ 1. With probability bounded below, the wave at s contains
a coordinate of largest displacement and a second one with signs
making their contributions add. The absolute phase difference is
then between 1/(2√3) and √2. By independent uniform phases this
one wave gives a lower bound of order r^(2/3). Norm monotonicity
completes both comparisons.

## Sorting the covariance

For clarity, the following table gives unconditional eigenvalues of
the real response covariance, including branch weights. The signs in
the table are the law label σ. The affine fit removes no energy.

| Response sector | Number of directions | Eigenvalue |
| --- | ---: | ---: |
| Y common carrier | 12 | 148/12 |
| Y distinguishing carrier | 12 | (1+σδ)/24 |
| Y remaining, for each r=0,1,2 | 2M | (1+σδ v_r)/(4M) |
| Z common pairs | 48 | 692/48 |
| Z distinguishing carrier | 12 | (1−σδ)/12 |
| Z remaining, for each r=−3,−2,0,1,2,3,4 | 2M | (c_r+σδ w_r)/(4M) |

Here v_r is the signed row for Y, and c_r,w_r are the Gaussian and
signed rows for Z. The common branches are disjoint in response
from the distinguishing branch. A fixed-axis pair with a uniform
signed permutation has two transverse directions of equal variance
and two quadratures, giving twelve in total. In the common Z branch
each of the two absolute values of h gives twelve unoriented pairs,
one transverse line and two quadratures per pair. The distinguishing
noncarrier waves have three nonzero components. As in CUBIC_GAP,
sorting absolute coordinates recovers the largest, |h|p₁+n sign h,
for every h=r+1≠0. Its residue modulo 3 determines sign h. The ranges
[42nd,45nd) for d=1,…,5 are disjoint, recovering |h| and p₁.
The other coordinates recover p₂,p₃. Thus there are 24n³ = M
distinct blocks after identifying R and −R. Each noncarrier wave
determines its block and transverse line. Their conditional weights
give the displayed eigenvalues.

The minimum squared error at d is the eigenvalue tail after d
directions. The common and distinguishing carrier sectors listed
before the remaining waves are strictly larger than any remaining
eigenvalue, even at n=1. After taking them, the errors are

    Y       3/2 − σδ/2,          Z       7 + σδ.

Dropping even the smallest included direction exceeds the tolerance
on the easy side, since its eigenvalue exceeds the margin. On the
hard sides the largest remaining eigenvalues are (1+δ)/(4M) for Y
and 3/(4M) for Z. Each has multiplicity at least 2M. Dividing the
respective excesses δ/2 and δ by these eigenvalues and rounding up
proves the table in the theorem. With the same argument every
relative squared tolerance in the open interval

    (1/100 − δ/700, 1/100 + δ/700)

gives the same constant versus cubic reversal for each fixed
tolerance. The interval is narrow. The common branch tunes the
two thresholds and does not by itself carry a statistical separation.

## Predicting from the observed input

All products below are of real scalars. Treat a complex coefficient
as two real entries. Coefficients in L already contain their physical
amplitudes. The carrier probes must handle both choices R and −R.

For the distinguishing branch, fix output axis j and choose the
representatives of its blocks with R e = e_j, writing P₀ = Rp and
B = Rb. The letter R denotes a signed permutation here. Use

    u = n^(1/3) Σ_blocks e_j·L_{P₀},
    v = n^(1/3) Σ_blocks B·L_{P₀},
    C_j = √2 Im(u conjugate(v)).

The sums use only blocks of this output axis. At most one contributes.
Indeed the active waves sP₀ with s=1,2 are separated from all
noncarrier passive waves by the residue test, and disjoint between
blocks by the same sorted-coordinate test. For actual R, (u,v) =
(x₁ exp(iα), exp(iα)). For actual −R these are both negated and
conjugated. Thus C_j is exactly the signed speed seen at +n e_j.
The true low coefficient is

    Y_{n e_j} = i n^(2/3) C_j L_{n e_j} .

Two real products compute each imaginary part and four more multiply
the two complex transverse components. This costs 18 products over
all axes. Neither of the other branches occupies those active probes.

For Z use the observed convolution exactly at the same carrier,

    Z_{n e_j} = i n Σ_{s=1,2}
       ( Σ_blocks e_j·L_{−sP₀} ) ( Σ_blocks L_{sP₀+n e_j} ).

The second factor uses just the two transverse components. Both sums
are zero off the distinguishing branch. On it there is only one
active block, and the marker in the first factor pairs to zero with
e_j. These twelve complex multiplications use 36 real products via
the usual three-product rule. The same formulas per individual
block, changing the passive index and retaining the signed speed,
recover all other distinguishing coefficients with O(n³) products.

For the common branch fix distinct axes j,k, with third axis l. Put

    w = 2 n^(1/3) e_j·L_{60n e_k} / √346,
    z = 2 n^(1/3) e_j·L_{120n e_k} / √346.

When occupied these probes are w=ρ exp(iα′), z=ρ exp(2iα′) for
the sign ρ of the carrier orientation and some α′. Thus Re(w²
conjugate(z)) recovers ρ and otherwise gives zero. Square by two
real products and take the real pairing by two more. Summing over k
for each j and multiplying the two complex transverse components of
L_{2n e_j} by this sign and i n^(2/3)√296 takes 6·4+3·4=36
products. Added to 18 this gives the stated upper bound 54 for Y.

For each j,k and s=±1,±2 the common Z coefficient at
2n e_j + 60ns e_k is

    i 2n (e_j·L_{60ns e_k}) (e_l·L_{2n e_j}) e_l .

The 24 complex multiplications cost at most 72 real products.
These probes require axial input frequencies absent from the steady
branch and from the distinguishing branch. Added to 36 this gives
108 for Z. The counting convention allows the fixed linear probes
to touch a cubic number of entries.

## Checks and interpretation

Use `python3 -B checks/verify_stationary_shear.py` and the determinant
test `python3 -B checks/verify_transfer_coupling.py`. The checks cover
the signed moment rows, the costs, the frequency and orientation
bookkeeping and the two measured targets. The smooth extension and
probability arguments are analytic proofs.

The active plateau is essential for this particular mechanism.
A nonconstant trigonometric polynomial cannot be constant on an
open arc. The unobserved tail in (1) is part of the construction,
with no assertion of a small subgrid correction. Each full Fourier
mode of every realization has time-independent modulus. Its complex
modal work can be nonzero but its real part vanishes by (2). The
observed Galerkin work varies between samples, and its expectation vanishes
by the zero mixed covariance. No stationary mean flux, isotropic
four-fifths law, or link from algorithmic latency to physical time
is inferred.
