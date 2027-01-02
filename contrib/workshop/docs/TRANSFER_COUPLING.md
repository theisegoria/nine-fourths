# A two-increment ambiguity with identical modal work

The [cubic gap construction](CUBIC_GAP.md) uses the six complex
coordinates and the signed perturbation below. A separate
[increment argument](INCREMENT_BUDGET.md) gives a simpler
counterexample, a direct estimator and its conditioning limits.

Consider homogeneous laws on real, mean-free, solenoidal fields in the
finite three-dimensional periodic Fourier cube, with finite fourth
moments. Here mean-free means that each realization has zero spatial
mean. A vector increment is Δ_h u(x)=u(x+h)−u(x). All simultaneous
increments use a common base point x unless explicitly stated. We know the joint law
for each specified tuple of displacements. This is more information
than a distribution averaged over directions or lengths.

Let N(u) be the Fourier cutoff and Leray projection of (u·∇)u. For
the recorder

    L u + y₀ + Σ_{a=1}^d f_a(u) y_a ,

allow any fixed linear L, constant y₀, fixed real output vectors
y_a and arbitrary measurable scalar features f_a. Cost is measured by
the number d of fixed nonlinear output directions. We minimize the
expected squared error in the full Fourier energy norm.

* Joint laws of **three** simultaneous vector increments determine
  the entire minimum error curve as a function of d, including the
  best affine error. Moments through degree four already suffice.
* Joint laws of **two** simultaneous vector increments do not. The
  counterexample uses only six complex velocity coefficients at
  cutoff K=2. The laws agree on all input moments through degree
  three, hence all mode covariances. Under a coupling they agree
  sample by sample on the entire vector of complex modal transfers
  and can have strictly positive expected outward energy flux.
  The two-increment laws and the transfer laws are matched
  separately. The input energy laws and the expected squared
  update norms also agree.
  Yet at the same relative squared tolerance one law needs seven
  nonlinear output directions and the other needs six.
* This is a fixed-size statistical separation. It gives no asymptotic
  exponent, arithmetic circuit lower bound or claim of stationary
  Navier–Stokes dynamics.

### Why the covariance is sufficient

Let U denote the real input coordinate vector and Y the real output
vector in orthonormal bases. Affinely regress Y on U. Write R for the
residual and λ₁≥λ₂≥…≥0 for the eigenvalues of

    C_R = Cov(Y) − Cov(Y,U) Cov(U)^† Cov(U,Y) ,

where † is the Moore–Penrose inverse. The minimum mean squared error is

    Σ_{j>d} λ_j .                                             (1)

Indeed fix the output subspace S of dimension at most d. Scalar
features can fill S exactly by projecting the residual into S since
Y is a function of U. In S⊥ the optimum is the corresponding
projection of the affine regression, by its orthogonality to every
affine feature. Minimizing the remaining trace over S keeps the
largest d eigenvalues. This follows by expanding in an eigenbasis
and observing that a rank-d orthogonal projection places weights
between zero and one with sum d. The formula allows singular input
covariance. A fixed linear addition to N, such as a viscosity term,
does not affect the minimum absolute error.

## Three increments reconstruct the needed moments

Use normalized spatial integrals on the 2π torus. For k≠0,

    u_k e^{ik·x} = ∫ e^{−ik·h} Δ_h u(x) dh .

In particular two simultaneous increments determine the covariance
of all velocity coefficients. Homogeneity makes ordinary moments
of the Fourier coefficients zero unless their wavevectors sum to
zero. Three increments therefore give all input moments through
degree three by multiplying these formulas and integrating, with
conjugation handled by u_{−k}=conjugate(u_k).

For fourth moments the key is that N is a fixed linear map on
the pointwise stress u⊗u, since ∇·(u⊗u)=(u·∇)u. In fact all moments

    M(x,z,w) = E[u_a(x) u_b(x) u_c(z) u_d(w)]                (2)

are recoverable, including the ones with w=z needed for the stress
covariance. Write Δ(x,y)=u(y)−u(x) and begin with the known function

    H(x,y,z,w) =
      E[Δ_a(x,y) Δ_b(x,y) Δ_c(x,z) Δ_d(x,w)] .

Let C_z subtract the spatial average in z, with other arguments
fixed, and define C_w likewise. Mean-freeness in every realization
implies

    F = C_z C_w H
      = E[Δ_a(x,y) Δ_b(x,y) u_c(z) u_d(w)] .

These integrations act on measured moments. No fourth displacement
needs to be observed simultaneously. On averaging in y, both
cross terms disappear by mean-freeness again. Thus

    G(x,z,w) = ∫ F(x,y,z,w) dy
             = M(x,z,w) + ∫ M(y,z,w) dy ,

    M(x,z,w) = G(x,z,w) − (1/2) ∫ G(y,z,w) dy .              (3)

This argument needs no parity, isotropy or nondegeneracy of the
input covariance.

The two-increment data alone already give the full mixed covariance
of velocity and update. In (3), drop the fourth factor, and center
only in z. This gives E[u_a(x) u_b(x) u_c(z)] from two displacements.
Therefore the best affine fit as a map on the input support is
fixed by the data. Its residual energy still needs information on
the update.

### Finite measurement rule

For a rectangular Fourier cutoff |k|∞≤K, evaluate H at a base
point 0. Each coordinate of the y displacement in H has Fourier
degree at most 2K, those of z,w at most K. Hence tensor product
grids of 4K+1, 2K+1 and 2K+1 points **per axis** respectively
give exact trigonometric interpolation of H, with arbitrary
positions following by homogeneity. Averaging formulas (2)–(3)
can instead be carried out throughout on a common (4K+1)³
periodic grid. The grid resolves the degree-2K product u⊗u, and
one can recover its non-aliased Fourier coefficients there. No
uniform stability under noisy or sparse sampling is claimed.

## Two increments can miss a covariance split

Use the six complex coordinates

    x₁, x₂, y₋₁, y₀, y₁, y₂ .

Write x_{−s}=conjugate(x_s). On the periodic cube with coordinates
(ξ,υ,ζ) use the field

    u = (0, X(ξ), Y(ξ,υ)) ,
    X = Σ_{s∈{−2,−1,1,2}} x_s exp(isξ) ,
    Y = Σ_{t∈{−1,0,1,2}} y_t exp(i(tξ+υ)) + complex conjugate .

This is real, solenoidal and mean-free. It obeys the rectangular
cutoff K=2. The convective term is (0,0,X∂_υ Y), already solenoidal.
The nonzero candidate output coefficients, plus their conjugates,
are

    N_{(r,1,0)} = i e_z B_r ,
    B_r = Σ_{s+t=r} x_s y_t ,         −2≤r≤2 .              (4)

All formulas use positive convective sign. The usual Euler vector
field has its negative, with identical approximation errors.

### A differential operator invisible to two increments

Use Wirtinger derivatives, with ∂_z=(∂_Re z−i∂_Im z)/2. For a
negative x index ∂_{x_{−s}} means ∂ over the conjugate coordinate.
Take the determinant D of the following matrix of commuting
derivatives. Entries name their differentiation variable and 0
denotes the zero operator.

    0       x₋₁     x₁       x₋₂
    x₁      0       x₂       x₋₁
    y₁      y₀      y₂       y₋₁
    ȳ₀      ȳ₁      ȳ₋₁      ȳ₂

The wavevector of each entry is α_i−β_j, using two coordinates
and suppressing the zero third coordinate, with

    α = ((0,0),(1,0),(1,1),(0,−1)) ,
    β = ((0,0),(1,0),(−1,0),(2,0)) .

The first two rows have velocity polarization e_y and the last
two e_z, denoted by b_i. The sums of the two frequency lists
agree, Σ_i α_i = Σ_j β_j. Thus every nonzero
determinant term has total frequency zero and D commutes with
translations. Use P=Re D on real densities.

A characteristic function of two common-base increments tests

    exp(i Σ_{l=0}² η_l · u(p_l)),             Σ_l η_l = 0 .

Each derivative contributes i times the corresponding entry in

    g_{ij}=Σ_l [(b_i·η_l) exp(i α_i·p_l)] exp(−i β_j·p_l) .

The two missing zero-mode entries give zero automatically since
Σ_l η_l=0. This matrix is a sum of three rank-one matrices.
Therefore det(g)=0. The conjugate operator also kills the test
because its symbol uses the conjugated waves. Integrating by
parts shows that P applied to any rapidly decreasing smooth
density produces a signed perturbation with zero pushforward
under every such pair of increments. This implies equality
of full joint laws by uniqueness of characteristic functions,
well beyond just fourth-moment matching. All moments of the
input through degree three are unchanged as well.

### A work-preserving coupling

Write z for the six complex coordinates, and

    φ_ρ(z) = (ρ/π)⁶ exp(−ρ ‖z‖²),      ν = P φ_{3/2} .

Use the same symbol for a density and its measure against complex
Lebesgue measure. For q=9/8, define

    S(x,y) = (q x, y/√q) .

The real Jacobian is q⁴ q⁻⁴=1. This just rescales the two observed
velocity components and commutes with translations and increments.
It follows that S_*ν likewise has zero projections on all
two-increment tests. From (4), N(Su)=√q N(u). Consequently
the entire complex vector

    W_k(u) = conjugate(u_k) · N_k(u)

is unchanged by S, since only the y modes of the input have
nonzero pairing with the output. Every full modal work vector
Re W, every shell sum and every flux across a spectral cut is
therefore unchanged by S.

Take ε=1/256. Consider the laws

    μ₀ = (1 + η h) φ₁ ,
    μ₁ = μ₀ + ε(S_*ν − ν) ,                                  (5)

where η is either 0 or 1/256. Use the translation-invariant odd
function h(u)=tanh(J(u)), with

    J = Σ_{|k|∞=1} Re W_k .

The normalization follows from oddness and integration by parts.
Both laws are translation invariant. For η>0 they have the common
strictly positive mean outward flux η E_{φ₁}[J tanh J]. Indeed J=2 for
x₁=1, y₁=i, y₂=1, all other independent coordinates zero, and it
remains nonzero on an open neighborhood. With the convention
∂_t u=−N(u), J is the nonlinear energy loss of the low shell.

The following density bound, proved below, ensures both positivity
and a direct coupling,

    ε ( |ν| + |S_*ν| ) ≤ (231/256) φ₁ < μ₀ .               (6)

Writing ν=ν⁺−ν⁻, couple μ₀ and μ₁ identically on their common
submeasure μ₀−ε(ν⁺+S_*ν⁻). On ε ν⁺ pair z with Sz, and on
ε ν⁻ pair Sz with z. This coupling gives identical W in every
paired realization. It need not match the realized increments in
that coupling. The equality of increment laws is a separate
marginal assertion.

### Explicit positivity check

Set A=|x₁|²+|x₂|² and B=Σ_t |y_t|². Differentiating φ_ρ gives
a quartic part bounded by 2ρ⁴AB φ_ρ, by Hadamard's determinant
inequality. The squared row norms of the table of variables
are ≤2A, ≤2A, B, B. The lower-degree terms arise only when
two derivatives pair a coordinate with its conjugate. Frequency
balance implies the remaining two rows then also form a conjugate
pair. The six fully paired determinant terms have signed
multiplicities

    |x_s|² · |y_t|²          t = −1     0     1     2
    s = 1                         1    −1     1    −1
    s = 2                         0     1    −1     0 .

The zero row sums and zero total remove the pure x quadratic
and constant terms. The pure y quadratic is bounded by ρ³B φ_ρ
since the column sums are (1,0,0,−1). Thus

    |ν(z)| ≤ (2ρ⁴AB + ρ³B) φ_ρ(z),         ρ=3/2 .

For S_p(x,y)=(px,y/√p), evaluate |(S_p)_*ν|/φ₁ at S_p z.
Using t exp(−ct)≤1/(ec) < 3/(8c) for c>0 bounds the ratio by

    ρ⁶ [ 2ρ⁴ (3/8)² / ((ρ−p²)(ρ−1/p))
             + ρ³ (3/8) / (ρ−1/p) ] .

This is 767637/8192 < 94 at p=1, and 15411789/112640 < 137
at p=9/8. Adding these proves (6).

A further consequence is identical input energy laws. Condition on
A,B under φ_ρ. The terms with unpaired phases average to zero. Each
paired quartic has conditional mean AB/8 before its sign, because
the x and y groups are independent and spherically symmetric. Their
signed coefficients sum to zero. The quadratic correction likewise
averages to zero. Thus the signed projection of ν under (A,B) is
zero, as is that of S_*ν since S acts by (q²A,B/q). In particular
the full law of the normalized kinetic energy A+B agrees. Even the
entire X-only and Y-only marginal field laws match separately by
integrating the derivatives in the other group. No simultaneous
matching of all these observables is used.

### Exact spectral split

Each mode (r,1,0) has a distinct frequency up to sign. Homogeneity
makes their covariances diagonal and each real sine/cosine pair
is isotropic. With normalized modes √2 cos and √2 sin, each
eigenvalue in a pair equals E|B_r|². The odd bias contributes
nothing to this even moment. Under φ₁, circular Gaussian
independence gives the number of terms in B_r. Integration by
parts computes the perturbation as P|B_r|², a constant since D
has order four. The resulting table is

    r                             −2    −1     0     1     2
    E_{φ₁} |B_r|²                  2     2     3     3     2
    P |B_r|²                       0    −2     0     0     2 .

Here is a short way to reproduce the derivative row. For each of
the 14 surviving permutations π, write (a,0),(d,0),(v,1),
(w,−1) for its four selected waves. Add

    sign(π) [ 1_{a+v=r} + 1_{d+v=r} ] .

The two choices determine which x derivative falls on B_r and
which on its conjugate, including the multiplicity when a=d.
The two remaining derivatives hit the y and conjugate y
variables. The total wave sum being zero enforces the other
pairing automatically.

Let δ=ε(q−1)=1/2048. From (4), scaling multiplies |B_r|² by q.
The new variances under μ₁ are therefore

    (2, 2−2δ, 3, 3, 2+2δ) ,

each repeated twice. The expected total output energy is 24 for
both laws. When η=0, affine regression vanishes by parity and
homogeneity. The exact absolute squared errors in (1) are

    real directions d              5         6          7
    μ₀                            10         8          6
    μ₁                            10−2δ      8−4δ       6−4δ .

For η>0 the regression correction to each residual covariance
matrix is the same positive semidefinite subtraction. Its trace
is at most 24η². Indeed U and N remain centered, the input
covariance remains unchanged, and

    E[N ⊗ U] = η E_{φ₁}[(h N) ⊗ U] .

The regression energy is bounded by η² E_{φ₁} ‖h N‖² by
orthogonal projection. So each minimum above decreases by at
most 24η². Since 24/256² < 2δ, the minimum number of directions
to achieve relative squared error at most

    (8−2δ)/24 = 8191/24576

is exactly seven for μ₀ and six for μ₁, also with the strictly
positive common mean flux.

### Robustness to a full input space

The example can have full topological support and positive definite
input covariance on the entire solenoidal, mean-free K=2 space.
Mix each law with probability θ=1/65536 of the same centered
isotropic Gaussian on this whole space, scaled so that E‖N‖²=24.
This scaling is possible since N is quadratic and nonzero. Use
the identical Gaussian sample in both copies on that branch.
Every matching property survives, including positive mean flux
when η>0. The mixture still has a singular component.

If e_i(d) denotes a displayed table entry, the mixed minimum lies
between (1−θ)(e_i(d)−24η²) and (1−θ)e_i(d)+24θ. The lower bound
follows by discarding the added branch. The upper bound uses only
projection onto the original top d output directions, ignoring any
affine improvement. Both bounds retain the seven-versus-six result
at exactly the same threshold.

### What is established

The observation counted here is a tuple of **common-base** vector
increments for each specified set of displacements. Two increments
with unrelated bases may involve four points and give a different
measurement model. In fact **two** independently based simultaneous
increments Δ(x,y), Δ(z,w) already suffice. Form the product of their
respective component pairs, and average over y,w. With
T_{ab}(x)=u_a(x)u_b(x), this returns

    E[(T_{ab}(x)+∫T_{ab})(T_{cd}(z)+∫T_{cd})] .

In each of x and z invert I+average by I−average/2 to recover
E[T_{ab}(x)T_{cd}(z)]. The lower moments follow as before.
Three common-base increments can synthesize the two independently
based ones by subtraction. Two simultaneous **velocity values**
also determine all needed velocity and stress covariances directly.

The result concerns the statistical dimension of a nonlinear
output correction, with its scalar feature costs unrestricted.
Both laws are admissible distributions of finite Galerkin initial
conditions. Neither stationarity, isotropy, an inertial range nor a
physical mechanism connecting the two 9/4 exponents follows.

Run `python3 -B checks/verify_transfer_coupling.py` in normal mode so
assertions are active. It expands the entire characteristic symbol
as a Laurent polynomial for two and three increments, computes the
projected convolution and its covariance by direct monomial
differentiation, checks positivity bounds and both rank thresholds
in exact rational arithmetic, and tests (3) on a finite example.
The general claims follow from the proofs above.

The strategy of making an alternating symbol vanish belongs to the
general theory of incomplete one-dimensional projections. See
[Cuesta-Albertos, Fraiman and Ransford, Theorem 3.5](https://personales.unican.es/cuestaj/CramerWold.pdf#page=5).
The specific choices of waves, work-preserving scale and convolution
are needed for the velocity update here.
