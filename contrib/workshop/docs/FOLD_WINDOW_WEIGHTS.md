# Exact finite fold readings with designed weights

For [Nine Fourths #415](https://github.com/todd866/nine-fourths/issues/415)
and [Workshop #5](https://github.com/todd866/workshop/issues/5).
This written result uses the [paired reading and response](https://github.com/theisegoria/nine-fourths/blob/e87c2c626d67bbed85433184bfb8cd97d7d01841/contrib/workshop/lean/mathlib/Unification/FoldWindow.lean#L110-L134)
and Workshop's [definition of Bump](https://github.com/todd866/workshop/blob/dd89ff7b1537c5123b92a3b954649188736da953/lean/mathlib/Unification/FoldClock.lean#L72-L104).
Run `python3 -B checks/verify_fold_weights.py` from the Workshop root.
The tests check finite algebraic identities. The existence proof below
is independent of those tests.

## The choice of weight changes what is possible

Let N = n³ ≥ 2. List the N total angular frequencies λₓ of the paired
characters, one per triple. A reading is the normalized weighted
integral of exp(i(λₓ−λᵧ)t) over [0,T]. Every ordered pair occurs.
The target is one for x = y and zero otherwise. T measures label
length. If two totals coincide, the target is impossible for any clock.

Suppose the totals are distinct and the fixed cut contains at least
two primes. Let G consist of the distinct positive differences.
**Every T > Σ_{g∈G} π/g admits a strictly positive continuous Bump
giving the exact triangle tensor.** The weight can depend on the
frequencies and T. For a minimum separation δ this sufficient length
is at most (π/δ) Σ_{j=1}^{N−1} (N−j)/j, by sorting the totals and
counting gaps with j intervening steps.

In particular this works with independent prime blocks carrying
distinct characters in each block. Equality of totals would imply a
vanishing integer combination of prime logarithms, hence equality
of the exponents by unique factorization and equality of all three
labels by disjointness. The earlier [uniform obstruction](https://github.com/theisegoria/nine-fourths/blob/e87c2c626d67bbed85433184bfb8cd97d7d01841/contrib/workshop/lean/mathlib/Unification/FoldWindow.lean#L338-L350)
still holds under its stated hypothesis. The uniform weight is a
specific choice.

### From an atomic rule to a strictly positive continuous clock

It suffices to exhibit a probability measure on [0,L] with all
G-moments zero and L < T. For the general bound take the law of
a sum of independent fair choices between 0 and π/g, one for each
g in G. Its Fourier transform is the product of the factors
(1 + exp(iωπ/g))/2. At ω = g the corresponding factor vanishes.

Here is why slack in length suffices, including the condition at
alignment. Convolve the measure with a nonnegative triangular
probability density supported in [0,T−L], zero at both endpoints.
The resulting continuous density ρ is supported in [0,T], is
positive on some open subinterval and retains every zero moment.

Let F(t) be the real column of cos(gt), sin(gt) over G and let
M = ∫ρ FFᵀ, with all integrals over [0,T]. This matrix is positive
definite. A null vector would give a trigonometric sum vanishing
on an interval. Taking successive derivatives at an interior point
gives an invertible Vandermonde system at the distinct frequencies
±g. Set a = M⁻¹ ∫F. Then

    w(t) = ρ(t)(1 − η aᵀF(t)) + η

is strictly positive for 0 < η < 1/(1+sup |aᵀF|), and
∫wF = 0 − ηMa + η∫F = 0. Normalize by its positive mass when reading.
Convolution alone could leave zero weight at alignment.

On a cut with distinct primes p,q the [prime flow](https://github.com/todd866/workshop/blob/dd89ff7b1537c5123b92a3b954649188736da953/lean/mathlib/Unification/TimeInfiniteD.lean#L40)
is injective in the label. A nonzero return would make log p/log q
rational, impossible by unique factorization. Thus [0,T] embeds
homeomorphically onto a closed subset of the finite torus by
compactness. Transport log w to this subset, extend continuously
by the Tietze extension theorem and exponentiate. This gives an
admissible Bump on the entire cut, even when the observed characters
live outside it. This extension uses precisely the freedom in the
definition. It imposes no bound on variation or concentration.

## Sharp threshold for an arithmetic progression

If the totals are λ₀+jδ, 0 ≤ j < N and δ > 0, then exact resolution
with a continuous Bump on such a cut is possible **if and only if**

    T δ > 2π (N−1)/N.

For sufficiency take the uniform measure on tⱼ = 2πj/(Nδ).
The geometric sum vanishes at every required harmonic 1 through N−1.
Apply the continuous construction above. This improves the sufficient
length for these totals and gives the infimum TB = 2π(N−1)²/N
for their band width B = (N−1)δ.

For necessity suppose the observed arc has length at most the stated
threshold. Rotate its midpoint to angle π, so it lies within
[θ,2π−θ] for θ = π/N. Rotation preserves all zero moments. Put

    P(z) = Σ_{j=0}^{N−2} sin((j+1)θ) zʲ,
    Q(x) = (cos x − cos θ) |P(exp(ix))|².

This real trigonometric polynomial has degree at most N−1 and
constant coefficient zero. Indeed the coefficient vector c of P
satisfies (c_{j−1}+c_{j+1})/2 = cos θ cⱼ, with missing endpoints
zero. Taking its dot product with c proves the cancellation. Therefore
any resolving probability law integrates Q to zero. But Q ≤ 0 on
the arc and is strictly negative except at finitely many points.
A continuous nonnegative weight positive at alignment assigns
positive mass to a subinterval, a contradiction.

At equality the atomic rule is unique on the observation arc.
Multiplication gives (1−2 cos θ z+z²)P(z) = sin θ (1+zᴺ).
Thus the only possible support consists of the N rotated grid points
with zᴺ = −1, including the two endpoints. Inverting the discrete
Fourier transform forces all masses to be 1/N.

The result concerns designed finite-window integrals. It gives no
uniform clock across sizes, robustness to measurement error, or
dynamical explanation of the paired observations. In particular it
does not require a stochastic mixing hypothesis on the prime flow.

## How close to uniform can an exact clock be?

Assume T > 0 and distinct totals as above. On any fixed cut containing
two primes, restrict the Bump to real trigonometric polynomials in the
cut phases. Measure deviation from 1 on the **whole cut torus**.
For the real vector F above put

    R(T) = max_{a ≠ 0} |∫ aᵀF| / ∫ |aᵀF|,

with integrals on [0,T]. The denominator is positive by independence
of the exponentials, so the maximum exists on the unit sphere.
For 0 < r < 1 an exact polynomial clock with deviation at most r
exists **if and only if R(T) < r**. Uniform weight works exactly
when R(T) = 0. Thus an imposed maximum to minimum ratio K > 1
corresponds by rescaling to r = (K−1)/(K+1).

Indeed writing w = 1+h gives the lower bound by integrating against
each aᵀF. If R(T) = r > 0, equality forces h along the orbit to equal
one of ±r according to the sign of a maximizing polynomial almost
everywhere. That polynomial must change sign since R(T) < 1.
It is analytic with isolated zeros, so no continuous h can do this.

For sufficiency let Lh be the vector ∫ hF along the observed orbit.
Take the image under L of all real cut polynomials with sup norm
strictly below r. This is convex and symmetric. In every direction a
its support function equals r ∫ |aᵀF|. To approach that value use
aᵀF / (|aᵀF|+η) on the interval, extend to the torus with the
same norm bound by the embedding and Tietze argument above, then
approximate uniformly by real trigonometric polynomials using
Stone–Weierstrass. Scale by r and let η decrease to zero. For each
η the strict slack allows the approximation. These positive support
values imply the image spans the whole moment space. An interior
point follows by taking the convex hull of a basis and its negatives.
The image is open by scaling each member slightly up within the norm
budget and using convexity with that neighborhood of zero. If −L1
were outside, hyperplane separation would contradict R(T) < r.
Thus a finite polynomial correction suffices exactly. In particular
the earlier strictly positive continuous constructions can always be
replaced by finite polynomials after rescaling.

## An explicit construction on two possibly unrelated primes

Let S = G ∪ (−G), m = |S| and let σ be the least spacing in S ∪ {0}.
For each s in S choose a cut character with angular frequency νₛ
satisfying |νₛ−s| ≤ 1/(4T), taking opposite characters for opposite
signs. These exist on any two distinct primes p,q. Indeed the
irrationality of log p/log q and the pigeonhole principle give a
nonzero integer combination with magnitude below 1/(2T). Take
nearest multiples of it. The [character law](https://github.com/todd866/workshop/blob/dd89ff7b1537c5123b92a3b954649188736da953/lean/mathlib/Unification/PrimeDuality.lean#L63-L88)
then realizes exp(iνₛt) on the orbit. No bound on the integer
exponents is implicit in the number of terms.

Write J(x) = T⁻¹∫ exp(ixt) dt on [0,T]. Solve the m by m system

    M_{g,s} = J(νₛ−g),    b_g = J(−g),    Mc = −b.

Put D = 1/8 + 2(m−1)/(Tσ−1/4). If Tσ > 1/4 and D < 1, then

    ‖c‖₁ ≤ 2m / (Tσ (1−D)).

Indeed |J(x)−1| ≤ T|x|/2 by integration, and |J(x)| ≤ 2/(T|x|)
for x ≠ 0. Hence the maximum column sum of |M−I| is at most D.
The geometric inverse series proves the bound. Conjugating and
reversing both indices leaves the system unchanged, so uniqueness
gives c_{−s} = conjugate(cₛ). Add the corresponding character sum
to 1. The weight is real everywhere and has deviation at most ‖c‖₁.
Whenever the bound is below one it is a Bump and the system enforces
every required zero moment. This uses at most |G| conjugate pairs.
It also proves R(T) = O(1/T) for each fixed spectrum.

For example take binary labels with frequencies 0 or log 2, 0 or
log 3, 0 or log 5 in the three lists. At T = 8192 the cut {7,11}
alone suffices for exact recovery with deviation below 1/10.
The checker certifies all 26 signed approximations by rational log
enclosures using multiples of 63732 log 7 − 51719 log 11. It bounds
σ below by 2/19 and verifies the column estimate. This certifies a
real linear-system construction without rounding its coefficients.
If a real implemented weight differs uniformly from this exact one
by η < 9/10, its normalized off-wire magnitudes are at most
η/(9/10−η) by bounding the numerator error and remaining mass.

## A sharp index bound for the disjoint cut example

Keep T = 8192, the eight totals and the cut {7,11} above. Normalize
the **torus** constant coefficient to 1. Assume the sum of absolute
values of the nonconstant complex Fourier coefficients is at most
1/10. Define the box degree to be the largest max(|i|,|j|) among
the indices used. **The minimum box degree for exact recovery is
202.** At that degree 13 conjugate pairs suffice with coefficient
sum below 1/20. This lower bound uses the coefficient budget, which
is stronger than a pointwise bound on deviation.

### Reduction to real columns

Center the interval at τ = 4096. Reflecting the torus around the
phase at τ sends the reading at t to that at 2τ−t. Averaging a
resolving weight with its reflection preserves the zeros, since
each reflected moment is the conjugate times a unit phase. Degree
and coefficient sum do not increase. In coordinates centered at
that phase the resulting polynomial is even. Thus it suffices to
consider 1 plus a sum of cosines with real amplitudes c. Each
amplitude contributes |c| to the complex coefficient budget.

Take one index from each opposite pair, with first nonzero coordinate
positive. Write f = τ(i log 7 + j log 11) and use the 13 positive gaps
scaled by τ as row labels g. Integration on the centered interval
gives the exact system Ac = b where sinc(x) = sin(x)/x and

    A(g,f) = (sinc(f−g) + sinc(f+g))/2,    b(g) = −sinc(g).

For the upper bound use the 13 indices in `check_degree`. Let M and
d be the rational approximations to this square matrix and right side,
each entry within E = 10⁻¹⁰. With the induced column-sum norm set
p = 13 E ‖M⁻¹‖₁. The checker verifies p < 1 and

    (‖M⁻¹d‖₁ + p)/(1−p) < 1/20.

The inverse series applied after multiplying by M⁻¹ proves the bound
for the true solution. Its amplitudes define a strictly positive
weight everywhere. The exact solution is specified by the system,
without treating rounded amplitudes as resolving.

For the lower bound the rational vector y in the checker satisfies
yᵀb > 0.105 and |yᵀA(:,f)| < 1.01 for all 81,204 candidate pairs
through degree 201. Thus any exact solution there would require
‖c‖₁ > 0.105/1.01 > 1/10. A numerical search suggested the indices
and y. The proof uses their independent rational verification.

### Error accounting

The checker encloses logs by the earlier series and rounds to units
of 10⁻¹⁸. The input error is below 4096·407 such units. The integral
of cos(tx) for t from zero to one shows sinc is 1/2-Lipschitz.
For most lower-bound columns |sinc(x)| ≤ 1/|x| at the rounded
input already suffices, including the error allowance. Beyond
max(g)+500 the dual absolute sum below 499 suffices directly.
Only 21 lower-bound columns require explicit sine evaluation.

For those columns and the upper system the checker bounds π using
Machin's identity π = 16 arctan(1/5) − 4 arctan(1/239) and alternating
series. The reduction by fewer than a million multiples of π costs
less than 10⁻¹² in the sine. The reduced argument has magnitude below
two, so the Taylor remainder through degree 24 is at most 2²⁵/25!.
The checked denominator magnitude is at least 1/10. These errors,
the initial argument error and final rounding together fit within E.

## A pointwise budget permits smaller indices

Keep the same example and torus constant coefficient 1. Replace the
coefficient budget by |w−1| ≤ 1/10 everywhere on the cut torus.
The minimum box degree now lies **between 40 and 107 inclusive**.
In particular the degree 202 result cannot extend to this weaker
constraint. The final section sharpens both bounds to equality.

### Certifying the upper bound between samples

Use the 13 modes listed as `small` in the checker. Solve the same
centered cosine system on these columns. With M,d,p as above, put
x = M⁻¹d. For the true solution c,

    ‖c−x‖₁ ≤ p(1+‖x‖₁)/(1−p).

This follows by applying M⁻¹ to the residual at x and bounding the
inverse series. Round each component of x to the nearest multiple
of 10⁻⁹, obtaining amplitudes a. The checker bounds ‖a−c‖₁ below
0.00001, so this also bounds the uniform change in the correction.

Change angular coordinates by the integer matrix with rows (5,−4)
and (16,−13). Its determinant is −1, so it maps the torus bijectively
onto itself. The original mode (i,j) becomes
(u,v) = (13i+16j,−4i−5j). This reduces the curvature of the polynomial
in the sampling coordinates. The box degree still uses the original
coordinates.

On the 512 by 512 equispaced grid the rounded correction has absolute
value below 0.0996. The checker evaluates each possible cosine using
the degree-28 Taylor polynomial on [−π,π]. The omitted degree-29
term is zero and the total error including π and rounding is below
10⁻⁹ per cosine. At a global extremum the gradient vanishes. Moving
to the nearest grid point changes the value by at most

    (π/512)² Σ |aᵤᵥ| (|u|+|v|)² / 2 < 0.00017

by Taylor's theorem on the joining segment. Adding both allowances
gives a uniform bound below 0.09978. Only the true system solution
is used to assert exact moment cancellation.

### Excluding degrees below 40

Reflection preserves a pointwise bound by convexity. For the resulting
centered cosine amplitudes c, Parseval with normalized torus measure
gives ‖c‖₂²/2 ≤ 1/100. For all 3,120 opposite pairs through degree 39
the rational vector y called `witness` satisfies

    yᵀb > 0,    (yᵀb)² > (2/100) ‖Aᵀy‖₂².

The checker subtracts E‖y‖₁ from the computed left pairing and adds
the same error to every absolute column pairing before squaring.
Cauchy–Schwarz contradicts Ac = b. As in the coefficient proof,
numerical exploration selected the data and the final tests use only
rational bounds.

## Sharp pointwise degree for the same example

**The minimum is 84** at 10% pointwise tolerance, with T = 8192,
constant coefficient 1 and cut {7,11}. The earlier degree-107 proof
is a smaller, standard-library-only certificate. To verify the sharp
result from the Workshop root with NumPy 2.3.5 use

    OPENBLAS_NUM_THREADS=1 python3 -B checks/verify_fold_weights.py --optimal

The FFT iterations in `propose_witnesses` only search for candidates.
They produce rounded data for separate integer and rational tests.
Changing numerical libraries could change the candidates. The proof
requires the inequalities to pass, with no convergence assumption.

### Lower certificate using a signed grid measure

For degree 83, index all 13,944 nonconstant cosine columns up to sign.
As before we may center and reflect. Put h = w−1 with amplitudes c.
Then Ac = b and ‖c‖₂ ≤ √2/10 by Parseval. On a 512 by 512 grid of
equally spaced angles take a signed density d relative to the uniform
grid measure. Write M for the grid mean of |d| and z for the vector
of grid means of d times each cosine. For every real row witness y,

    yᵀb = mean(d h) + (Aᵀy−z)ᵀc
        ≤ M/10 + √2 ‖Aᵀy−z‖₂/10.

This inequality uses only evaluations of the bounded polynomial.
There is no quadrature assumption. The checker finds y and d with
yᵀb > 0.999, M < 9.93 and squared residual below 1/4000. These
inequalities contradict the display, excluding every degree ≤ 83.

The grid density consists of integers divided by 1000, bounded by
200 in magnitude. The cosine table rounded to millionths has error
below 2·10⁻⁶ per entry by the earlier Taylor bound. The sine table
is a quarter-period shift. Both tables are bounded by one. Expanding
cos(a+b) gives four scalar error contributions, costing at most
8·10⁻⁶ M. Each of the two first matrix products is rounded to the
nearest integer after removing the table scale. Averaging over the
second index costs at most another 1/(1000·512) in total after
normalization. The checker includes these errors and E‖y‖₁ in
each residual and verifies the signed 64-bit product bounds by
the input ranges. The second product has magnitude at most
512·102400001·10⁶ before normalization.

### Upper certificate using a corrected polynomial

The trial polynomial h₀ has 269 listed-by-search cosine amplitudes
rounded to billionths within the degree-84 box. To enforce the exact
moments, add a correction on the 13 columns in `basis`. With M₀
their rational midpoint matrix and p = 13 E ‖M₀⁻¹‖₁ < 1, the
required correction has coefficient sum at most

    ‖M₀⁻¹‖₁ (‖d₀−A₀c₀‖₁ + 13 E (1+‖c₀‖₁)) / (1−p),

where c₀ lists the trial amplitudes and d₀,A₀ approximate b and
the trial columns. This follows by the same inverse series as above.
No grid approximation enters the moment equations.

Use the earlier torus coordinate change and extremum bound on a
256 by 256 grid. Integer grid sums have magnitude below 10¹⁵ by
the checked coefficient sum and table scale. The grid maximum,
table error, between-grid curvature allowance and correction bound
together are below 0.091. This gives a strictly positive resolving
weight. The proof concerns this spectrum and window. It optimizes
degree under a pointwise budget, without minimizing the number of
terms or asserting a uniform degree bound for other spectra.
