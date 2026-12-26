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
