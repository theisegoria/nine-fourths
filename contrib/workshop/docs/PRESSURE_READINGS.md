# What changes when pressure is supplied?

This note uses the notation of [CROSS_SPECTRUM](CROSS_SPECTRUM.md).
A pressure reading means one specified **complex Fourier coefficient**
at the initial instant, with its phase. All costs use binary real
multiplication gates and free real affine operations. Readings are
extra input coordinates. Predictions are tested under the original
probability law. Fix the moment order before increasing $K$.

* In the original example, at 10% relative RMS the hard cost with
  velocity alone exceeds $0.44D$ eventually. Seven fixed pressure
  coefficients inside the cube still leave an $\Omega(D)$ bound.
* A **single** carefully chosen pressure coefficient outside the cube
  permits bounded product cost at every fixed positive tolerance in
  the original example. The low velocity is still supplied. Even all exterior coefficients together leave a lower
  bound of $D$ products at fixed uniform error below one.
* With a weak additional hidden velocity one can keep the lower
  bound above $0.44D$ even with the **entire measured pressure**
  supplied. It preserves flux, deterministic viscosity, the
  higher-order moment argument and the leading measured response.
* In the abstract bit model with even $D$, uniform error strictly
  below one needs exactly $D$ products. This does not assert the
  same exact cost for the torus prediction task.

## 1. The projection experiment

In the sphere construction write
$$
       g=B h/\sqrt D + \sqrt{1-1/D}\ z ,
$$
where $h$ is uniform on the sphere, $B$ is an independent fair
sign and $z$ is uniform on the sphere in $h^\perp$.
Given the entire vector $h$ and a fixed $r$-dimensional projection
$Pg$, let $R(D,r)$ denote optimal squared error for $B$. In the
scalar circuit lower bound one can take $r=2q+1$ for $q$
products. The argument of the original note is valid including
the exponent $(D-r-3)/2$ and the radial monotonicity endpoint
$r=D-3$.

Here is the exact asymptotic value when $r/D\to c\in(0,1)$.
With $m^2=c/(1-c)$ and $Z$ standard normal,
$$
             R(D,r)\longrightarrow R(c)
                =e^{-m^2/2}\,\mathbb E[\operatorname{sech}(m Z)] .
                                                               \tag{1}
$$
The projection experiment has been enlarged by giving the decoder
all of $h$. Equality in (1) concerns that enlarged experiment.

Indeed, condition on $h$, whiten the observation as in the original
proof, and rotate to put the displacement in direction one.
The observation becomes $W+B d e_1$, where $W$ is the first $r$
coordinates of a uniform sphere point in $\mathbb R^{D-1}$ and
$$
      d^2=\frac{t}{(D-1)(1-t)},\qquad t=|Ph|^2 .
$$
Compute the log likelihood ratio of positive to negative hypotheses
under the positive one. With $a=(D-r-3)/2$ this is
$$
   a\log\frac{1-|W|^2}{1-|W|^2-4dW_1-4d^2} .
$$
Use $+\infty$ when the denominator is nonpositive. By normalized
Gaussians and the law of large numbers, $t\to c$, $|W|^2\to c$
in probability, $\sqrt D\,W_1$ converges in law to $Z$, and
$\sqrt D\,d\to m$ in probability. With probability tending to
one the denominator is positive. Expanding the logarithm,
the likelihood ratio in log units converges in law to
$2mZ+2m^2$. For the negative hypothesis use reflection.
The Bayes signed prediction is the hyperbolic tangent of half
this logarithm, and conditional squared risk is one minus its
square. Bounded convergence in distribution reduces the limit
to the binary Gaussian shift $Z+B m$. Its mixture density is
$\phi(x)e^{-m^2/2}\cosh(mx)$ for standard normal density $\phi$,
giving (1).

In particular $R(0.88)>0.01$. The checker certifies this last
strict inequality by a rational lower sum for
$$
 \frac{2 e^{-m^2/2}}{\sqrt{2\pi m^2}}
       \int_0^\infty \frac{e^{-u^2/(2m^2)}}{\cosh u}\,du ,
 \qquad m^2=22/3.
$$
Monotonicity under projection and the vanishing baseline power
fraction therefore give $q>0.44D$ eventually for 10% relative
RMS, including the single target coefficient. For any fixed
$c<1$ the positive value in (1) gives a nontrivial tolerance.

**Uniform accuracy.** The abstract bit requires $D$ products at
uniform error strictly below one when $D$ is even, as here.
Indeed if $q<D$, through each product gate choose its first
factor and kill its *linear variation* on a subspace through
the origin. Inductively previously computed gates are affine
there, each new constraint costs at most one dimension and
the new product is affine on the smaller subspace. This
construction works in the ambient input space before imposing
the sphere constraints. The final subspace $E$ has dimension
at least $2D-q>D$.

Let $J$ rotate successive coordinate pairs through right angles.
For each sign $\sigma$, the $D$-plane
$$
     g=(\sigma I/\sqrt D+\sqrt{1-1/D}\,J)h
$$
meets $E$ in a nonzero vector. Normalize $h$ to length one.
The resulting point and its negative are admissible and have
the same bit $\sigma$. An affine predictor on $E$ has the same
average on both antipodal pairs. It cannot be strictly positive
on one pair and strictly negative on the other. The matching
upper bound is the direct inner product. Exact almost sure
polynomial evaluation also implies equality on the support
by continuity. For odd $D$ the even-subspace argument gives
$D-1$ as a lower bound.

## 2. Any few retained Fourier readings

In the original construction the real coordinates of the
positive dense box are indexed by $i=1,\ldots,D$, one pair
$g_i,h_i$ per mode. Each initial retained pressure wave
contributes a quadratic polynomial in these pairs, conditional
on the origin and marker signs. Every low-high cross misses
the cube and the hidden response has zero measured pressure.

For any $l$ prescribed retained pressure coefficients there
is a fixed subset $I$ of at least $D/(l+1)$ indices on
which that entire list is affine after the other pairs are
frozen. To see this, join two indices if their two box
waves can contribute together, with arbitrary Fourier
signs, to one listed pressure wave. A repeated index
contributes nothing by solenoidality. Choose each listed
wave up to sign. For a given wave it can arise from
sums **or** differences of positive box waves, never
both, by the separated first-coordinate ranges. A sum
gives a matching. A difference gives at most one neighbor
later in lexicographic order per index. Greedy coloring
in reverse lexicographic order needs at most $l+1$ colors.
Take a largest color class. A zero pressure wave can
simply be dropped. This works for coefficients chosen
before the sample and even for choices depending only
on the independent origin and marker signs.

After conditioning on outside pairs, the predictor is
affine in the inside pairs at its input. The $2q+1$
linear forms in $g_I$ used by the scalar projection
argument can depend on the outside pairs. Nevertheless
the squared error bound is still
$$
       R(D,\ D-|I|+2q+1)                                   \tag{2}
$$
when the projected dimension is below $D$. To justify
the adaptive subspace here, reveal the outside pairs
and all of $h$. For each outside realization select
an orthogonal change of inside coordinates carrying
the selected span into a fixed coordinate subspace
of dimension $2q+1$. Use a measurable completion by
ordered Gram–Schmidt. Simultaneously rotate $g_I,h_I$.
Conditional on the outside pairs, their law together
with $B$ is rotation invariant by joint orthogonal
invariance of the sphere construction. This is valid
simultaneously for all rotations by first using a
countable dense subgroup and continuity of integrals
of bounded continuous tests. Hence the rotated full
law is unchanged, including all outside coordinates.
In the rotated coordinates the fixed projection and
$h$ suffice to reconstruct the predictor. This proves
(2). The use of a scalar readout after freezing the
independent origin and signs is as in CROSS_SPECTRUM.

At 10% relative RMS this yields, asymptotically,
$$
       q\ge\left(\frac1{2(l+1)}-0.06-o(1)\right)D .
$$
In particular a positive multiple of $D$ is necessary
through seven readings. For any fixed finite $l$ the
same holds at sufficiently small fixed positive error
by taking $1-1/(l+1)<c<1$ in (1). This concerns
individual Fourier coefficients. Arbitrary full-field
linear combinations of pressure have no such sparse
pair graph in general.

## 3. A pressure probe that defeats the original comparison

Take the unmodified example and choose any fixed box wave
$k$, with representative coefficient $K^{-6}V_k/|k|$,
$V_k=g_i u_k+h_i v_k$. At the out-of-band pressure wave
$r=d+k$, where $d=k_0-a$ is the signed hidden carrier,
there is exactly one Fourier pair, with its two orders.
Neither low-low nor hidden-hidden waves can reach it.
The alternative hidden wave $-a$ would require low
frequency $k_0+k$, which is absent. Because $k_2>0$,
$$
 p_{d+k}=-\frac{2 K^{-1/3}K^{-6}k_2}{|d+k|^2 |k|}
          \ b\,(d\cdot V_k)\,e^{\mathrm i(d+k)\cdot\theta}.
                                                               \tag{3}
$$
The measured velocity gives the phased scalar
$X e^{\mathrm i k\cdot\theta}$ with
$X=\sqrt D\,d\cdot V_k/\|P_{k^\perp}d\|$ by a linear
map. Its denominator is nonzero. Multiplying the normalized
pressure by the conjugate phased scalar and then by the
known $e^{\mathrm i a\cdot\theta}$ would yield
$b X^2 e^{\mathrm i k_0\cdot\theta}$. Computing
$e^{\mathrm i a\cdot\theta}$ exactly from the axial
reference costs $O(\log K)$ products. At fixed positive
tolerance a bounded number suffices. The box itself
contains order-$K$ phases. We use a fixed multiple of
one box-frequency difference.

Choose two positive box waves $u,v$ with the same first
two coordinates and third coordinates $5M$ and $5M/2$,
allowed because $M=K/100$ is even. Then
$120(u-v)=a$. The normalized $g$ readings there are
$G_u e^{\mathrm i u\cdot\theta},G_v e^{\mathrm i v\cdot\theta}$
with $G_u,G_v$ real and equal to $\sqrt D$ times their
respective $g$ entries. Form their conjugate product and
raise to power 120. This gives
$(G_u G_v)^{120}e^{\mathrm i a\cdot\theta}$. Together
with (3) and the measured velocity at $k$, one obtains
the target phase multiplied by the nonnegative random
factor $X^2(G_u G_v)^{120}$.

For an approximation at fixed RMS
we must justify polynomial readout in the presence of
small random factors and tails. We avoid relying on moment determinacy of $(G_u G_v)^{120}$.
Instead multiply by separate polynomials in each of
$X^2,G_u^2,G_v^2$, all observed with a constant number of
products. For each integer $e\in\{1,60\}$ and any
$\varepsilon>0$ there is a polynomial $P_e$ such that
$$
 \|1-Z^{2e}P_e(Z^2)\|_{L^6}<\varepsilon
$$
for standard Gaussian $Z$. Indeed polynomials are
dense in $L^6$ for the finite measure on $t>0$ with
density proportional to $t^{6e-1/2}e^{-t/2}$. If a
dual function annihilates all polynomials, its signed
measure has a finite exponential moment near zero by
Hölder, so the Laplace transform is analytic and
vanishes near zero. Injectivity gives the zero function.
Approximate $t^{-e}$, which belongs to that weighted
space.

Each of $X,G_u,G_v$ converges marginally to a standard
Gaussian with convergence of every fixed moment.
For $G$ this follows from the sphere moments. For
$X$ use the first coordinate of the orthonormal frame
$(h,z)$, a uniform sphere row restricted to two
entries, and the formula for $g$. Conditional on $B$
the squared coefficient length in this linear combination
lies in $[1-D^{-1/2},1+D^{-1/2}]$. This convergence
is uniform over choices of the polarization basis.
Thus all three polynomial factors can approach one
in $L^6$ to any fixed accuracy for sufficiently large
$D$. Telescoping and Hölder give convergence of their
product to one in $L^2$ at the desired tolerance,
without any independence requirement. All gate counts
depend only on the tolerance. The vanishing baseline
then gives bounded product cost for both the single
coefficient and the full measured target. Exact
real arithmetic and potentially huge polynomial
coefficients matter here.

### A lower-degree predictor with more exterior readings

A direct averaging construction avoids all high-degree
polynomial approximation. It uses $2t$ exterior coefficients
and at most $3t$ real products at any fixed
$t>5/\delta^2$, for sufficiently large $K$ and desired
relative RMS $\delta$. This includes a predictor using
pressure readings alone. Both (3) and the coefficient
at $a-k$ are isolated. At the latter wave the competing
carrier $-d$ would require the absent wave $k_0-k$.
Normalize the two by their known real scales. Their
product becomes
$$
            b e^{\mathrm i k_0\cdot\theta} X_k Y_k,
\quad
  X_k=\sqrt D\,\frac{d\cdot V_k}{|P_{k^\perp}d|},\quad
  Y_k=\sqrt D\,\frac{a\cdot V_k}{|P_{k^\perp}a|}.
$$
Write $\mu_k$ for the cosine of the angle between the
two projected carriers. Since $|P_{k^\perp}a|\ge
3K\sqrt{18/43}>1.9K$ and $d=-a+k_0$,
$\mu_k\le-(1.9-0.5)/(1.9+0.5)<-1/2$.

Divide each product by $\mu_k$ and average over $t$
distinct box representatives. For fixed $t$, the
$2t$ sphere coordinates multiplied by $\sqrt D$ converge
in moments to independent standard normals. This
follows by Gram–Schmidt on two independent Gaussian
vectors to generate $(h,z)$, followed by the formula
for $g$. The finite-coordinate central limit here is
just the law of large numbers for their normalization
and vanishing projection correction. Every fixed
marginal moment is uniformly bounded by the sphere
moment formula, giving uniform integrability. Hence
$X_kY_k/\mu_k$ has limiting mean one and asymptotic
variance $(1+\mu_k^2)/\mu_k^2\le5$, with vanishing
cross-covariances. The moment comparison is uniform
over changing polarizations and choices of distinct
indices by permutation symmetry and bounded coefficients.
The error after averaging has limiting upper bound
$5/t$ relative to the squared leading response.
The factor $b$ has modulus one and thus disappears
from squared loss even when it is data-dependent.
Constant real multipliers are free, and each complex
product uses three real products. The negligible
baseline gives the asserted tolerance.

### Uniform error still requires at least $D$ products

For the **original** hard law, give the predictor the measured
velocity and **every exterior pressure coefficient** at the
initial instant, meaning every frequency outside the measured
cube. For the convection at the single pair $\pm k_0$ any
uniform relative error strictly below one costs at least $D$
products. For its derivative counterpart the same bound holds
below
$$
                C/\sqrt{C^2+(\nu |k_0|^2 K^{-6})^2},
$$
which tends to one. For the full measured target, at any
fixed uniform relative tolerance below one the lower bound
holds for all sufficiently large $K$. Uniform means on the
support of this law. An almost sure bound with a fixed strict
margin extends to the support by continuity.

To see this, freeze the origin and the marker signs. The
measured velocity coordinates are affine in $(g,h)$. Low–low
interactions cannot reach an exterior pressure frequency.
The original hidden–hidden pressure vanishes. The signed
wave $d$ is polarized along $e_2$, so its pressure with any
wave on the plane $k_2=0$ is zero by the Poisson formula.
Thus it enters exterior pressure only through interactions
with a box wave. Consequently the full input, on the part of
the support with bit $B=\sigma$, is the restriction of
$$
                 A_0+A_\sigma(g,h)
$$
with $A_\sigma$ real linear and **the same** $A_0$ for both
signs. The origin of this linear parametrization need not be
an admissible sample.

For each sign separately, restrict the predictor to a linear
subspace of codimension at most $q$ as in §1, killing the
linear variation of one factor at every product. The two
subspaces may differ. The two restricted affine predictions
have the same constant, since both evaluate the same circuit
at $A_0$ at the ambient origin. If $q<D$, each subspace
intersects the corresponding $D$-plane of §1 in a nonzero
vector. Normalizing gives an admissible antipodal pair for
each sign. The two pairs have identical average predictions.

Project the predictions onto the fixed phase of the response
at $k_0$ with $b=S$. The target projection is $+C$ or $-C$,
and the viscous correction is in quadrature. The stated error
would force opposite strict signs on the two pairs. This
contradicts equality of averages. For the full field, count
both conjugate modes and use $\|Y\|_2/(\sqrt{2}C)\to1$
uniformly from [the baseline bound](CROSS_SPECTRUM.md#5-prediction-with-a-common-normalization).
The measured velocity alone gives the matching order of cost
at any fixed positive tolerance. Thus a single exterior
coefficient suffices for bounded cost at fixed RMS accuracy,
while even all of them leave an order-$D$ cost for uniform
accuracy. This argument allows no extra retained pressure
inputs and applies before adding the correction of §4.

## 4. A stronger construction with all retained pressure supplied

Write the original low field before translation as $X+M+P$
where $M$ denotes all signs and the marker at $k_0$, and
$P$ is the dense sphere box. Modify the hidden initial
data by a real solenoidal field $W=W(g,h)$ supported
near the three carriers $8K e_j$ and their negatives.
It will solve the tensor equation
$$
           P'_K(W\otimes W)=-P'_K(P\otimes P)              \tag{4}
$$
where the prime drops the constant. Moreover every
coefficient of $W$ will be real and its third frequency
coordinate divisible by five. These are properties
**before** applying the common random spatial translation.

To obtain (4), use the narrow-band fixed point in
[HIDDEN_STRESS, equations (2)–(3)](HIDDEN_STRESS.md).
That proof solves for an arbitrary symmetric retained
stress with the stated norm bound. More explicitly take
$A=\|P\|_{\mathrm{Fourier}\ 1}^2$, giving the right
side of (4) norm at most $A$ in the sum of coefficient
Frobenius norms. With $\lambda=4\sqrt A$ the cited
map on the coefficient ball of radius $\sqrt A/2$
has image radius at most
$(7/32)(1+3/4)\sqrt A<\sqrt A/2$ and Lipschitz
constant at most $21/32$. Its real modewise inverse
preserves real coefficients and conjugate pairing.
Convolution and the carriers preserve third coordinates
divisible by five, so iteration from zero has both
required properties. The band lies in maximum norms
$[7K,9K]$, and $\|W\|_2^2\le25 A$.
By Cauchy–Schwarz and $|k|\gtrsim K$ on the box,
$A=O(K^{-11})$ uniformly. Therefore
$\|\nabla W\|_2^2=O(K^{-9})$.

Choose deterministic $c_K$ at least this last
gradient power uniformly, also of order $K^{-9}$.
Pad with one real cosine at $24K e_1$, polarization
$e_2$, adjusted to supply gradient power
$c_K-\|\nabla W\|_2^2$. Denote this wave by $J$.
Its self-stress has no nonconstant retained mode.
All products of different hidden groups among (4),
the original hidden pair and $J$, miss the measured
cube. The same holds for each hidden-low interaction.
Use the common viscosity calculated from this new
data. It is deterministic, and $K\asymp{\rm Re}^{3/4}$
and initial dissipation one still hold. Apply the
independent uniform translation to the entire field.

**Modal work.** The only non-real input coefficients
before translation are the third waves of the background.
An occupied triple involving such a wave and a new
hidden wave is impossible. Two new waves have third
coordinate sum divisible by five, whereas the imaginary
background wave has third coordinate $4\ell$ for
dyadic $\ell$. One new and one old wave cannot meet
that background wave by the band separation. Thus
any new occupied triple has all coefficients real and
zero real work. All modal powers and first energy
derivatives agree across the coupling, and the original
unit outward-flux plateau persists exactly.

**Information.** The new hidden coefficients depend on
$g,h$ alone before translation, independent of the
marker signs. The proof by parity of those signs
therefore still gives equality of **all** moments up
to the prescribed degree, with velocity and pressure
jets counted as in the original note. In particular
a pressure derivative of order $r$ costs degree $r+2$.
The initial measured pressure now has **no** quadratic
dependence on the sphere variables, by (4). Conditional
on the independent origin and signs it is affine in
$(g,h)$. The same cancellation removes the $P$ self-term
from the actual measured convection. Every other part
of the baseline remains as before, including the
leading transfer (5) of CROSS_SPECTRUM at $k_0$.
The baseline has the same uniform order estimate by
the same bounds. The target projection at $k_0$ is
unchanged up to the deterministic viscous correction.
Thus the hard lower bound including (1) holds with
**every measured pressure coefficient as a free
input**. The easy upper bound ignores those extra
inputs, as does the $O(D)$ hard upper bound at fixed
positive tolerance. The affine predictor remains
insufficient on the easy law since the new pressure
and measured velocity together involve at most two
marker signs per term. Their correlation with the
full sign product vanishes.

This construction is instantaneous and band-limited,
and the algorithms are not claims about numerical
conditioning. It does not conceal the label from
arbitrary measurements outside the cube. In fact the two probes of section 3 remain isolated.
Their maximum norms lie strictly between $2K$ and $4K$.
Any new cross term with older data has maximum norm
at least $4K$. Products of two new waves are either
at most $2K$ or at least $6K$ in maximum norm.

An [exact rational example](PRESSURE_WITNESS.md) checks the full tensor identity for two explicit sphere samples with different carrier centers.

## 5. Exactly when spatial averaging first distinguishes the laws

For the original construction and sufficiently large $K$
at fixed $p$, the first unequal ordinary joint moment
of full velocity coefficients has degree
$$
 d_*(p)=
 \begin{cases}
 p+3,&p\equiv0,3\pmod4,\\
 p+5,&p\equiv1,2\pmod4 .
 \end{cases}
$$
Here the averaging is over torus origin, signs and
sphere variables. This does not apply to the corrected
high-frequency field of section 4. Its guaranteed moment
order remains $p$.

For unequal moments the number of signed $d$ waves
must be odd. Each sign marker must also occur an odd
number of times. Haar translation forces the list
of wavevectors to close. Up to degree $p+4$ there
are at most four non-sign factors. All axial sign
contributions together are bounded in size by a
constant depending on $p$.

In this range the signed count of the hidden $a$ waves
must equal the signed count of $d$ waves by the third
coordinate. Each imbalance costs $3K$ and the remaining
low waves have third coordinate at most $K/10$ for
large $K$. By the first coordinate the signed count
at $k_0$ must be the negative of the $d$ count. Here
one imbalance costs $K/2$, larger than the total of
the other low nonmarker frequencies. Thus at least
three factors are needed in addition to the $p$ signs,
with precisely one wave of each of $a,d,k_0$ up to
degree $p+4$ since each has odd count. The remaining
single possible factor must be a pure axial background
wave. It has third coordinate $3\ell$ indivisible by
five, whereas all the sign markers have coordinates
divisible by five. So no such extra factor is possible.

The remaining condition is that $1,\ldots,p$ admit
signs summing with weights to zero. The subset sums
of those integers fill the entire interval from zero
to their total by induction. Therefore a zero signed
sum exists exactly for $p\equiv0,3\bmod4$. Otherwise
a signed sum of one exists. In that case add axial
background modes $-3 e_3$ and $-12e_3$ to close the
remaining $15 e_3$. In either case take $a,d,-k_0$
and one copy of each sign marker with the chosen
orientation. The product of the indicated nonzero
polarization components has constant nonzero mean
in the easy law. In the hard law the extra factor
$B$ makes its mean zero. Complex moments distinguish
real-coordinate moments by multilinear expansion.
This proves the threshold. In particular the existing
degree-$p$ assertion is conservative.

## 6. A growing set of retained pressure readings can already help

In the **original** model there is a different shortcut
at a moderate fixed tolerance for a permitted choice of
the polarization bases. It uses $M-1$ retained pressure
coefficients, the original measured velocity and $O(M^2)$
products. For the box as written it gives relative RMS
below 60% eventually, compared to $\Omega(M^3)$ with
velocity alone. For a smaller fixed relative subbox one
can obtain any prescribed positive tolerance.

For each box wave choose the transverse basis so
$e_3\cdot u_k=e_3\cdot v_k=|P_{k^\perp}e_3|/\sqrt2$.
Put $A_k=e_3\cdot L_k$, with the common translation
included. At any nonzero axial frequency $r e_3$,
the only contributions to the measured pressure come
from the third components of two box modes. In fact
all the background, sign, marker and original hidden
waves have third velocity component zero. The two
box modes must have opposite first two coordinates.
Thus all off-diagonal contributions to the squared
line sums are given by
$$
 \sum_{x,y}\left|\sum_z A_{(x,y,z)}\right|^2
   +\sum_{j=1}^{M-1}\operatorname{Re} p_{5j e_3}
       = \sum_{k\ {\rm in\ positive\ box}} |A_k|^2 .
                                                               \tag{6}
$$
Here each positive axial pressure coefficient counts
both orders with a minus sign. Its phase already agrees
with the corresponding conjugate products. The left
side requires exactly $2M^2$ real squares and affine
operations. No access to a mean-pressure coefficient
is used.

Let $x=k_1/M,\ y=k_2/M,\ z=k_3/M$ and
$$
    w_k=\frac{x^2+y^2}{(x^2+y^2+z^2)^2},\qquad
    \bar w=D^{-1}\sum w_k,\qquad
    V=D^{-1}\sum (w_k/\bar w-1)^2.
$$
The right side of (6), scaled by $2K^{12}M^2$, is
$\sum w_k(g_i+h_i)^2$. Consequently affine readout
after (6) gives
$$
   \widehat B=\frac{\sqrt D}{2\bar w}
       \left(\sum_i w_i(g_i+h_i)^2-2\bar w\right).
$$
Conditionally on $B$, $g+h$ is a uniform sphere
vector of length $\sqrt{2(1+B/\sqrt D)}$. Hence
$\mathbb E[\widehat B\mid B]=B$, and the sphere
fourth moments give
$$
 \mathbb E(\widehat B-B)^2=
     2\frac{D+1}{D+2} V=:\sigma^2 .
$$
Indeed the variance of a weighted sum of squared
unit-sphere coordinates is $2/(D+2)$ times the
population variance of the weights. Shrink the
estimate by $1/(1+\sigma^2)$ for squared loss
$\sigma^2/(1+\sigma^2)$. The checker bounds
$\lim V<0.27$ by rational enclosure of the Riemann
integrals on $[3,4]^2\times[0,5]$. This gives the
stated relative RMS as the baseline vanishes.
Multiplying by the signs and marker phase costs
$O_p(1)$ more gates.

A variant restricts the box to a sufficiently small
fixed rectangular subbox with full three-dimensional
interior, reindexing the sphere on its occupied sites.
Its dimension still has order $K^3$. Keep the same
transverse basis rule. By continuity of the positive
weights the relative variance can be made arbitrarily
small independently of $K$. All support exclusions,
the parity argument and the velocity-only lower bound
remain valid. This variant supplies an example even
at 10% or any lower fixed positive tolerance. It does
not show that (6) attains arbitrarily small relative
error in the original box.

## Reproduction

Run `python3 -B checks/verify_pressure_readings.py` to check
the rational lower sum, exact outgoing pressure pairs
and signs, coloring property, new-band separations,
background triads, the axial pressure identity, the
weight enclosure and representative signed-sum
witnesses. The general projection limit, polynomial
approximation, stress fixed point and continuous sphere
arguments are mathematical proofs.
