# Exact product cost of an advected Fourier cube

Consider a real, solenoidal, spatially mean-free velocity $L$ on the
normalized three-torus of side $2\pi$, retaining the Fourier cube
$\|k\|_\infty\le K$, $K\ge1$. We work with its resolved coefficients.
The random input has a smooth strictly positive density on this
entire real vector space. We do not constrain the norms of the
fixed affine operations of a circuit.

Let $H=\partial_1 L$. Choose representatives with $k_1>0$ on the
moving pairs, and real orthonormal polarizations in $k^\perp$.
Use orthonormal real sine and cosine coordinates, so $H$ is a
standard Gaussian vector of dimension
$$
                   D=4K(2K+1)^2 .
$$
Equivalently the two coordinates of $L$ at each such polarization
are independent centered Gaussians of variance $k_1^{-2}$. At
$k_1=0$ choose independent standard circular Gaussians on one
representative of each nonzero opposite pair for each polarization, with one exception.
The exceptional complex coordinate $Z$ consists of the two real
quadratures of one polarization of one static pair. For instance
choose the $e_1$ polarization of $k=e_2$. All other real coordinates,
including $H$, can be written as a standard Gaussian vector $G$
after a fixed invertible linear change, and are independent of $Z$.

Use
$$
 \epsilon=10^{-6},\quad t=\epsilon/100,\quad
 Z=\sqrt{1+\epsilon S-t^2}\,e^{i\Theta}+t\zeta,\qquad
 q=\frac{|Z|^2-1}{\epsilon}.
$$
Here $S$ is a fair sign, $\Theta$ a uniform phase and $\zeta$ a
standard circular complex Gaussian with $\mathbb E|\zeta|^2=1$,
all independent. Convolution with the nondegenerate Gaussian gives
$Z$ a smooth everywhere positive circular density. In particular
$Z=R e^{i\theta}$ in law with $R$ independent of the uniform
$\theta$. Condition on $S,\Theta$ and expand $|Z|^2$ to get
$$
 \mathbb E[q\mid S,\Theta]=S,\qquad
 V=\mathbb E q^2=1+(2t^2-t^4)/\epsilon^2,\qquad
 \mathbb E(|q|-1)^2\le \mathbb E(q-S)^2=V-1<1/5000 .
$$
Indeed the conditional variance of $|Z|^2$ is
$2t^2(1+\epsilon S-t^2)+t^4$, since the linear and centered
quadratic Gaussian terms are uncorrelated. Also
$\mathbb E[qR^2]=\epsilon V$.

For one law take $c=q$ and for the other $c=|q|$. In either case
define $L_h(x)=L(x-c h e_1)$, so $Y=-\partial_h L_h|_{h=0}=cH$.
Translation invariance of the initial law follows from the uniform
phases. Conditional on the static coefficients these are stationary
processes, since time shifts translate the moving phases by fixed
angles. By [exact interpolation](TRANSLATION_ORBITS.md#1-exact-interpolation-by-disjoint-tubes)
these are resolved paths of smooth spatially homogeneous stationary
pressureless Euler laws. Their spatial mean vanishes samplewise.
Here the symbol $Z$ denotes a static complex coordinate.

Let $d=\lceil99D/100\rceil$. From a single snapshot of $L$, with
its law known, use relative squared error
$\mathbb E\|Y-\widehat Y\|^2/(DV)\le 1/100$. Count real binary
products in straight-line circuits with all real affine operations
free. Separately count the least number of fixed real output
directions with arbitrary scalar features, in addition to an affine
map. Then the exact costs are

| Speed | Width | Products |
| --- | ---: | ---: |
| $\lvert q\rvert$ | 0 | 0 |
| $q$ | $d$ | $d+2$ |

The conclusion holds for **every integer** $K\ge1$, with unchanged
distributional constants and completely isotropic moving target
covariance. The arithmetic model permits the factor $1/\epsilon$.
It makes no uniform finite-precision assertion.

The **entire** resolved field has the same law at each fixed time.
The **entire** derivative field has the same law too, separately,
even jointly with the static data and all moving magnitudes.
Indeed, conditional on the static data, changing the sign of all
moving coefficients preserves their law. The whole resolved path
at a single point has the same distribution in both experiments,
as proved below. The joint law of the two fields $(L,Y)$ does
change. Its change carries all the difference in prediction cost.
The real modal work is identically zero.

## Easy fit, width and upper circuit

The linear predictor $H$ has relative squared loss at most
$(V-1)/V$ on the $|q|$ law. For the signed law every affine
correlation is zero by independence of $G,Z$, $\mathbb E q=0$
and $\mathbb E H=0$. Covariance on the moving subspace is $VI_D$.
Projection off any $d'$ nonlinear output directions leaves
squared loss at least $V(D-d')$, attained for $0\le d'\le D$ by
keeping $d'$ moving coordinates. This proves the width claim.
Two squares compute $q$ and another $d$ products apply it to the
chosen coordinates. Equality of $99D/100$ with an integer causes
no rounding problem because $q$ is calculated exactly.

## A uniform second-gate bound

Let $y=q\,h$, where $h$ is any unit linear coordinate of $H$,
and let
$$
 w=\prod_{i=1}^3\big(a_i\cdot (\operatorname{Re} Z,\operatorname{Im} Z)
                           + b_i\cdot G\big)
$$
be a product of three homogeneous real linear forms of the input.
Omit zero products and normalize $|a_i|^2+|b_i|^2=1$ by scaling
each factor. This changes no regression space. In the expectation
of $yw$, the three-Gaussian term vanishes since $\mathbb E q=0$.
Only terms with one Gaussian factor and two $Z$ factors can remain.
Angular averaging gives the exact bound
$$
 |\mathbb E[yw]|
 =\frac{\epsilon V}{2}
     \left|\sum_i \mathbb E[h(b_i\cdot G)](a_j\cdot a_k)\right|
 \le\frac32\epsilon V,                                         \tag{1}
$$
where $j,k$ are complementary to $i$.

A small pairing alone would be insufficient if a nearly exact
affine cancellation made the remaining cubic arbitrarily small.
For a uniform bound use **another** representation of the input.
Take two independent standard Gaussian vectors $G_1,G_2$, independent
of $R,\theta$, and replace $G$ by $G_1\cos\theta+G_2\sin\theta$.
Conditional on $R,\theta$ this is still standard Gaussian independent
of $Z$. Conditional instead on $R,G_1,G_2$, the input and $y$ are
first harmonics of $\theta$. Each factor in $w$ is a sinusoid
with real coefficient vector
$$
             A_i=Ra_i+(b_i\cdot G_1,b_i\cdot G_2).
$$
The third harmonic has squared conditional norm
$\prod_i|A_i|^2/32$ by multiplication of three sinusoids.
It survives **every** affine refit.

Here is a bound independent of the number of Gaussian coordinates.
By $\operatorname{Var}(R^2)=\epsilon^2 V$,
$\Pr(R<3/4)<1/100$. Condition on $R\ge3/4$.
If $|b_i|\ge1/4$, the two-dimensional Gaussian density is at most
$1/(2\pi |b_i|^2)$, so
$\Pr(|A_i|<1/8\mid R)\le1/8$.
If $|b_i|<1/4$, then
$R|a_i|>3\sqrt{15}/16>5/8$. The same bad event requires a
Gaussian component of standard deviation $<1/4$ along $a_i$ to
be less than $-1/2$, whose probability is at most $1/8$ by
symmetry and the second moment. This also covers zero Gaussian
coefficients. A union bound shows that all three norms exceed or
equal $1/8$ simultaneously with probability greater than $1/2$.
Consequently the mean squared distance of $w$ from the affine span
is at least
$$
                     \frac{1}{64\cdot8^6}=2^{-24}.             \tag{2}
$$
In particular the reduction of error in predicting $y$ by adding
$w$ to all affine functions is bounded above by
$$
 \frac{|\mathbb E[yw]|^2}{\operatorname{dist}(w,\mathrm{Aff})^2}
 \le \tfrac94\,2^{24}\epsilon^2 V^2
 <\frac{V}{25000}.                                             \tag{3}
$$
For a unit output direction projecting to length less than one on
the moving subspace, the same inequality holds by scaling.

## Arbitrary depth

Write a circuit with $g$ products as a free affine output plus
one fixed output vector per product gate times the scalar gate
value. This is valid even when the gates are reused. Pad to
$g=d+1$ by zero gates. Absorb the constant and linear parts of
the first product into the free operations, leaving $u=\ell_1\ell_2$
for homogeneous linear forms. The second gate has shape
$(a+\ell+bu)(a'+\ell'+b'u)$. Its only cubic contribution is
$u(b\ell'+b'\ell)$, a single factored cubic. All even terms
are orthogonal to the target and to all odd terms by the joint
symmetry $(Z,G)\mapsto(-Z,-G)$.

Project off the output span of gates three and later. At most
$(d-1)V$ target power is removed. On its orthogonal complement
the surviving odd prediction is affine plus a scalar cubic times
one fixed vector. Apply (3) along that vector after normalization.
Even terms cannot improve the fit. The captured power is thus at
most $(d-1+1/25000)V$. But $D$ is a multiple of four, so
$$
     99D/100-(d-1)\ge1/25,
$$
including the integral case when the difference is one. This
contradicts the 10% RMS requirement. The proof covers arbitrary
depth and all exceptional small $K$.

It also gives a sharp product plateau at any relative squared
tolerance $0<\eta^2<1$ for which
$w_*=(1-\eta^2)D$ satisfies
$w_*-(\lceil w_*\rceil-1)>1/25000$. The signed law then needs
exactly $\lceil w_*\rceil+2$ products. The absolute-value law has
zero-product upper bound whenever $\eta^2\ge(V-1)/V$.

## What resolved sites and magnitudes reveal

Condition on the entire static field, including $q$, and on all
moving coefficient magnitudes in the chosen real polarization bases.
A single resolved site has the same complete velocity trajectory
law under $c=q$ and $c=|q|$. This includes all derivatives in time.
In fact the exact criterion for a finite list of sites in this
**joint experiment** is that their coordinates all agree modulo
$\pi$. This allows simultaneous observation at eight antipodal
lattice translates of one site.

For sufficiency there is nothing to prove on $q\ge0$. On $q<0$
conjugate each moving complex coefficient **after** multiplying it
by its spatial phase at a chosen base site. Conditional uniform
phases are preserved, and the polarizations are real. This reverses
time at that site. It works simultaneously at all the specified
sites because every relative spatial phase there is a real sign.

For necessity, if sites $x,y$ violate the congruence then some
retained moving $k$ has $\sin(k\cdot(y-x))\ne0$, using $e_1$,
$e_1+e_2$, $e_1+e_3$. For $q<0$ compare the conditional two-time
covariance trace of the velocities at $x$ and $y$. The moving
contribution is a linear function of the individual squared
magnitudes, with the coefficient for each polarization of that $k$
changing by a nonzero multiple of
$\sin(k\cdot(y-x))\sin(k_1 |q|h)$ at lag $h$. At any fixed nonzero
lag the second sine is nonzero almost surely by the density of $q$.
The magnitudes are independent with continuous nondegenerate laws,
so this difference cannot vanish almost surely. A conditional
covariance difference on an event of positive probability separates
the joint experiments.

If only the static field is retained as side information, the moving
fields are Gaussian and the criterion instead is
$$
 \sum_{u,v=-K}^K \sin(ja_1+ua_2+va_3)
 \left(I-\frac{(j,u,v)(j,u,v)^\top}{j^2+u^2+v^2}\right)=0
 \quad (1\le j\le K)                                          \tag{4}
$$
for every pair separation $a$. Indeed the difference of the two
lagged moving covariance matrices is a sum over $j$ of these
matrices times nonzero constants times $j^{-2}\sin(j|q|h)$.
The time harmonics are independent and the conditional means agree.
Do not drop the magnitudes from the first necessity statement.
For example, at $K=1$, $a_1=0$ and $\cos a_2=\cos a_3=-3/4$,
(4) holds. All diagonal and $(2,3)$ entries cancel by joint
negation of $u,v$, and the $(1,2)$ entry is proportional to
$\sin(a_2)(1/2+2\cos(a_3)/3)$, with the analogous cancellation
in $(1,3)$.

## Mean-free lifts

When using a steady pressureless interpolation $E$ that matches
all frequencies through $K$ including the mean, take
$$
 U(x,h)=ce_1+E(L-ce_1)(x-ch e_1).
$$
Then $P_K U=L_h$ **including the zero mean**. The real linear interpolation in
[the construction](TRANSLATION_ORBITS.md#1-exact-interpolation-by-disjoint-tubes)
is continuous at fixed $K$. Since $E(L-ce_1)$ is steady and pressureless,
the formula is its Galilean boost. An independent uniform spatial
translation of the whole lift ensures homogeneity and stationarity
without changing the resolved orbit law. Time shifts are absorbed
by translations conditional on the lift and speed. This is the
mean convention for the remaining claim. This is an expensive
realization in hidden energy. The measured squared velocity has
expectation $\Theta(K^2)$, while (9) of
[Translation orbits](TRANSLATION_ORBITS.md#4-what-an-unseen-translation-costs-in-kinetic-energy)
forces expected full squared velocity at least of order $K^{7/2}$
for that lift. The cost comparison charges only arithmetic on measured
input. It gives no such result under a uniform kinetic energy ratio.

## A full one-site obstruction, even with zero mean

The resolved one-site equivalence above does **not** extend to raw
full velocities for any smooth homogeneous pressureless lift by
rigid translations, regardless of how the mean is handled.

Suppose $U(x,h)=U_0(x-ch e_1)$ and put $W=U_0-ce_1$. Pressureless
Euler implies $(W\cdot\nabla)W=0$. The nonconstant resolved Fourier
coefficients of $W$ span all of $\mathbb R^3$ in real and imaginary
parts almost surely. For example the two transverse parts at $e_1$
span $e_1^\perp$ almost surely, and the mode at $e_2$ has a nonzero
$e_1$ component almost surely by the full density.

Every nonzero $W(x)$ is parallel to an integer vector. Indeed
the integral curve through $x$ is a straight line of constant
velocity $W(x)$. Its closure is a translate of a connected
subtorus with annihilator
$\{k\in\mathbb Z^3:k\cdot W(x)=0\}$. One may see the density
statement by averaging each Fourier character along the line.
The limit agrees with Haar measure on the subtorus, by extending
a basis of this saturated integer lattice to a unimodular basis.
Continuous functions then follow by trigonometric approximation.
If the closure has dimension three the field is constant by
continuity. If it has dimension two the field is constant on an
entire rational plane in the torus. Every straight trajectory
transverse to that plane must hit it, contradicting constancy
along trajectories. Thus the whole field would take values in
the parallel vector plane, again contradicting the Fourier span.
Only dimension one remains, forcing a rational direction.

On a small connected neighborhood where $W\ne0$ the normalized
direction is therefore constant, by continuity into a countable
set. At a point with $W=0$ and $\partial_1W\ne0$ we can simply
read $U_0=ce_1$. Also at such a zero,
$\partial_1 W$ cannot be a nonzero multiple of $e_1$. Indeed
on a short punctured segment in the positive $e_1$ direction the
velocity is nonzero with constant direction tending to the direction
of $\partial_1W$. Were that direction parallel to $e_1$, the
straight-line trajectory would reach the zero, which is impossible.
At a nonzero $W$ with $\partial_1W\ne0$, the derivative is parallel
to $W$, and $W$ cannot be parallel to $e_1$ by the steady equation.

At any site where $v=\partial_h U(x,0)\ne0$, the vector $v$ is
therefore not parallel to $e_1$, and $U_0(x)-ce_1$ is zero or
parallel to $v$. Denote by $P_v^\perp$ the orthogonal projector
onto the complement of its line. The scalar
$$
                 c=\frac{e_1\cdot P_v^\perp U_0(x)}
                           {e_1\cdot P_v^\perp e_1}
$$
is now determined from the raw one-site trajectory. The event of
a nonzero derivative and negative recovered speed has positive
probability for the signed law. Indeed $q<0$ has positive probability,
$P_K\partial_h U=-qH$ is then nonzero almost surely on that event,
and a nonzero continuous derivative field is nonzero on positive
spatial volume. Integrate over sites and use homogeneity of the
trajectory law. In the absolute-speed law the event is impossible.
The obstruction requires pressureless rigid translation of the
**full field**. It gives no uniform lower bound on the frequency of witnessing such a moving
site. Subtracting the boost itself before observing changes this experiment.


### Two samples suffice for this distinction

The derivative can even be replaced by a fixed, sufficiently
short time difference, with a qualification. A finite difference
crossing different pieces of a tube lift need not give the speed
identity exactly. Nevertheless take a deterministic sequence of
nonzero lags tending to zero and let $v_h$ be the vector of
difference quotients. The joint laws of $(U_0(x),v_h)$ converge
weakly to those with the derivative under either label. Since
the two limiting laws differ, a bounded continuous function of
the pair separates the limits. Its expectations differ for every
sufficiently small nonzero lag. This proves separation by two
raw full point readings without any uniform lower bound on the
size of the contrast over lifts.

## How many linear readings can distinguish the laws?

The entire resolved time history has total variation
$p=\Pr(q<0)$ between the two trajectory laws, and that bound
already holds for a few scalar measurements described below.
Perfect identification fails. On $q\ge0$ the laws have
the same contribution. The sign of the drift is the only missing
information for discriminating the two remaining contributions,
both supported on $-1/\epsilon\le q<0$.

Use one complex moving coefficient with $k_1=1$, writing
$W(h)=w e^{-ich}$, where $w$ is a circular Gaussian independent
of $Z$. Choose $0<h<\pi\epsilon/2$. Three real readings
$\operatorname{Im}W(0)$ and $\operatorname{Re}W(\pm h)$ suffice.
Indeed
$$
 \operatorname{Re}W(h)-\operatorname{Re}W(-h)
                 =2\operatorname{Im}w\,\sin(ch).
$$
On $q<0$ the sign of this difference times $\operatorname{Im}w$ is
positive for the absolute speed and negative for the signed speed,
almost surely. On $q\ge0$ the data are identical in the common
coupling, including any aliasing at large speeds. Two real **space-time** linear
readings suffice too, using that difference and the central reading.
One can use just two times for these two linear readings by replacing
the central reading with
$\operatorname{Im}W(h)+\operatorname{Im}W(-h)=2\operatorname{Im}w\cos(ch)$.

These counts are minimal for attaining full total variation with
fixed noiseless linear readings of the resolved trajectory at any
finite set of times. A single linear combination of the coordinates
at these times has, given $Z$, a Gaussian contribution from the
remaining input with variance a trigonometric-polynomial expression
in $c$ (a finite exponential sum for arbitrary time gaps). Unless
identically zero, that variance is positive except at isolated
speeds, giving overlapping densities on the two $q<0$ contributions. If
identically zero only the same static control remains. Thus one
reading cannot attain $p$.

Likewise two readings each confined to a single time cannot attain
$p$. Given $Z$, write their Gaussian coefficients as a two-row
matrix acting on $G$. Its Gram determinant is real analytic in $c$.
If nonzero except on a null set, the same overlapping-density
argument applies. If identically zero and the times differ, rotate
all moving coefficients to the first time. The first row is fixed
and the second travels by orthogonal rotations preserving its
norm. If both are nonzero it must be a fixed multiple of the first
by collinearity and continuity in $c$. Hence the second and then
the first have only static Gaussian coefficients. If one is zero,
the sole remaining Gaussian scalar has constant variance. The
readings then have the same law under the two $q<0$ contributions.
Equal-time readings have the same law by stationarity.
These minimality arguments concern nonadaptive linear measurements,
and use no lower bound uniform over all choices of nearly singular
readings.

Run `python3 -B checks/verify_orbit_cost.py`
for exact scalar, dimension, moment and phase checks. The lift
construction and the analytic probability arguments are separate from
those finite checks.
