# The cost of predicting one coefficient despite matching correlations

The [homogeneous packet example](HOMOGENEOUS_FLUX.md) has a
diagnostic. The complex velocity–acceleration cross-spectrum differs
between its two laws. Here we match it, and in fact match **all joint
moments up to any fixed order specified in advance**. A cubic
multiplication gap can persist for a **single complex coefficient**.
The proof uses the input dimension an arithmetic circuit must inspect.
Counting nonlinear output directions alone would miss this gap.

There are two separate conclusions.

1. The full cross-spectrum, together with the two full power tensors,
   fixes the entire error curve for affine predictors plus arbitrary
   scalar features in fixed directions **when the target is a
   deterministic function of the snapshot**. This is an elementary
   second-moment result. It explains why a new argument is necessary.
2. For actual binary multiplication gates, the second-moment
   conclusion fails. In the example below even an arbitrarily high
   fixed list of joint moments cannot bound the ratio of costs.
   The hard lower bound applies to the full measured time derivative
   at a fixed relative tolerance as well as to one coefficient.

## 1. The positive identification result

Let $L,Y$ be finite-dimensional square-integrable real random vectors.
Center the variables and project each coordinate of $Y$ in $L^2$ of
the sample onto the span of the observed coordinates. Write $Y=A L+T$.
The residual matrix is
$$
 C_T=C_Y-C_{YL}C_L^\dagger C_{LY}. \tag{1}
$$
This follows from the normal equations on the range of $C_L$, so
singular covariances are allowed. For a predictor using an affine part
and $q$ fixed output directions with arbitrary square-integrable
functions of $L$, projecting off their span leaves at least the tail
after the largest $q$ eigenvalues of $C_T$. If $Y$ is measurable
from $L$, so is $T$. Its leading $q$ directions attain that bound.
For general $Y$ apply the calculation instead to $\mathbb E[Y\mid L]$
and add the irreducible conditional variance. Mere second moments
need not then suffice. This is the usual principal-component
variational principle after linear regression.

For a homogeneous pair of real fields a common uniform translation
diagonalizes these second moments in frequency. Including both sine
and cosine coordinates, the full complex matrices
$\mathbb E[L_k L_k^*],\mathbb E[Y_k L_k^*],\mathbb E[Y_k Y_k^*]$
at each $k\ne0$ determine the covariance. Translation forces every
other conjugate cross-frequency moment to vanish. The opposite
Fourier mode is obtained by conjugation. Mean-mode means and
covariances must also be supplied if present. Scalar real work alone
does not give (1).

## 2. A hidden bit with an input-dimension bound

Fix $D\ge4$. Let $h$ be uniform on the real unit sphere in
$\mathbb R^D$, and $B$ an independent uniform sign. Given $h$,
take $z$ uniform on the unit sphere of $h^\perp$, independent of $B$.
Define
$$
 g=\frac{B}{\sqrt D}h+\sqrt{1-1/D}\,z,\qquad
 \|g\|=\|h\|=1,\qquad \sqrt D\,g\cdot h=B. \tag{2}
$$
Thus $D$ real products recover the label **exactly**, followed
by a free linear combination. Given an arithmetic circuit with
$q$ real binary product gates, put $r=2q+1$. For $r<D-2$,
$$
 \mathbb E|\widehat B-B|^2\ \ge\
      1-\sqrt{\frac2\pi\frac{r}{D-r-2}} . \tag{3}
$$
Inputs may be any fixed affine functions of $(g,h)$.
Independent auxiliary data may also be given, even when fixing
them changes these affine forms. No bound on coefficient size,
degree or depth enters (3).

**Proof.** Freeze the auxiliary data. Each product factor is
an affine function of the original inputs and earlier products.
Collect the $g$-parts of these $2q$ affine forms and of the final
scalar readout. Giving the predictor the entire vector $h$ and
the projection $Pg$ onto the span of these forms can only help.
This follows by induction over gates. Enlarge the span to dimension
$r$ if necessary. Crucially it is fixed independently of $h$.
With $u=Ph$ and $t=|u|^2$, the conditional law of $Pg$ given $h,B$
is the translate by $B u/\sqrt D$ of the projection of
$\sqrt{1-1/D}\,z$. On the range of $P$, the projection from
$h^\perp$ composed with its transpose is $I-uu^T$. Almost surely
$t<1$. Applying the inverse positive square root and rescaling,
one obtains the first $r$ coordinates of a uniform unit vector in
$\mathbb R^{D-1}$ translated in a fixed direction by
$$
                  \pm d,\qquad d^2=\frac{t}{(D-1)(1-t)} .
$$
This conditional change of coordinates is invertible.

The unshifted density on the unit $r$-ball is proportional to
$(1-|x|^2)^{(D-r-3)/2}$, by integrating out the other coordinates.
It is radially nonincreasing. The total variation distance between
the two translates is consequently the difference of their masses
on the half-space closer to the positive center. It equals the
unshifted one-coordinate mass on $[-d,d]$. This is bounded by
$2d\,\Gamma((D-1)/2)/(\sqrt\pi\,\Gamma((D-2)/2))$
from the density at zero. The gamma ratio is at most
$\sqrt{(D-2)/2}$ by Cauchy–Schwarz in the gamma integral.
Also $t\sim\operatorname{Beta}(r/2,(D-r)/2)$ by a normalized
Gaussian representation, so $\mathbb E[t/(1-t)]=r/(D-r-2)$.
Taking expectations bounds the average total variation by the
square root in (3). For either sign the likelihoods share a common
part of mass one minus total variation. On that part the mean of
the two squared errors is at least one, since
$((x-1)^2+(x+1)^2)/2=1+x^2$. This proves (3).

This is a bound on multiplication count for a circuit with one
output. An arbitrary nonlinear scalar feature could itself equal
the answer. Also, allowing the *directions* of the linear readings
to be chosen freely as functions of $h$ would defeat the argument.
That operation is not free in the stated circuit model.

## 3. A homogeneous velocity that encodes the label

Fix a moment order $p\ge4$. We use normalized $2\pi$-periodic
volume, both Fourier signs and the cube measurement $P_K$ of
[the matched transfer construction](MATCHED_FLUX.md). Choose a
large integer $K$ divisible by 200, $M=K/100$, $D=M^3$. Use the
unit outward-flux octave field $X$ of that note for all dyadic
$\ell\le K^{1/3}$. Thus $\|X\|_\infty=O(1)$,
$\|\nabla X\|_2=O(K^{2/9})$ and the outward flux is one over
a growing interval ending at a radius comparable to $K^{1/3}$.
This is a shorter plateau than the one reaching order $K$ in that
note. The present cascade and the data encoding occupy different
bands.

Write $k_0=(K/2,0,0)$. Form a measured field $L_*$ by adjoining
these real half spectra to $X$, always including conjugate partners.

* A marker $K^{-6}e_2$ at $k_0$.
* Independent fair signs $s_j$, $1\le j\le p$, as
  $K^{-6}s_j e_1$ at $15j e_3$. They are independent of $g,h$.
* For each $k\in\{3M,\ldots,4M-1\}^2\times\{5,10,\ldots,5M\}$ use the coefficient
  $K^{-6}(g_i u_k+h_i v_k)/|k|$, where $i$ indexes the box
  bijectively and $u_k,v_k$ are fixed real orthonormal vectors
  perpendicular to $k$.

Take $K$ sufficiently large depending on $p$. The sign markers do not
collide with the axial frequencies $3\ell e_3$ of $X$, since no
power of two is divisible by five. Each individual input
field is solenoidal and mean free. Put $S=\prod_{j=1}^p s_j$.
The easy label is $b=S$. The hard label is $b=S B$. Add a hidden
pair $H_b$ with half spectrum
$$
      a=(0,0,3K)\mapsto K^{-1/3}e_1,\qquad
      d=k_0-a\mapsto b K^{-1/3}e_2. \tag{4}
$$
Finally translate *everything* by an independent uniform origin
$\theta$ on the torus. Denote the full field by $U$ and its
measurement by $L=\tau_\theta L_*$. This gives homogeneous
initial laws for the unforced equations. For each law the label
and the translated output are measurable from $L$. In particular we can extract the following readings.

* the normalized axial coefficient at $3e_3$ is $z=e^{3i\theta_3}$,
  and the normalized $j$th sign coefficient times $\bar z^{5j}$
  gives $s_j$.
* the two normalized polarization readings at a common box
  wave are $g_i e^{ik\cdot\theta},h_i e^{ik\cdot\theta}$. The
  real part of the first times the complex conjugate of the
  second gives $g_i h_i$ with two real multiplications.
* the normalized marker at $k_0$ gives $e^{ik_0\cdot\theta}$.

These normalizations and the Fourier measurements are fixed
real linear maps except where products, powers or the sign are
specified. The viscosity $\nu=\|\nabla U\|_2^{-2}$ is deterministic.
The two sphere contributions to squared gradient norm sum to
$4K^{-12}$, the sign contributions have fixed magnitudes, and
the hidden waves dominate with order $K^{4/3}$. Thus dissipation
is one and $K\asymp\mathrm{Re}^{3/4}$ for unit length and
$\mathrm{Re}=\|U\|_2/\nu$. The speed can vary slightly with the
sample. It agrees under the coupling. The observed dense arrays
are very weak, and their exact readout has large gain.

## 4. Exact observations and moment matching

Under the coupling $L$ and all velocity mode energies are equal.
The only nonzero measured convection from (4) is
$$
 T_{k_0}= i b\,e^{ik_0\cdot\theta} C e_2,\qquad
 C=(K/2)K^{-2/3}, \tag{5}
$$
and its conjugate. Indeed only the $e_1$ wave advects, the output
is already transverse, and all low–high interactions miss the
measured cube. This also proves equality of the whole measured
pressure under the coupling. The measured low field acting on
itself cannot reach $k_0$ since all other low waves have maximum
norm below $K/10$ and the mean is zero. Hence the two acceleration
outer products at the output agree, the viscous correction being
in quadrature with (5). All other measured accelerations agree.
The work from the only occupied triad involving hidden modes,
$a+d=k_0$ and its signed reorderings, is zero on every leg since
all three coefficients are real before translation. Therefore
every mode's energy and its first derivative agree sample by
sample, and so do the entire instantaneous flux curves.

The unit plateau on the background persists exactly. Indeed neither
a single box wave nor the marker can meet two background or sign
waves by size. Two box waves reaching a low frequency can in
principle do so, but their coefficients are real. The axial and
second background waves and the sign waves are also real, whereas
the third background wave is imaginary. The latter requires a
separate exclusion. Both box waves have third coordinates divisible
by five, while the third background wave has coordinate $4\ell$.
Thus such a triple cannot close. The added axial modes cannot
advect a passive wave of $X$ to another occupied passive wave.
That would require $15j=3\ell$, impossible for dyadic $\ell$.
Only the original octave work remains. In particular every cut
on the stated plateau has flux exactly one.

Write $Y=-P_K\partial_t U$ at zero. The joint law of $L$ and $Y$ need not agree. Nevertheless **every
joint moment of all velocity coefficients, even the hidden ones,
through degree $p$ agrees**. To see this condition on $g,h,\theta$.
A monomial involving an even number of the signed $d$ coefficients
is identical for both laws. An odd number contributes one factor
$S$ in the easy law or $SB$ in the hard law. There are fewer than
$p$ remaining factors, so some $s_j$ occurs only in $S$ and
averages to zero. This works with arbitrary conjugations and
components. By the equation, pressure and first time derivative
have degree at most two, and a time derivative of order $r$ of
velocity has degree at most $r+1$ at the initial time. This last
fact follows recursively by the product rule at fixed viscosity.
Thus all joint moments of velocity, pressure and velocity jets agree
when the sum of these degree bounds is at most $p$. In particular,
at $p\ge4$ the full cross and auto spectra of velocity and
acceleration agree as do all their means. Higher fixed orders
require more sign markers.

## 5. Prediction, with a common normalization

The target is $Y=-P_K\partial_t U$ at time zero. Its $k_0$ coefficient
is (5) plus a known linear viscous term. The remaining baseline
$Y_0=P_K(\mathcal N(L)-\nu\Delta L)$ obeys
$$
 \|Y_0\|_2=O_p(K^{2/9})=o(C),\qquad
 \|T\|_2^2=2C^2 .
$$
For the first bound the finite background is uniformly bounded,
and the extra visible inputs have sum of coefficient norms
$O_p(K^{-6}(1+\sqrt D))$ or smaller by Cauchy–Schwarz.
Their gradient norms are $O_p(K^{-5})$. Bound the Laplacian by
$\sqrt3 K$ times the gradient norm before multiplying by $\nu$.
All $O_p$ here denote deterministic uniform estimates with constants
depending on the chosen integer $p$.

The easy predictor recovers (5) with $O_p(1)$ products and ignores
the baseline at fixed positive tolerance. The hard predictor also
computes $B=\sqrt D\,g\cdot h$ exactly in $2D$ real products from
the translated readings. For a lower bound, condition on $\theta$ and
all marker signs. After this conditioning every revealed velocity
coordinate is affine in $g,h$. Contract any predictor onto the
unit direction of (5) with $b=S$, including both conjugate modes,
and divide by $\sqrt2 C$. Its target is $B$ because viscosity is
in quadrature and all other terms are disjoint in frequency. This
is a scalar readout of the original gates after the conditioning.
Inequality (3) applies uniformly in the conditioned data. For
$r=2q+1<D-2$ it gives
$$
 \mathbb E\|\widehat Y-Y\|_2^2
   \ge 2C^2\left(1-\sqrt{(2/\pi)r/(D-r-2)}\right).
$$
In particular for any fixed $0<\delta<1$, a relative RMS error
at most $\delta$ requires
$$
              q\ge \left(\frac{(1-\delta^2)^2}{2((1-\delta^2)^2+2/\pi)}-o(1)\right)D
$$
under the hard law as $K\to\infty$, including the trivial case
$r\ge D-2$. For 10% relative RMS the coefficient is greater
than 0.30 for sufficiently large $K$. The same lower bound holds
for the single coefficient including viscosity, and for either
convection target with viscosity removed. On the easy law the sign
product also averages to zero against every affine measurement
since $p\ge4$. A zero-product relative error bounded away from one
is therefore impossible for large $K$. The comparison is
$\Theta_p(1)$ versus $\Theta_{p,\delta}(K^3)$ products.

The predictors use the **measured velocity alone**. Equality of
statistics does not license extra nonlinear measurements as free
circuit inputs. In particular, the argument conditions the input
to be affine in the random directions. The pressure matches between
laws but is a nonlinear function of them. The [pressure calculation](PRESSURE_READINGS.md) removes that
quadratic term in a variant by a controlled hidden stress. It also
sharpens the velocity-only 10% bound above to $0.44D$, and gives
an exterior pressure reading that defeats the fixed-accuracy gap. If a sensor
directly resolves (4), its signed coefficient can be combined with
the other hidden wave to predict (5) in constant cost in both laws.

The two possible inner products in (2) are separated by $2/\sqrt D$.
The formula for the bit is polynomial on this input family.
It has no size-independent conditioning guarantee. Each realization
is a smooth trigonometric polynomial with a local classical solution.
The lower bound at positive accuracy uses the geometry of two
dependent continuous arrays, each marginally uniform on its sphere. A single bit extracted by an arbitrary
nonlinear oracle would erase the example. The sharp comparison
concerns the specified real arithmetic model. No time history,
genericity, angular isotropy or finite sensor precision is assumed.

Run `python3 -B checks/verify_cross_spectrum.py` for the frequency,
sign, projection and response tests. The sphere argument and the
asymptotic lower bound are proofs above, separate from finite checks.
