# Two simultaneous increments can hide cubic cost on smooth Euler flows

This construction uses the shear geometry of [Cubic gap](CUBIC_GAP.md)
and the prediction model of [Evolving cost](EVOLVING_COST.md).
Its distinguishing random input is a single orthogonal matrix.
Reflection proves the observation identity without a density estimate.
All velocity fields are uniformly bounded in amplitude.

## Result

On the $2\pi$ torus with normalized spatial measure, let $n=2^J$,
$J\ge0$, $K=256n-1$, $M=24n^3$ and $\tau=n^{2/3}t$.
Write $P_K$ for the cubical Fourier projection and $N$ for positive
Leray-projected convection. Use either $u(t)$ or $P_Ku(t)$ as input
and either $P_K N(u(t))$ or $P_K N(P_Ku(t))$ as target.

A width-$d$ prediction uses one continuous affine map of the current
velocity plus arbitrary measurable scalar functions of it multiplying $d$ fixed
real output vectors. Use the $L^2$ topology on full fields. Loss means
mean squared spatial error divided by expected squared target norm.

We construct pairs of homogeneous, cubically symmetric ensembles of
global smooth solutions of unforced untruncated Euler. Each pair has
the following properties.

* At **every** time the laws of any two simultaneous vector increments
  with common base agree. The whole one-point velocity processes agree.
  A lagged low-frequency covariance distinguishes the ensembles.
* Initially, the complex modal work vectors can be coupled to agree
  samplewise. Every dyadic shell $s\le|k|_\infty<2s$ within the cutoff
  has expected kinetic energy $4096s^{-2/3}$. The expected outward flux
  across every cubical cut $1\le m<43n$ is $1/256$. The initial input
  covariance on the mean-free solenoidal cube is positive definite.
* Uniformly for $|\tau|\le1/50$ the following budgets apply to all
  four choices of input and target and **all** the listed tolerances.
  The hard law needs more than $M/8=3n^3$ nonlinear directions.
  Every scalar multiplication circuit with free affine operations has
  at most one such direction per binary product gate.

| Common accuracy power $B$ | Relative squared error | Easy directions | Easy real products |
| ---: | ---: | ---: | ---: |
| 0 | $[0.80,0.85]$ | 12 | 36 |
| 384 | $[0.0096,0.01035]$ | 24 | 48 |

The first pair has no component added to shift the tolerance. At zero
it works throughout $[31/40,7/8]$. The second adds a common,
easily readable component and includes 10% RMS throughout the interval.
The same easy circuit works at every time. There is no claim of
stationarity or of cheap linear operations in actual runtime.

## 1. The orientation experiment

Use indices $0,1,2,3$, labels $\beta=(0,1,-1,2)$, and the involution
$J_0=(01)(23)$. Draw $O$ uniformly on the component of $O(4)$ with
determinant $\sigma=\pm1$. Put

$$
 C=\operatorname{diag}(C_2,C_2),\quad
 C_2=\frac1{\sqrt2}\begin{pmatrix}1&i\\1&-i\end{pmatrix},\quad
 W=COC^*,\quad \bar W_{ij}=W_{J_0(i),J_0(j)}.
$$

Set
$$
 x_1=W_{10}+W_{02},\quad x_2=W_{12},\quad
 x_{-s}=\bar x_s,\quad y_{1-\beta_j}=W_{2j},\quad
 X(\xi)=\sum_{s=\pm1,\pm2} x_s e^{is\xi},\quad
 Z(\xi)=\sum_{r=-1}^2 y_r e^{ir\xi}.
$$

The active labels are $i-\beta_j$ in rows $i=0,1$, omitting zero.
By unitarity $\sum|y_r|^2=1$, $|Z|\le2$, $|X|\le2\sqrt3$,
the last bound using three entries per active row. Isotropy of second
moments gives $E|x_1|^2=1/2$, $E|x_2|^2=1/4$.

For any three sites $\xi_l$, test the two active differences and all
three complex passive values by a real linear functional
$\sum_l[d_lX(\xi_l)+f_lZ(\xi_l)+\bar f_l\overline{Z(\xi_l)}]$,
where $d_l$ are real with zero sum. This is $\sum H_{ij}W_{ij}$ with

$$
 H_{ij}=\sum_l (d_l,d_l e^{i\xi_l},f_l e^{i\xi_l},\bar f_l)_i
                               e^{-i\beta_j\xi_l}.
$$

The two omitted entries have coefficient zero. Thus $H$ has rank at
most three. Its pullback $C^\top H\bar C$ is real because the test
is real for all real matrices before imposing orthogonality. A
reflection fixing this pullback's column space flips $\det O$ and
preserves the test. By characteristic functions the indicated joint
law is independent of orientation. For just one site one may drop
the zero-sum constraint. Deleting two entries from a rank-one
matrix still leaves rank at most three.

The entire $x$ marginal and entire $y$ marginal each agree separately
because each uses just two real rows. Every polynomial moment through
degree three agrees by reflecting an unused row in each monomial.
Rotating the last two real rows gives passive common-phase invariance
conditional on the active field.

### The two arms

Use the large arm $(x,4y)$ with determinant $\sigma$ and the small arm
$(x/16,16y)$ with determinant $-\sigma$, **each** with unconditional
probability $p_*=15/128$. Use $\sigma=-1$ on the easy law and $+1$
on the hard law. All remaining samples are common. An individual test
still matches under either fixed scaling. To couple work, pair a large
arm to the other's small arm using exactly the same $O$, and conversely. One active and two passive factors always scale by $16$.

### Power computation

Before either scaling write $B_r=\sum_{s+v=r}x_s y_v$.
The exact variances are

| $r$ | −3 | −2 | −1 | 0 | 1 | 2 | 3 | 4 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $18 E_-\lvert B_r\rvert^2$ | 1 | 3 | 5 | 3 | 3 | 2 | 3 | 1 |
| $18 E_+\lvert B_r\rvert^2$ | 1 | 3 | 2 | 3 | 3 | 5 | 3 | 1 |

Here is a short calculation rule. For four slots write $\pi,\lambda$
for pairings and $\Delta_\pi(i)$ for the indicator that paired row
indices match via $J_0$. Then
$$
 E_\sigma\prod_{v=1}^4 W_{i_v j_v}
 =\sum_{\pi,\lambda}\frac{6[\pi=\lambda]-1}{72}
  \Delta_\pi(i)\Delta_\lambda(j)
 +\frac{\sigma}{24}\varepsilon(i)\varepsilon(j)
$$
where $\varepsilon$ is the alternating symbol. For unrestricted real
Haar $O$ use equality in each pairing. Odd row counts vanish. One row
has sphere fourth moments $\sum_\lambda\Delta_\lambda/24$ by rotation
in a coordinate plane. Given a row $a$, another row has covariance
$(I-a^\top a)/3$, giving coefficients $5/72,-1/72,-1/72$ for two
distinct repeated row labels. Summing over row pairings also gives
the one-row value. To condition on sign multiply by $1+\sigma\det O$.
Row and column flips force each index to occur once in the determinant
term. Alternation and the determinant expansion give $1/24$ on ordered
indices. The asserted complex version follows from $CC^\top=J_0$
and $|\det C|=1$. The checker expands every term and independently
integrates a unit-quaternion parametrization.

## 2. Shear geometry and scaling

Take $c=e_1$, independent uniform integers $i,j,l\in[0,n)$, and
$$
 p=(42n+3i,24n+3j,9n+3l),\qquad
 a=\frac{c-p(p\cdot c)/|p|^2}{|c-p(p\cdot c)/|p|^2|^2},
 \qquad b=\frac{p\times c}{|p\times c|}.
$$
Thus $a\cdot p=b\cdot p=b\cdot c=0$, $a\cdot c=1$ and $|a|^2\le5$.
Use scaled velocity $U=n^{1/3}u$, scaled target $Y=n^{-1/3}$ times
the physical target. Insert the **actual scaled arm coordinates** into
$X,Z$ and set $\xi=p\cdot x$, $\upsilon=(p+nc)\cdot x$. Then
$$
 U_\tau=aX(\xi)+b\left[e^{i\upsilon-i\tau X(\xi)}Z(\xi)
                    +\text{complex conjugate}\right].
$$
Only the first component advects, the pressure is constant and the
formula solves Euler. Randomize by a uniform torus translation and a
uniform signed coordinate permutation acting on both argument and
velocity. Use the same choices on each side of any coupling.

At any fixed time the common passive phase $e^{-i\tau X(\xi_0)}$
can be removed by conditional circularity. The three remaining passive
values depend only on the matched tuple from Section 1. This proves
the increment claim, also at unequal spatial separations. The entire
one-point process depends only on its initial $X,Z$. Equal-time
velocity covariances follow by integrating products of increments in
both displacements, using zero spatial mean. Differentiating the
modal energy identities gives equality of all mean real transfers.
At zero each occupied passive mode has complex work $i\bar y_r B_r$,
so the arm coupling proves the work-vector claim.

The positive passive line is $k_r=(r+1)p+nc$. Initially
$Y_{k_r}=ibB_r$ at $-3\le r\le4$ and all products are retained.
Only the pair $k_{-1}=nc$ is shared. For $h=r+1\ne0$, the absolute
coordinates are strictly decreasing and the largest is
$|h|p_1+n\operatorname{sgn}h$. Its residue modulo three determines
the sign of $h$, since $3\nmid n$. For $1\le|h|\le5$ the intervals
$[42n|h|,45n|h|)$ are disjoint, recovering $|h|$ and $p$.
For $|h|\ge6$ the maximum is at least $251n$, beyond the original
$226n$ bound. Hence no new frequencies contaminate old labels.
The active probes at $p,2p$ are also exclusive by magnitudes and
their maxima are divisible by three. Each high pair determines the
rotation up to overall sign, giving $M=24n^3$ equiprobable blocks.

Homogeneity makes distinct pairs uncorrelated. Each real normalized
sine/cosine eigenvalue for a single polarization equals the complex
coefficient power. From the table, including both signs of frequencies
and the two unconditional probabilities, the total, easy high and
hard high powers and the largest hard high eigenvalue are respectively
$$
 T=595/128,\qquad L=1375/384,\qquad U_*=25/6,\qquad
 \lambda_*=\frac{205}{384M}.
$$
For example $r=2$ gives $p_*(16\cdot5+2)/(18M)$. The low subspace
has at most twelve directions from three axes, two transverse
polarizations and two quadratures.

## 3. Common samples

Use the same translations and rotations on every branch. The following
probabilities are unconditional. The distinct samples are a mixture,
so no cross-advection between branches occurs.

* **Steady protection.** With probability $1/16$ take the same random
  block, choose uniformly one of its eight initial passive output
  pairs and use scaled coefficient $\sqrt{512}\,b$ plus the conjugate,
  with uniform phase. The covariance conditional on the block equals
  $64 I$ on the 16 real passive directions, denoted $V$. All such
  samples have zero target.
* **Terminal flux.** With probability $1/64$ use the terminal geometry
  with $x_1=y_{-1}=1/2$, $y_0=-i/2$ and all other independent entries
  zero. The two occupied passive pairs have work $+1/4,-1/4$. The
  expected flux is $F=1/256$ on $n\le m<43n$. The unconditional
  initial squared target power is $1/128$. The orthogonal arms have
  zero mean work by global sign symmetry.
* **Earlier flux.** For each dyadic $s<n$ use probability
  $\pi_s=((s/n)^{1/3}+s^{-1/3})/32$ and **physical** coefficients
  $t_s(1,1/2,0),i t_s e_3,t_s e_3$ at $P=(-s,2s,0)$, $Q=(s,0,0)$,
  $P+Q$, respectively, plus conjugates. Put
  $t_s=(F/(2s\pi_s))^{1/3}$. Only $\pm P$ advect. The occupied
  passive pairs give $+2s t_s^3,-2s t_s^3$, filling $s\le m<2s$.
  The eight output coefficients have magnitude $s t_s^2$ in physical
  units. As $\sum\pi_s<9/32$, their combined scaled squared power is
  $D=8(F/2)^{4/3}\sum_{s<n}(s/n)^{2/3}\pi_s^{-1/3}<3/128$ using
  $\pi_s\ge(s/n)^{1/3}/32$ and $\sum (s/n)^{5/9}<3$. Their multiplier
  on scaled time is bounded by $2s t_s n^{-2/3}\le1$.
  Write $e_*=D+1/128\le1/32$ for the two flux contributions.
* **Optional accuracy setting.** Only when $B=384$, use probability
  $1/8$ for scaled coefficients $\alpha e_1,\beta' e_3$ at $n e_2,n e_1$
  with $\alpha=1/4$, $(\beta')^2=32B$. The resulting four output
  coefficients have magnitude $\alpha\beta'$, contributing exactly
  $B$ squared power and no initial work. Here the cosine multiplier
  has amplitude $1/2$.
* **Completion.** With probability $1/8$ choose a dyadic shell with
  probability proportional to $1/s$, one pair uniformly there, and
  a uniform transverse unit real polarization with physical coefficient
  magnitude $s^{-1/3}$. This steady wave gives positive definite
  covariance. Use all remaining probability $\pi>5/32$ for a parallel
  shear on one uniform coordinate axis $e_j$ with one common uniformly
  chosen transverse unit polarization. At each positive $s e_j$ use
  physical magnitude $\sqrt{D_s/\pi}$ and an independent uniform
  phase, where $D_s$ is the expected kinetic energy deficit on that
  dyadic shell. Include conjugates as usual.

To check the deficits, use the usual half squared norm for kinetic
energy. The orthogonal arms and terminal triad contribute less than
$33n^{-2/3}$ by $E\sum |x_s|^2=3/4$ over the positive labels before
scaling. Steady protection adds $32n^{-2/3}$. These are at most
$65\cdot32s^{-2/3}$ on any one shell. The optional setting adds less
than $1537n^{-2/3}$ in shell $n$. Earlier triads and the single wave
add less than $4s^{-2/3}$ since at most two neighboring scales occur.
Thus every deficit is positive, common by second-moment matching.
All amplitudes in physical units are bounded independently of $n$ because
the earlier $t_s\le(16F)^{1/3}s^{-2/9}$ and the completion shear
is bounded by a convergent geometric series. Under Euler all
nonsteady branches are steady shears advecting transverse functions
by a real phase, so these uniform bounds persist for all time.

## 4. Uniform error budget

Write $h=|\tau|$. On each positive passive line with its carrier and
polarization suppressed, put $H=\|X\|_\infty$. For either target
$$
 Y_\tau=iP_K X A e^{-i\tau X}Z,\qquad
 A=I \ \text{or}\ P_K,\quad V_1=P_K X^2 Z.
$$
Both $Z$ and $XZ$ lie inside the initial cube. Exponential Taylor
remainders, including conjugate waves, give
$$
 \|Y_\tau-Y_0\|\le h H\|Y_0\|,\quad
 \|Y_\tau-Y_0-\tau V_1\|\le h^2 H^2\|Y_0\|/2,\quad
 \|U_\tau-U_0\|\le h\|Y_0\|.
$$
Consequently, on either orthogonal arm and for any fixed output
contraction $Q$, the change in $E\|QY_\tau\|^2$ lies between
$-12h^2 E\|Y_0\|^2$ and $24h^2 E\|Y_0\|^2$. Indeed the linear
term vanishes by $O\mapsto-O$, the remainder cross term is bounded
by $h^2H^2\|Y_0\|^2$, and the squared first difference lies between
zero and that same bound. For the whole target on the other branches
the linear term vanishes samplewise since the **unprojected** norm is
constant and $Y_0$ is already retained. Put
$S=12T+B/4+1/32$. The total squared target expectation is between
$$
 T+B+e_*-2Sh^2,\qquad T+B+e_*+2Sh^2.                  \tag{1}
$$

### Lower bound including every affine probe

Project onto all eight original terminal labels and polarizations,
keeping both transverse directions at the shared axes. Project further
off the span of the proposed $d$ projected nonlinear directions.
Call the resulting contraction $Q$. At zero the orthogonal arms
alone contribute at least $U_*-\lambda_* d$ to the raw hard error.
Grant the entire low subspace and use the eigenvalue bound on
the rest. At time $\tau$ this loses at most $12Th^2$.

Condition on the full block and orientation. Homogeneity means the
cross term of $QY_\tau$ with any continuous linear prediction uses
only inputs at the same old frequency pairs before applying $Q$,
all in the single polarization $b$. Other pairs are uncorrelated.
For whole fields pass to Fourier partial sums in mean square.
Write $Y'_\tau$ for the old labels before the extra projection,
$U'_\tau$ for the input on the current block's $V$. The sum of
cross covariances over the two arms **with** probabilities $p_*$
has Hilbert–Schmidt norm at most $20h$. Indeed the value at zero
is zero by parity. In an arm with active and passive scalings
$a',b'$, set $T'= (7/3)(a'b')^2$. The change is bounded by
$$
 h\big(2\sqrt3\, a'\sqrt{T'}\,\sqrt2 b'+T'\big)
       = h(1+\sqrt{72/7})T'
$$
by the first-difference estimates and the constant passive norm.
Summing yields $h(1+\sqrt{72/7})T<20h$.

For $\ell=\|(QL)|_V\|_{\rm HS}$, with $L$ here the linear map, the
cross term improves squared error by at most $40h\ell$. Steady
protection costs $4\ell^2$ on this very block after its probability.
Constants cannot help, since all means vanish. Completing the square
before averaging over blocks costs at most $100h^2$. Discarding
all other branches' nonnegative errors proves, for $d\le M/8$,
$$
 \text{hard loss numerator}\ \ge\
 U_*-\frac{205}{384\cdot8}-(12T+100)h^2.              \tag{2}
$$

### Fixed upper circuit

At low mode $ne_j$ use one representative $R$ per block with $Rc=e_j$.
For each $m\ne j$ the scaled prediction in component $e_m$ is
$$
 i\sum_{s=1,2}
   \Big(\sum_{\rm blocks}e_j\cdot U_{-sRp}\Big)
   \Big(\sum_{\rm blocks}e_m\cdot U_{sRp+ne_j}\Big).
$$
Exclusivity from Section 2 leaves only the selected block, and
$a\cdot c=1$. Negating its representative conjugates the coefficients
and reverses both polarization signs, which cancel. At time zero this
is the entire exact low mode. Subsequently missing passive inputs at
$r=-2,-3$ were initially absent, so their squared contribution is
at most $H^2 h^2\|Y_0\|^2$ by the input difference estimate and the
operator norm of multiplication by $X$. These inputs are retained
for both targets. The other branches cannot hit both probes. The
steady protection has no active wave, a single wave cannot hit both,
and every other nonterminal wave has a zero coordinate. This circuit
uses twelve complex products, each using three real products.

When $B>0$, for each unordered axis pair $i<j$, let $m$ be the missing
axis, $p'=ne_i$, $q'=ne_j$ and
$$
 A'=(e_j+i e_m)\cdot U_{p'},\qquad C'=(e_m-i e_i)\cdot U_{q'}.
$$
Output $iA'C'$ and $-iA'\bar C'$ along $e_m$ at $p'+q',p'-q'$.
Only one of the two possible advectors is present on this branch,
so expanding gives the exact contributions of the central passive
wave in either orientation. All other branches have at most one
axis of length $n$ per sample, even after evolution. The earlier
line $Q+jP$ meets the axes only at $j=0,1$ of lengths $s,2s$.
Thus four real products per unordered pair suffice and the omitted
sideband advection costs at most $Bh^2/4$ in expectation.

For the terminal flux triad, the high terms cost at most the full
target power and the omitted low terms at most $h^2$ times the initial
power, in total at most $1+3h^2$ times the initial power. The same bound suffices for
the earlier branches with zero prediction, since $H\le1$. Hence
$$
 \text{easy loss numerator}\ \le\
 L+e_*+(36T+B/4+3/32)h^2.                             \tag{3}
$$
Use (1)–(3) at $h=1/50$ and $e_*=1/32$. The easy ratio is increasing
in $e_*$ and the hard lower ratio decreasing. For $B=0$ these
bounds are below $0.794$ and above $0.854$, respectively. For
$B=384$ they are below $0.0096$ and above $0.01035$.
The initial unshifted statement follows by putting $h=B=0$.
The matching cubic upper order uses an exact $(4K+1)^3$ product
grid on the projected input. For the alternative true projected
target its RMS difference is at most $6h^2$ times initial target
RMS, by $(I-P_K)Z=(I-P_K)XZ=0$ and the second-order remainder.
The charged operations are only binary scalar products, since all
circuit outputs are affine in the inputs and the scalar gate values.

## 5. What changes along a trajectory?

**Snapshot loss integrated over time.** Integrating numerator and
denominator against any common probability measure on this time
window preserves the gap, even with a separate current-input rule
at each time. The easy circuit itself is independent of time. The
same conclusion holds if one bounds the ratio of expected losses
separately at every time. This argument does not exchange a supremum
over times with expectation over samples.

**Every sample.** Requiring $\|\widehat Y-Y\|^2\le\epsilon\|Y\|^2$
almost surely, including exact zero on steady samples, forces **both**
laws above $M/8$ at all listed tolerances. Project by $Q$ as before.
On the steady samples the identity forces the projected affine
constant and $QL|_V$ to vanish by their conditional covariance.
Now restrict either ensemble to its determinant $+1$ arm. Homogeneity
kills all other linear cross terms. From the $+1$ table the high
fraction is $19/21$ and the maximal high eigenvalue fraction is
$5/(42M)$. The relative loss on this arm for $d\le M/8$ is at least
$$
 \frac{19/21-5/336-12h^2}{1+24h^2}>\frac78 .
$$
This contradicts a samplewise guarantee by integrating on that arm.
For an almost-sure time-integrated guarantee the same proof works
after integrating over any fixed time distribution. Zero steady
loss forces the same annihilation for almost every time. Thus uniform
samplewise and ensemble-average accuracy are genuinely different here.

**A second time observation.** With two current and earlier snapshots
even the projected velocities suffice for a width-zero predictor.
Use $P_K(U_{\tau-\delta}-U_\tau)/\delta$ in scaled units, where
$0<\delta\le1/50$. Its error for the projected true target is at most
$\delta H\|Y_0\|/2$ by the exponential remainder, since the unprojected
norm is constant. For the other target add $h^2 H^2\|Y_0\|/2$.
Either target norm is at least $(1-hH)\|Y_0\|$. As $H\le2\sqrt3$,
the relative norm error is below $0.041$, including exact zero when
the update vanishes. This uses actual paired observations and assumes
no measurement noise. A memoryless predictor was essential.

## 6. A lag distinguishes the laws

Let $C_L(t,0)$ be the real Fourier dot-product covariance with its
initial value summed over $|k|=n$ and divided by two. Write $\Delta$
for hard minus easy. Then
$$
 n^{2/3}\Delta E C_L(t,0)>\frac18\tau^2
                   \qquad(0<|\tau|\le1/50).
$$
For the unscaled determinant components the difference of
$E|B_{-1}|^2$ is $-1/6$. Equality of equal-time energy at this mode
and twice differentiating at zero give the same $-1/6$ for the
difference of $\operatorname{Re}E[(X^2 Z)_{-1}\bar y_{-1}]$.
Odd terms vanish by flipping the first two real rows. The unscaled
lag difference therefore leads with $\tau^2/12$. Using $|X|\le2\sqrt3$,
$|Z|\le2$, $|y_{-1}|\le1$ bounds its fourth-order remainder by
$4(2\sqrt3)^4\tau^4/24=24\tau^4$. The two scaled arms give coefficient
$p_*(16-1)/12=75/512$ and remainder at most
$24p_*(16+256/16^4)\tau^4$. Only this passive pair contributes on the
low sphere after translation and rotation, proving the inequality.

### The real work vector also separates

Let $\mathcal S$ be all possible rotated frequencies $\pm k_{-2}$
and write $w_k=\operatorname{Re}(\bar u_k\cdot N_k)$ for the actual
uncut Euler flow. Then for $0<|\tau|\le1/50$,
$$
 \Delta E\left[\frac12\sum_{k\in\mathcal S}w_k^2\right]>\frac12\tau^2 .
$$
Only one such pair is possible on any distinguishing sample.
For the unscaled components let $W_*(\tau)$ be the $+1$ minus $-1$
difference in $E w_{k_{-2}}^2$. Under either arm the work is multiplied
by $16$ and the clock by the active scaling. The desired contrast is
$30[W_*(\tau)-W_*(\tau/16)]$.

For the first coefficients put
$A=(XZ)_{-2}$, $C=(X^2Z)_{-2}$, $D=(X^3Z)_{-2}$.
Since $y_{-2}(0)=0$, expansion of $-\tfrac12\partial_\tau |y_{-2}|^2$
and squaring give these coefficients at orders two and four of the squared work.
$$
 |A|^4,\qquad
 \tfrac94(\operatorname{Im}(A\bar C))^2+
       |A|^2\left(|C|^2-\tfrac43\operatorname{Re}(A\bar D)\right).
$$
Odd expectations vanish by flipping both active rows.
For an explicit calculation rule take independent uniform unit
quaternions $a,b$ and use $v\mapsto avb$ on $\mathbb R^4$, followed
by multiplying the first coordinate by $\sigma$. This gives the
required law. Indeed the rotations by two-sided multiplication
are transitive on the sphere, and the stabilizer of $1$ supplies
every rotation of the three imaginary axes by conjugating by
$\cos(\theta/2)+u\sin(\theta/2)$ about any unit imaginary $u$.
Uniform sphere measure on both factors is invariant under quaternion
translations, giving Haar measure. Expand the two expressions with
this formula for $O$. Odd powers in any real coordinate integrate
to zero. Even powers $2m_i$ on each sphere contribute
$\prod_i(2m_i-1)!!/\prod_{j=0}^{\sum m_i-1}(4+2j)$, by standard
Gaussian radial decomposition. The checker gives the following rows.

| Determinant | Order 2 | Order 4 |
| --- | ---: | ---: |
| $-1$ | $23/450$ | $-2099/17280$ |
| $+1$ | $11/150$ | $-457/2160$ |
| Difference | $1/45$ | $-173/1920$ |

To bound order $j\ge6$, use $w=\operatorname{Re}(\bar y i(X Z_\tau)_{-2})$
on this mode. Squaring gives four exponential factors, two with
an extra $X$. Each of the four Fourier coefficients contains at
least one $X$ in every nonzero term because the passive mode is
initially absent. Bounding each coefficient by its spatial norm
gives the product bound $H^{j-2}\|XZ\|_2^4$. Here the norm refers
to just one carrier, so $\|Z\|_2=1$ and $E\|XZ\|_2^2=7/6$ by the
table. The difference of the two expectations at order $j$ is
therefore bounded by $(7/3)12^{j/2}4^j/j!$. For even $j\ge6$ the
successive ratios after including $h^j$ are at most
$192h^2/56<1/500$. The total tail after dividing by $\tau^2$ is
below $1/250$, also after multiplying coefficients by $1-16^{-j}$.
Thus the lower bound follows from
$$
 30\left[\frac{1-16^{-2}}{45}-\frac{173}{1920\cdot50^2}
                                      -\frac1{250}\right]>\frac12 .
$$
This difference in distribution coexists with equal expected real
work at every frequency.

## 7. Expected maximum over the time window

Use the same velocity ensembles, both targets,
both inputs and the same fixed circuits. Set $h=1/50$. The conclusions
at the two displayed tolerance intervals remain true for the stronger
accuracy requirement

$$
 \frac{E\sup_{|\tau|\le h}\|\widehat Y_\tau-Y_\tau\|^2}
      {E\sup_{|\tau|\le h}\|Y_\tau\|^2}\le\epsilon .
$$

The suprema concern one sampled trajectory at a time. One can use outer
expectations for general rules, or assume measurability. The upper
algorithm is still a snapshot circuit. The lower bound still allows
time-dependent snapshot rules. A two-snapshot rule is outside this
class. This criterion is also different from a relative guarantee on
every sample.

### Denominator and lower bound

For the full target norm on every branch the linear term in the
squared-norm expansion vanishes samplewise. Indeed the full unprojected
norm is constant and its initial vector is retained. The alternative
target has the same first derivative at zero. The Taylor estimates
therefore bound the expected supremum of the squared norm between
$T+B+e_*-2Sh^2$ and $T+B+e_*+2Sh^2$, with the same constants as (1).
For the hard law the supremum of the squared error dominates the
error at zero, so (2) still suffices as written. The $O(K^3)$ upper
algorithm also works uniformly by the per-sample Taylor remainder.

### The upper estimate

For each arm write $D=\|X^2 Z\|$ including both conjugate waves and
$H=\|X\|_\infty\le2\sqrt3$ for the actual scaled multiplier. The
samplewise inequalities sharpen to
$$
 \|Y_\tau-Y_0-\tau V_1\|\le h^2 HD/2,\qquad
 \|Y_\tau-Y_0\|\le h(1+hH/2)D .
$$
Indeed the exponential acting on $Z$ already has second-order
remainder at most $h^2D/2$ before the final projection and
multiplication. Here $V_1=P_K X^2 Z$.

For the **unscaled** Haar coordinates, put $A=(XZ)_{-1}$ and
$C=(X^2Z)_{-1}$. Quaternion integration, by precisely the same rule
as the squared-work calculation, gives
$$
 E_-\operatorname{Im}(A\bar C)^2=647/7200,\quad
 E_+\operatorname{Im}(A\bar C)^2=79/3600,\quad
 E_\pm\sum_r |(X^2Z)_r|^2=7/2.
$$
The last norm is on one carrier, and the common $E\sum_r|(XZ)_r|^2$
is $7/6$ by the original fourth-moment table. Thus with both scaled
arms, including both Fourier signs and probabilities,
$E_{\rm arms}D^2\le3T$. The absolute linear coefficient in the squared
high-output norm equals that in the low-output norm, since the full
norm has zero linear derivative. The low pair contributes the absolute
coefficient $4|\operatorname{Im}(A\bar C)|$ before scaling. A scaling
$(a'x,b'y)$ multiplies this coefficient by $(a')^3(b')^2$.
By Cauchy–Schwarz, the unconditional expected absolute coefficient
for the easy arms together is at most
$$
 4p_*\left(16\sqrt{647/7200}+\sqrt{79/3600}/16\right)<23/10.
$$

The second-order cross term on the high complement is at most
$h^2 E_{\rm arms}H\|Y_0\|D\le6Th^2$. Its squared first difference
contributes at most $3(1+7/200)^2Th^2$. On the low pair the omitted
positive shifts are bounded by Cauchy–Schwarz using
$|x_1|^2+|x_2|^2\le2$ by row unitarity. Their squared contribution,
including conjugate waves, is at most $2Th^2$ from the input
difference estimate. All these bounds are for the supremum before
taking expectation. Since $6+3(1+7/200)^2+2<12$, formula (3)
can be replaced by
$$
 E\sup_{|\tau|\le h}\|\widehat Y_\tau-Y_\tau\|^2
 \le L+e_*+(23/10)h+(12T+B/4+3/32)h^2.
$$
The contributions from the common cases were already bounded
samplewise. At $e_*=1/32$, using the smaller denominator from (1),
the ratio is below $0.795$ when $B=0$ and below $0.00958$ when
$B=384$. Smaller $e_*$ improves both bounds.

## Verification and scope

Run `python3 -B checks/verify_haar_gap.py`. The checker recomputes
the fourth moments in two independent ways, expands the squared work
with exact polynomial arithmetic, and verifies the quantitative margins.
The all-site reflection and the all-time equalities are mathematical
proofs for all displacements and times. The optional accuracy
setting deliberately places a large readable part in the target.
This construction does not prove a Navier–Stokes invariant measure,
a mechanism for observed turbulence, or an identity of the matrix
and Kolmogorov exponents.
