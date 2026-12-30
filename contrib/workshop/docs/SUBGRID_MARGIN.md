# How large must the unresolved correction be?

A gap between the cost of the two filtered targets requires a nonzero
subgrid correction. A **fixed margin** in accuracy gives a quantitative
requirement. A second calculation measures the actual hidden kinetic
energy in a periodic Haar construction. The two statements have
different hypotheses.

## 1. A sharp comparison for arbitrary prediction widths

Take real square-integrable random targets $Y,Z$ with a common observed
input and the same class of width-$d$ predictors. Use the Hilbert norm
$\|Y\|^2=E\|Y\|_{\rm space}^2$. Assume the class contains zero and is a
union of real linear subspaces. This includes affine maps plus scalar
features in $d$ fixed output directions, and circuits of at most $d$
binary products with free affine output operations. It suffices that
every scalar multiple of an admissible prediction is admissible.

For nonzero $Y,Z$, let $a,b$ be their best relative RMS errors at
width $d$, i.e. the infima of their normalized distances to the class.
Put $u=\|Y\|,v=\|Z\|$. Then
$$
 |\arcsin a-\arcsin b|\le
 \arccos \frac{|\langle Y,Z\rangle|}{uv},
 \qquad
 \|Y-Z\|^2\ge
 (u-v)^2+4uv\sin^2\left(\frac{\arcsin a-\arcsin b}{2}\right).
 \tag{1}
$$
Indeed for any nonzero admissible ray the best relative RMS error
on its real span is the sine of its acute angle with the target.
Take the infimum of angles. The distance to a set of directions is
1-Lipschitz for the projective angular metric by the triangle
inequality on the unit sphere, minimizing over both signs. If the
class contains only zero the first difference vanishes. The second
bound follows by expanding the square. Equality is possible for a
single admissible line and two targets in its plane on the same side
at angles $\arcsin a,\arcsin b$. No assumption about the global
existence of a best circuit is needed.

For example, if one target is readable at relative squared error
$\epsilon_-$ and another is impossible at $\epsilon_+>\epsilon_-$,
insert $a=\sqrt{\epsilon_-}, b=\sqrt{\epsilon_+}$ on the right
after ordering the targets. The required minimum normalized correction
has the explicit form
$$
 \frac{\|Y-Z\|^2-(u-v)^2}{uv}\ \ge\
 2(1-\sqrt{\epsilon_-\epsilon_+}
     -\sqrt{(1-\epsilon_-)(1-\epsilon_+)}) .
$$
A strict failure at a threshold does not by itself force strict
improvement of this weak inequality. Width counts at just **one**
common threshold supply no positive uniform margin. As an abstract
control, take independent unit-variance signs recoverable at zero
affine correlation from the observed input, e.g. its disjoint pair
products. Scale one coordinate to power $1-\epsilon\pm\gamma$ and
spread the remaining $\epsilon\mp\gamma$ over $M$ orthogonal axes.
For $\gamma\downarrow0$ the targets become close, yet at squared
tolerance $\epsilon$ one needs one direction on one side and
$1+\lceil M\gamma/(\epsilon+\gamma)\rceil$ on the other, for all
large $M$. The latter can be arbitrarily large, even linear in $M$
for any fixed $\gamma>0$.

## 2. A forced subgrid-stress second moment

Use the normalized $2\pi$ torus, rectangular cutoff $P=P_K$ with
$K\ge1$, Leray projector $\mathbb P$, and $L=PU$.
For smooth divergence-free $U$ set $Y=PN(U)$ and $Z=PN(L)$ where
$N$ is positive projected convection. Put
$$
 \Sigma=P(U\otimes U-L\otimes L),\qquad
 Y-Z=\mathbb P\operatorname{div}\Sigma .
$$
Here $\Sigma$ is the retained part of the subgrid stress. The
conventional stress $P(U\otimes U)-L\otimes L$ has exactly this
projection. Assume finite second moments of the stress and responses.

On each nonzero mode choose an orthonormal basis with first direction
along $k$. Only the two off-diagonal entries in its first column
contribute to the projected divergence. Symmetry duplicates both
entries in the first row. Thus
$$
 E\|\Sigma\|_{L^2_x,F}^2\ge
 \sum_{0<|k|_\infty\le K}\frac{2}{|k|^2}\,
    E|(Y-Z)_k|^2
 \ge \frac{2}{3K^2}\|Y-Z\|^2.                         \tag{2}
$$
This is also a lower bound on the trace of the **centered** stress
covariance for homogeneous laws, since only nonzero modes were used.
For arbitrary laws replace the right side by centered response power
to infer a centered statement. The first bound is sharp for general
symmetric tensor fields by setting all unused entries to zero. No
attainability by a velocity stress is required. Inserting (1) gives
a bound from the two accuracy margins and target powers alone.

Let $H=U-L$. With joint norms over probability and normalized
space, set $\ell=\|L\|_4$, $h=\|H\|_4$. Projection is contractive
in $L^2$, and the three cross terms give
$$
 2\ell h+h^2\ \ge\ \|\Sigma\|_2,\qquad
 h\ge\sqrt{\ell^2+\sqrt{2/3}\|Y-Z\|/K}-\ell .
$$
A deterministic bound $|U|+|L|\le A$ instead implies
$\|H\|_2\ge\sqrt{2/3}\|Y-Z\|/(KA)$. Uniform control of the
amplitude or fourth moment is important. An arbitrarily rare large
burst can keep a quadratic response fixed in RMS while its expected
kinetic energy tends to zero. Multiplying both the velocity and its
projection by an independent multiplier equal to $p^{-1/4}$ with
probability $p$ and zero otherwise keeps response second moments
and multiplies velocity second moments by $\sqrt p$. For centered
examples with zero affine gain and both targets determined by $L$,
the width error curve is unchanged if both targets on $L=0$ vanish.
Indeed the nonzero rescaling is known, both targets remain functions
of the input, affine correlations stay zero and the target covariances
are unchanged.

There is a stronger **kinetic** bound when there is a spectral gap.
In each realization let $K_0\le K$ bound the support of $L$ in the
maximum norm. For every nonzero $k$ with $|k|_\infty\le K-K_0$ the
mixed terms $L\otimes H,H\otimes L$ vanish at $k$. Write $e_k=k/|k|$.
Then
$$
 \frac{|(Y-Z)_k|}{|k|}
 \le\int |\mathbb P_k H(x)|\,|e_k\cdot H(x)|\,dx
 \le \tfrac12\|H\|_{L^2_x}^2.                                   \tag{3}
$$
Here $\mathbb P_k$ is the transverse projector. The second inequality
uses the orthogonal splitting of $H(x)$. One may take the supremum of
the left side over all eligible $k$ **before** taking expectations.
This argument uses neither fourth moments nor a pointwise velocity
bound. It requires the first absolute moment of the response at the
chosen frequencies rather than only an RMS comparison.

## 3. Exact cancellation and a large correction in the examples

On the distinguishing shear of [Stationary shear](STATIONARY_SHEAR.md)
the observed active data $x_s$ and passive data $y_r$ have the
joint invariance
$$
 x_s\mapsto e^{is\theta} x_s,\qquad
 y_r\mapsto e^{ir\theta}y_r .
$$
This is independent of the extra translation applied to the marker.
It also holds in the [Haar model](HAAR_GAP.md). With
$W=COC^*$ and $\beta=(0,1,-1,2)$ multiply $W_{ij}$ by
$e^{i(\alpha_i-\beta_j)\theta}$ for $\alpha=(0,1,1,0)$.
Both label pairs of $\alpha$ and of $\beta$ sum to one. Subtracting
$1/2$ from all labels realizes this transformation by real row and
column rotations in the $C$ basis, preserving determinant sign.
The shifts of $x,y$ then follow directly.

Suppose the stationary plateau speed is $c=\gamma\operatorname{Im}x_1$
for any real $\gamma$, with active and passive amplitudes scaled
consistently. At frequency $k_r$ the two coefficients, with common
phases and constants stripped off, are $cy_r$ and
$B_r=\sum_{s+v=r}x_sy_v$. The product $y_r\bar B_r$ has weight zero
under the preceding action and $E_\theta c=0$. Hence
$E[cy_r\bar B_r]=0$, even before averaging orientations. Homogeneity
kills all mixed-frequency terms. The common moving branch of
STATIONARY_SHEAR has disjoint response supports. Consequently
$$
 E[Y\otimes Z]=0,\qquad \operatorname{Cov}(Y-Z)
   =\operatorname{Cov}(Y)+\operatorname{Cov}(Z).
$$
Here the outer product is on the real output Hilbert space. In that
Gaussian construction $\|Y-Z\|^2=850 n^{2/3}$, exceeding either
target power. Equation (2) forces an expected stress power at least
$1700 n^{2/3}/(3K^2)$. In fact the common $Y$ carrier alone has power
$148n^{2/3}$ at length $2n$, forcing at least $74n^{-4/3}$ by the
sharper first inequality. This uses the response structure directly.

For a Haar arm with $c=\sqrt2\operatorname{Im}x_1$, the same
checker as the fourth-moment calculation gives
$$
 12 E_-[c^2 |y_r|^2]=(1,2,1,2),\qquad
 12 E_+[c^2 |y_r|^2]=(2,1,2,1)
$$
in order $r=-1,0,1,2$. Thus the squared response powers before
amplitude scaling are $1,7/3$ and their difference power is $10/3$,
in units $n^{2/3}$. For arbitrary $\gamma,\lambda,\mu$ with active
amplitude $\lambda$ and passive amplitude $\mu$, multiply the first
power by $(\gamma^2/2)(\lambda\mu)^2$ and the second by $(\lambda\mu)^2$.
The calibration branch of [Stationary filter](STATIONARY_FILTER.md)
also has disjoint response supports. Using the probabilities in that
note, the powers of $Y-Z$ in units $n^{2/3}$ are $85/192$ without
calibration and $6901/192$ with calibration. The shared axial pair
$k_{-1}=ne$ and its rotations give a stronger stress bound than a
cube-wide estimate. Their total correction powers in these units
are $346/4608$ for the $+$ law and $436/4608$ for the $-$ law.
Therefore (2) forces retained stress power at least
$(173/1152)n^{-4/3}$ and $(109/576)n^{-4/3}$, respectively.
Calibration adds another $5n^{-4/3}$ to these lower bounds from
the common $Y$ power at length $2n$.

Equation (3) also forces **some hidden velocity energy for every
lift giving these same paired targets**. On a distinguishing sample
$K_0\le136n$, so $k=ne$ in the chosen orientation is eligible. Write
$F=c y_{-1}-B_{-1}$ before the arm factors. In determinant order
$(-,+)$ the exact moments are
$$
 E|F|^2=(13/36,\,5/18),\qquad E|F|^4=(167/600,\,43/150).
$$
For the fourth moments expand $|\sqrt2 A-B|^4$ with
$A=(\operatorname{Im}x_1)y_{-1}$ and $B=B_{-1}$. Odd powers of
$\operatorname{Im}x_1$ integrate to zero by the angular action.
The terms left are $4|A|^4+|B|^4+4|A|^2|B|^2+
8(\operatorname{Re}(A\bar B))^2$. The checker integrates this
polynomial on two unit quaternion spheres using exact moments.
Hölder gives $E|F|\ge(E|F|^2)^{3/2}/\sqrt{E|F|^4}$, exceeding
$0.411$ and $0.273$ respectively.

In units $n^{-2/3}$, (3) forces expected squared velocity outside
the cube of more than $2\lambda\mu$ times these numbers on each
arm. In the first arm this is over $0.822$ or $0.546$. In the second
the bound is divided by four for its corresponding determinant sign.
The calibration branch has $K_0\le120n$, $k=2ne$, a response
difference of modulus $\sqrt{20}\,n^{1/3}$ there and hence at least
$\sqrt{20}$ in these units before its branch weight. These bounds
use the law of $(L,Y,Z)$, not the particular lift in Section 4.
Equality of two increment laws or of the separate target powers
alone would not justify these particular numbers.

## 4. Hidden velocity energy of periodically interleaved profiles

This section concerns the distinguishing Haar samples only, with one
passive-direction marker of unit modulus at $p$, before any dilution
by common samples. Count squared velocity norms in units $n^{-2/3}$.
Kinetic energies are half these numbers. The field is
$$
 a\lambda X(\xi)+b[e^{i\xi}+\mu e^{i\eta}V(\xi)+\text{conjugates}],
 \quad \xi=p\cdot x,\quad\eta=(p+ne)\cdot x,
$$
with the geometry and independent phases of the stationary shear.
Here $p=(42n+3i,24n+3j,9n+3l)$ for independent uniform integers
$0\le i,j,l<n$, $e=e_1$, $a=(e-p(p\cdot e)/|p|^2)/|e-p(p\cdot e)/|p|^2|^2$
and $b=(p\times e)/|p\times e|$.
Here $y_r$ on the passive line corresponds to frequency $(r+1)p+ne$.
The observed active polynomial $X_0$ has coefficients $x_s$ and the
observed passive polynomial $V_0$ has coefficients $y_r$ as above.
Use $c=\gamma\operatorname{Im}x_1$. Form $X=c+\sum_{i=0,1}m_i(L\xi)D_i$
where $D_i$ is the part of $X_0-c$ linear in real row $i$ of $O$.
Use a separate periodic mask $m_2(L\xi)$ on $V_0$, disjoint from both
active masks. The three real masks have mean one with disjoint supports.
Take integer $L\ge13$ to move every noncentral copy out of the observed
cube. We reuse $L$ here only for the mask frequency.

**One passive mask suffices.** In the Haar construction the profile
$V_0=\sum_j W_{2j} e^{i(1-\beta_j)\xi}$ is a real-column test up to
one common phase. In fact the coefficients of $(O_{2j}+iO_{3j})$
in $V_0$ are
$$
 e^{i\xi/2}(\cos(\xi/2),\sin(\xi/2),
               \cos(3\xi/2),\sin(3\xi/2))
$$
in the $C_2$ convention. Thus taking the real part after any common
complex scalar gives a rank-one real matrix on the last two rows.
At any full-field site the active offset is supported on just one
row, or the passive profile on one real rank-one matrix. This
preserves the three-site reflection proof while using a single
passive interval. The same assertion holds for any scalar real mask
on this entire passive profile.

Assume masks do not depend on the geometric block, the arm, or $O$.
Let $P_i$ be their support fractions and $J_i=\int |m_i|^2$.
Use a Haar draw conditional on the chosen sign and scales. For fixed geometry write
$$
 d=\left(\frac34+\frac{\gamma^2}8\right)|a|^2 E\lambda^2,
 \qquad v=2 E\mu^2,\quad r=\tfrac32 |a|^2 E\lambda^2+v+2.
$$
If geometry is averaged with common masks and independent scales,
replace $|a|^2$ by its mean. Then $r$ is the observed squared velocity
and the mean **unresolved** squared velocity is exactly
$$
 q=d(J_0+J_1-2)+v(J_2-1).                                      \tag{4}
$$
Indeed the constant and two nonzero harmonics in each active row have
mean squared norm $\gamma^2/8+3/4$ by isotropy. Distinct rows are
uncorrelated, independent of how the mask phases are placed.
Likewise $\sum |y_r|^2=1$. Parseval separates all harmonic copies.
If the passive profile is instead split into $k$ equal-energy
groups of real columns on separate masks, replace the last summand
by $\sum_{j=1}^k(v/k)(J_{j+1}-1)$. The different columns are
uncorrelated in expectation by Haar second moments. For the four
real columns the energies are equal by the half-angle formula.

Since $J_i\ge1/P_i$ and $\sum P_i\le1$, Cauchy–Schwarz gives
$$
 \inf q=(2\sqrt d+\sqrt v)^2-2d-v=2d+4\sqrt{dv}.               \tag{5}
$$
The infimum in the split version is
$(2\sqrt d+\sqrt{kv})^2-2d-v$. These constants are sharp for the
fixed mask constructions. Allocate intervals in proportion to square
roots of the weights, shrink them slightly to leave gaps, smooth
their indicators inside those intervals and normalize. The limiting
squared norms are exactly reciprocal interval fractions. The formulas
also apply block by block if the allocation may depend on geometry.
If masks may depend on the arm, minimize at each fixed arm first,
then average. No conclusion about arbitrary velocity lifts follows
from (5).

For [Stationary filter](STATIONARY_FILTER.md) take $\gamma=\sqrt2$
and equally probable arms $(\lambda,\mu)=(1,1),(1/16,4)$ conditional
on distinguishing samples. Then $E\lambda^2=257/512$, $v=17$,
$d=|a|^2 E\lambda^2$, $r=19+3d/2$ and $3\le |a|^2\le5$. The
three masks there use intervals of normalized length $1/4$ and
a smoothing kernel supported in an interval of length $1/100$.
Let $S,T$ be independent samples from that kernel, in circle
coordinates of period one, lifted to the same short interval.
Integrating the overlap length of the two translates gives
$$
 J_i=16(1/4-E|S-T|),\qquad 98/25\le J_i\le4 .
$$
Indeed if $F$ is the distribution function on that interval then
$E|S-T|=2\int F(u)(1-F(u))\,du\le1/200$ by integrating the
probability that $u$ separates the two samples. Consequently
$$
 \tfrac{73}{25}(2d+17)\le q\le3(2d+17),\qquad
 2.74\,r<q<2.91\,r .
$$
Check the last comparison at the two endpoints of the range of $d$.
If one splits the passive columns onto four separate masks,
the six-mask optimum is already over $4r$. With one passive mask
the optimum is over $r$ for every block, since
$q-r\ge d/2+4\sqrt{17d}-19>0$ at $d\ge3\cdot257/512$.
Conversely equal thirds give $q$ arbitrarily close to $4d+34$.
Small absolute tails as $n\to\infty$ do not mean a small hidden
fraction in these examples.

The calibration branch contributes its own unresolved squared
power in units $n^{-2/3}$, including its $1/4$ probability, of
$$
 \frac14\left[\frac{71}{4}(J_0-1)+2(J_1-1)\right]
$$
since $4D^2+c^2=71$ and $|a|^2=1/4$ there. The distinguishing
branches together have weight $1/4$, while the steady completion
has no unresolved modes. Thus for the three specific masks
$$
 n^{2/3} E\|U-L\|_2^2 \in
 \begin{cases}
 (14.6,16.6)&\text{without calibration},\\
 (29,31.4)&\text{with calibration}.
 \end{cases}
$$
The whole mixture has measured squared velocity
$512\sum_{s=1,2,4,\ldots,128n}s^{-2/3}$ from the dyadic prescription,
bounded above and below by positive constants independent of $n$.
The hidden fraction of the entire mixture therefore tends to zero
even while the relative prediction costs reverse.

## 5. A stronger mask obstruction

The two active masks might be replaced by any matrix of real
profiles which is rank at most one pointwise. Here is an extension
for **interleaved masks**, constrained to have the prescribed mean
profile at each slow phase. Let $D(\xi)$ be the $2\times4$ coefficient
matrix on the first two real rows of $O$ for $X_0(\xi)-c$. Let
$G(\xi,t)$ have rank at most one for every $\xi,t$ and satisfy
$\int G(\xi,t)\,dt=D(\xi)$ on the fast phase. Suppose the fast passive
mask uses a fixed set of measure $\beta$ disjoint from all active
masks, with mean one on the passive profile. The active mask is
supported on the complementary set of measure $\le1-\beta$.
Take the product-measure norm on the slow and fast phases. It equals
the physical norm when harmonic supports separate exactly as in (4).
Without this condition the following bound addresses that product
norm only.

For every slow phase, by convexity of nuclear norm and equality of
nuclear and Frobenius norms on rank-one matrices,
$$
 \int \|G(\xi,t)\|_F^2 dt\ge \frac{\|D(\xi)\|_*^2}{1-\beta}.
$$
For $\gamma=\sqrt2$, writing $x=\cos\xi$, $y=\sin\xi$ and
$z=\sqrt2\,y$, the matrix is
$$
 D(\xi)=
 \begin{pmatrix}
 x&y+\gamma/2&x+\cos(2\xi)&y+\sin(2\xi)+\gamma/2\\
 y+\gamma/2&-x&-y+\sin(2\xi)-\gamma/2&x-\cos(2\xi)
 \end{pmatrix}.
$$
Its mean squared Frobenius norm is 8. Its squared nuclear norm is
$$
 8+4z+\sqrt{(6+4z)^2+4}.
$$
This follows by taking trace and determinant of $DD^\top$.
The square root is the Euclidean norm of $(6+4z,2)$, hence convex.
Jensen gives a mean squared nuclear norm at least
$8+\sqrt{40}>14.3$.

Put $w=|a|^2 E\lambda^2/4$ and use the same arms and common masks as
in the example above. Optimizing over $\beta$ gives
$$
 q\ge (\sqrt{14.3 w}+\sqrt v)^2-8w-v > r .
$$
For the last comparison square
$2\sqrt{14.3 w\cdot17}>19-0.3 w$ at the smallest
$w=3\cdot257/2048$. The left side is increasing and the right
decreasing. Thus merely rotating the one-row decomposition cannot
make this interleaved construction mostly resolved. This is a
restricted lower bound on a family of lifts.

## 6. A certificate without any fast variable

Here is an extension requiring **no interleaving assumption**.
Replace the active correction by any real $2\times4$ matrix of
profiles $G(\xi)$ acting linearly on the top rows of $O$. It must
have rank at most one pointwise, and its low Fourier projection
must equal $D(\xi)$ on every retained harmonic, in particular
$-5,\ldots,5$ in every geometric block. Its support must be disjoint
from that of the passive amplitudes, whose stated low projection is
also held fixed. In this convention the active profile before
scaling is $c+\langle G,O_{\rm top}\rangle$, and write $V$ for
the passive profile before scaling. Retain the same geometry and
arms as in Section 5, including $\gamma=\sqrt2$. Allow deterministic
profiles depending on the geometric block but use the same profiles
on the two arms after removing the amplitude factors.

Put $C_*=65/64$, $A_*=3.724$. For every block
$$
 q\ \ge\ \frac{(A_*\sqrt w+\sqrt v)^2}{C_*}-8w-v
 \ >\ 0.96\,r .
$$
Averaging the standard geometry improves this to $E q>1.02\,E r$.
Thus the hidden RMS velocity exceeds the measured RMS on the
distinguishing samples even with this greater profile flexibility.
The result requires the rank and support restrictions. It is not
a necessity for arbitrary Euler lifts.

**Weighted certificate.** Put $M=DD^\top$, $z=\sqrt2\sin\xi$,
$R=M-(4+2z)I$, $h=1+z/8$. The trace and determinant above give
$R^2=(6+4z)I$. Define
$$
 f(z)=\frac{298-55z+5z^2+7z^3}{500},\qquad
 g(z)=\frac{-42+30z-10z^2}{500},\qquad
 T(\xi)=(f(z)I+g(z)R)D(\xi).
$$
The degree of $T$ is at most five. In particular $RD$ has degree
at most three because the fourth harmonic vanishes. Its coefficient
is the product of the two second-harmonic matrices
$$
 R_2=\frac{\gamma}{2}
 \begin{pmatrix}-i&-1\\-1&i\end{pmatrix},\qquad
 D_2=\frac12\begin{pmatrix}0&0&1&-i\\0&0&-i&-1\end{pmatrix},
 \quad R_2D_2=0.
$$
Likewise the negative fourth harmonic vanishes by conjugation.

The operator norm of $T$ is at most $h$. For either eigenvalue
$s=\pm\sqrt{6+4z}$ of $R$, the corresponding eigenvalue of $M$
is $(s^2+2s+2)/2$. Squaring the desired inequality reduces it to
$$
 15625(8+z)^2-2(s^2+2s+2)
 [298-55z+5z^2+7z^3+s(-42+30z-10z^2)]^2\ge0,\quad
 z=(s^2-6)/4 .
$$
This degree-14 univariate polynomial is positive on the two intervals
$\pm[2-17/12,2+17/12]$, containing both ranges since
$2-\sqrt2\le|s|\le2+\sqrt2$. An exact rational certificate is
obtained by dividing each interval into eight equal subintervals
and checking that all 240 degree-14 Bernstein coefficients exceed
526. On $[a,b]$ the $j$th coefficient of $s^i$ used for this
calculation is
$\sum_{k\le\min(i,j)}{i\choose k}a^{i-k}(b-a)^k
{j\choose k}/{14\choose k}$, by the binomial identity.
The Bernstein basis is nonnegative and sums to one.

Pointwise rank one, duality and exact low projection give
$$
 \int h\|G\|_F\ge \int\langle T,G\rangle
   =\int\langle T,D\rangle
   =\int[(8+4z)f(z)+(12+8z)g(z)]=3.724 .
$$
The last identity uses $E z^2=1,\ E z^4=3/2$ and zero odd moments.
Let $F$ be the support of $G$, $b_0=\int_F h^2$, so
$\int_{F^c}h^2=C_*-b_0$. Cauchy–Schwarz bounds the scaled active
correction power from below by $w A_*^2/b_0$. The passive test
$h V_0$ is entirely retained, since the positive line indices
$0,\ldots,3$ extend only to $-1,\ldots,4$. The Haar second moments
give $E|V_0|^2=1$ at each point. Hence
$$
 1=E\int h|V_0|^2=E\int_{F^c} h\overline{V_0}V
   \le (C_*-b_0)^{1/2}(E\int|V|^2)^{1/2}.
$$
Its scaled power is therefore at least $v/(C_*-b_0)$. Optimize
the sum and subtract the known low powers $8w+v$. Subtracting
$8w$ counts the low part of the correction *before* adding back
the constant $c$, which changes no high modes.

For the numerical comparisons write $\kappa=257/2048$ so
$w=\kappa |a|^2$ and $r=19+6w$. For any $\delta>0$ we need
$$
 2 A_*\sqrt{17w}>
 C_*(17+19\delta)-17+[C_*(8+6\delta)-A_*^2]w .
$$
With $\delta=0.96$ square at $w=3\kappa,5\kappa$ and use concavity.
For the averaged statement let $x=1/n$. Jensen and independence give
$$
 E|a|
 \ge\sqrt{1+\frac{(43.5-1.5x)^2}{762-108x+3x^2}}
 \ge \sqrt{3539/1016}.
$$
Indeed $\sqrt{1+t^2}$ is convex and increasing for $t\ge0$,
$t=p_1/\sqrt{p_2^2+p_3^2}$, and $u^{-1/2}$ is convex for $u>0$.
The denominator displayed is $E[(p_2/n)^2+(p_3/n)^2]$. Take
$\delta=1.02$. Before squaring, bound $E\sqrt w$ on the left
by $\sqrt{(3539/1016)\kappa}$ from below and $Ew$ on the right
by $5\kappa$ from above. The checker verifies the strict sign.

## Reproduction

Run `python3 -B checks/verify_subgrid_margin.py` alongside
`checks/verify_haar_gap.py`. The checker independently verifies the
modal cross moments, the half-angle factors, the two-row singular
value calculation, the numerical margin comparisons and the rank-one
dual certificate. The general Hilbert-space
and measure arguments are mathematical proofs.
