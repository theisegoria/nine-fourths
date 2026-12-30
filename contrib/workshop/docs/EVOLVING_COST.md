# Cost separation for evolving Euler ensembles

A new Fourier mode can reveal the nonlinear update through a linear
measurement of the current velocity. This can destroy a lower bound
that holds at the initial time. We give both an example of that
failure and a modification in which the separation persists. The
modified proof controls every affine predictor without a bound on
its coefficients.

The construction builds on [the initial laws](CUBIC_GAP.md) and
[the shear dynamics](TIME_INCREMENT.md). All evolutions here solve
the unforced, inviscid, **untruncated** Euler equations exactly on
the periodic cube of side $2\pi$. The initial conditions are finite
trigonometric polynomials and their shear solutions are smooth for
all real time. No invariant measure is assumed.

## Theorem and measurement model

Use normalized spatial measure and the real mean-free solenoidal
Fourier space. Let $n=2^J$, $J\ge0$, $K=256n-1$,
$M=24n^3$, and put $\tau=n^{2/3}t$. Denote by $P_K$ the rectangular
Fourier projection $|k|_\infty\le K$ and by
$N(u)=\mathbb P (u\cdot\nabla)u$ the positive Leray-projected
convection. At time $t$ choose either input $u(t)$ or $P_Ku(t)$,
and either output

$$
P_K N(u(t)),\qquad P_K N(P_Ku(t)).
$$

A predictor of width $d$ has the form

$$
L v+y_0+\sum_{j=1}^d f_j(v)y_j ,
$$

where $v$ is the current input, $L$ is any continuous real linear
map into the finite output space, the real output vectors $y_j$
are fixed across samples, and the scalar features $f_j$ are arbitrary
measurable functions. All linear maps on the finite input space
are continuous. For the full current input use the $L^2$ topology.
Maps and features may depend on the ensemble, $n$, target and time.
They have no sample labels or previous observations. The relative
squared error is $\mathbb E\|\widehat Y-Y\|_2^2/\mathbb E\|Y\|_2^2$.

**Failure for the original pair.** For either original ensemble of
[CUBIC_GAP.md](CUBIC_GAP.md), any fixed $0<|\tau|\le1/20000$ and
all sufficiently large $n$ admit a width-zero predictor at relative
squared error $1/100$. This holds under all four input and output
choices.

**Uniform separation for a modified pair.** There exist two
ensembles with the following properties for every $n$ as above.

* At every time the two laws of the actual Euler fields agree on
  the entire joint distribution of any two vector increments from
  one base point. They agree on all equal-time velocity Fourier covariances,
  all expected
  modal transfers and the whole one-point Eulerian velocity process.
  Two common-base Lagrangian velocity increments agree as processes.
* At zero the entire complex modal-transfer vectors can be coupled to
  agree sample by sample. The input covariance is positive definite
  on the real mean-free solenoidal cube. Each dyadic shell beginning
  at $s$ has expected kinetic energy $8192s^{-2/3}$. The expected
  outward energy flux is the same positive constant at every cut
  $1\le m<43n$. These are initial ensemble properties.
* For **all** $|\tau|\le1/200$ and **all** relative squared error
  tolerances in $[0.0099,0.0101]$, the easy ensemble admits a
  width-24 predictor using at most 48 real products of linear
  probes. The hard ensemble requires
  $d>M/32=3n^3/4$. For small $n$ the two numerical bounds can
  overlap. As $n$ grows the budgets are $O(1)$ and $\Theta(K^3)$.
* At $0<|\tau|\le1/200$ the full modal-transfer law of the actual
  Euler fields **does** differ. A squared-work statistic separates
  the two ensembles by more than $0.19\tau^2$. A single spatial
  displacement and time lag also suffice to distinguish them.

The agreement statements concern separate observations. In particular
they do not assert a joint law of increments and transfers. They refer
to the original uncut fields even when the predictor uses a projected
input. No equality of projected increment laws is needed or claimed.
The additive labels, Fourier normalization and the original rank
comparison are those of [CUBIC_GAP.md](CUBIC_GAP.md).

## 1. Geometry, branches and units

Use scaled variables $U=n^{1/3}u$ and $Y=n^{-1/3}$ times the chosen
output. These changes preserve relative errors and minimum widths.
Write $\|\cdot\|$ for the spatial $L^2$ norm and RMS for its root
mean square over the law.

The following recap specifies the common geometry of the two examples.
Use Fourier waves $e^{\mathrm i k\cdot x}$ with integer $k$. Each coefficient
always comes with its conjugate at the opposite frequency. Randomize
each branch by uniform signed permutations of coordinates acting on both the
spatial and velocity vectors. Use uniform translation when specifying
a branch by its unrandomized coefficients.

**Terminal branch.** With probability $1/4$ choose $i,j,l$ uniformly
and independently in $\{0,\ldots,n-1\}$. Define

$$
\begin{aligned}
c&=e_1,\qquad p=(42n+3i,24n+3j,9n+3l),\qquad q_0=p+nc,\\
a&=\frac{c-p(p\cdot c)/|p|^2}{|c-p(p\cdot c)/|p|^2|^2},
&b&=\frac{p\times c}{|p\times c|}.
\end{aligned}
$$

Here $a\cdot p=b\cdot p=b\cdot q_0=0$, $a\cdot q_0=n$,
$|a|^2\le5$ and $|b|=1$. With $\xi=p\cdot x$, $\upsilon=q_0\cdot x$
the scaled field at zero is

$$
\begin{aligned}
U_0&=a X(\xi)+b\left[e^{\mathrm i\upsilon} Z(\xi)
                  +\overline{e^{\mathrm i\upsilon} Z(\xi)}\right],\\
X(\xi)&=\sum_{s=\pm1,\pm2}x_s e^{\mathrm i s\xi},
\quad x_{-s}=\overline{x_s},\qquad
Z(\xi)=\sum_{r=-1}^2 y_r e^{\mathrm i r\xi}.
\end{aligned}
$$

The six complex coordinates are $x_1,x_2,y_{-1},y_0,y_1,y_2$.
The active shear $X$ is steady. At time $\tau$ replace $Z$ by
$e^{-\mathrm i\tau X}Z$. The positive passive frequency family is
$k_r=(r+1)p+nc$, with distinct opposites since $p,c$ are independent.
Initially the only possible positive output waves have
$-3\le r\le4$, with coefficients $\mathrm i b B_r$,
$B_r=\sum_{s+v=r}x_s y_v$. All lie inside the cube, since
$|k_r|_\infty<226n<K$. The pair
$\pm k_{-1}$ is shared across all choices of $p$.

**Common accuracy branch.** With probability $1/8$ take waves
$n e_2,n e_1$ with scaled coefficients $\alpha e_1,\beta e_3$
respectively, completed by reality. The multiplier on the passive
line is a cosine of amplitude $2\alpha$. Four initial output waves
$\pm n e_2\pm n e_1$ have coefficient magnitude $\alpha\beta$.
The contribution to initial expected squared output is
$\alpha^2\beta^2/2$. In the original pair
$\alpha=\beta=1384^{1/4}$, giving 692.

**Earlier transfer branches.** Use the construction and notation
of [CUBIC_GAP.md](CUBIC_GAP.md). For dyadic $s<n$ the waves are
$P=(-s,2s,0)$, $Q=(s,0,0)$ and $Q+P$. Their unscaled coefficients
are $t_s(1,1/2,0)$, $\mathrm i t_s e_3$ and $t_s e_3$. Write $F$
for the common initial transfer supplied by the terminal branch and

$$
\pi_s=\frac{(s/n)^{1/3}+s^{-1/3}}{32},\qquad
t_s=\left(\frac{F}{2s\pi_s}\right)^{1/3}.
$$

The $P$ wave is the steady active shear. The passive family
$Q+hP$ sees a cosine of amplitude $2s t_s n^{-2/3}\le2$ on the
scaled clock. The sum $D$ of initial expected squared output
contributions of these branches satisfies

$$
D=8(F/2)^{4/3}\sum_{s<n}(s/n)^{2/3}\pi_s^{-1/3}<10^{-7}.
$$

Indeed $F\le2^{-25}$, $32^{1/3}<4$ and
$\sum_{s<n}(s/n)^{5/9}<3$. Their total probability is below $9/32$.

**Steady completion.** Keep probability $1/8$ for a single uniformly
chosen Fourier pair in a dyadic shell chosen with mass proportional
to $1/s$. Give it coefficient magnitude one in unscaled units, with
uniform transverse real polarization and phase. Use the remaining
probability for a parallel shear on a random coordinate axis with
one wave per dyadic shell, adjusting its amplitudes to fill the
energy deficits exactly. Both steady branches have zero output.
The modified law also includes a separate steady branch in Section 4.

### Labels throughout the motion

For $h=r+1\ne0$, the absolute coordinates of $hp+nc$ are strictly
decreasing and nonzero. Their maximum is
$|h|p_1+n\operatorname{sign}h$. Its residue modulo three determines
the sign since $3\nmid n$. For $1\le |h|\le5$, subtracting
$n\operatorname{sign}h$ recovers $|h|p_1$ in one of the disjoint
intervals $[42nd,45nd)$, $1\le d\le5$. Hence the wave pair
recovers $h,p$ and the signed permutation up to simultaneous
negation. At $|h|\ge6$ the maximum is at least $251n$, exceeding
the maximum $226n$ of all eight original output pairs. Thus no
newly generated frequency can coincide with a different original
label. No passive wave can coincide with an active one, whose
maximum is divisible by three. This includes $n=1$.

There are $M=24n^3$ equally weighted unoriented blocks. Their
seven high output pairs are disjoint. The remaining low pairs lie
on the three coordinate axes at length $n$. The high pairs use
one real polarization per pair. The low real subspace uses both
transverse directions and has dimension twelve. Homogeneity makes
distinct unoriented pairs uncorrelated, also after conditioning
on a fixed block and its orientation. In the orthonormal real
sine and cosine basis the two eigenvalues for a scalar mode with
a real polarization equal its expected squared complex coefficient.

### Uniform Taylor estimates

All nonsteady branches are passive shear solutions with constant
pressure. On their positive passive line write $X$ for the real
multiplier on scaled time, $Z$ for the passive initial amplitude
and $H=\|X\|_\infty$. The conjugate line follows by reality. For
either target there is an orthogonal projection $B$, respectively
the identity or the input cube projection, with

$$
Y_\tau=\mathrm i P_K X B e^{-\mathrm i\tau X} Z .
$$

Here notation on one line suppresses the passive polarization and
carrier. The product $XZ$ is retained by $B$ at time zero. Every
active wave remains in the cube. The following bounds include both
signs and use only the exponential Taylor remainder,

$$
\begin{aligned}
\|Y_\tau-Y_0\|&\le|\tau|H\|Y_0\|,\\
\|U_\tau-U_0+\tau Y_0\|&\le\tfrac12\tau^2 H\|Y_0\|,\\
\|Y_\tau-Y_0-\tau V\|&\le\tfrac12\tau^2 H^2\|Y_0\|,
\qquad V=P_K X^2 Z .
\end{aligned}                                                     \tag{1}
$$

The middle estimate also holds for projected inputs. The difference
between the two targets satisfies the last remainder bound by
$(I-P_K)Z=(I-P_K)XZ=0$. The unprojected true output norm is constant
on each sample because $X$ commutes with its exponential.

For later use set $b_j^2=\mathbb E H^{2j}\|Y_0\|^2$ for $j=1,2$
and $B_0=\mathbb E\|Y_0\|^2$. The true output energy lost in the
cube projection is at most $b_1^2\tau^2$. Comparing the alternative
target by its RMS difference gives

$$
|\mathbb E\|Y_\tau\|^2-B_0|
\le (b_1^2+\sqrt{B_0} b_2+b_2^2\tau^2/4)\tau^2 .                \tag{2}
$$

## 2. Why the original pair loses the separation

For the original six-coordinate densities from [CUBIC_GAP.md](CUBIC_GAP.md)
the density ratio to the independent standard complex Gaussian is
at most two. Write $A=|x_1|^2+|x_2|^2$, $C=\sum|y_r|^2$.
Then $H^2\le8A$ and $\|Z\|^2=2C$ including both signs.
Under that Gaussian $\mathbb E A^k=(k+1)!$ and $\mathbb E C=4$.
Consequently the terminal conditional values of $b_1^2,b_2^2$
are at most 6144 and 196608. The common accuracy multiplier
has $H^2<160$. Including branch probabilities gives
$b_1<336$, $b_2<4300$, $B_0=700+D$. Thus (2) is bounded by
$240000\tau^2$ on $|\tau|\le1/20000$.

Let $\mathcal F$ be the union of the six common accuracy output
pairs and all terminal pairs with $r=-3,-2,3,4$, over every
orientation and block. Let $P_{\mathcal F}$ be Fourier projection
onto this set. At time zero no nonsteady branch occupies these
frequencies. The terminal claim follows from the label argument.
Earlier waves with two nonzero coordinates have unequal magnitudes.
The only possible contamination comes from the single-wave branch.
All of $\mathcal F$ has maximum norm at least $n$. That branch has
unconditional probability at most $1/(4n)$ in shells starting at
$n$ and above. Its unscaled squared norm is two. Hence

$$
\mathbb E\|P_{\mathcal F} U_0\|^2\le\tfrac12 n^{-1/3}.
$$

Outside $\mathcal F$ the initial mean-square target energy is at
most $5+D$. Indeed the terminal variances at $r=-1,0,1,2$ sum to
ten before both signs and the branch probability $1/4$.

For $\tau\ne0$ use the linear predictor
$-P_{\mathcal F}U_\tau/\tau$. By (1) and the triangle inequality,

$$
\big(\mathbb E\|Y_\tau+P_{\mathcal F}U_\tau/\tau\|^2\big)^{1/2}
 \le \sqrt{5+D}+504|\tau|+\frac{n^{-1/6}}{\sqrt2|\tau|}.
$$

For example, whenever $0<|\tau|\le1/20000$ and
$n\ge(2\sqrt2/|\tau|)^6$, the last term is at most $1/4$.
The squared error then lies below $0.0099$ times the target energy
for either law. A bound uniform in $n$ at zero cannot be extended to
positive times just by continuity for each $n$.

## 3. A larger perturbation with positive densities

Let $\phi=\pi^{-6}\exp(-\|z\|^2)$ in the six complex coordinates,
and let $\mathcal D$ be the determinant of Wirtinger derivatives
whose entries name the differentiation variables,

$$
\begin{pmatrix}
0&x_{-1}&x_1&x_{-2}\\
x_1&0&x_2&x_{-1}\\
y_1&y_0&y_2&y_{-1}\\
\bar y_0&\bar y_1&\bar y_{-1}&\bar y_2
\end{pmatrix}.
$$

Zeros are zero operators. The determinant is real by expansion.
Put $g=(\mathcal D\phi)/\phi$, $\gamma=1/6$, $D_0=1+18\gamma^2=3/2$,
$q=16$, $\eta=2^{-24}$ and

$$
\begin{aligned}
\psi_\pm&=(1\pm \gamma g)^2\phi/D_0 ,
& S_a(x,y)&=(ax,y/\sqrt a),\\
G&=2\operatorname{Re}(\mathrm i\bar y_{-1} x_{-1} y_0),\\
\mu_\pm&=\tfrac{1-\eta}2
   [\psi_\pm+(S_{1/q})_*\psi_\mp]+\eta(1+\tanh G)\phi .
\end{aligned}                                                     \tag{3}
$$

The moment table below proves normalization. The odd bias
$\tanh G$ integrates to zero. Both densities are nonnegative
by construction. Use $\mu_-$ on the easy terminal branch and
$\mu_+$ on the hard one. Their signed difference is

$$
\mu_+-\mu_-=
\frac{2\gamma(1-\eta)}{D_0}
[\mathcal D\phi-(S_{1/q})_* \mathcal D\phi] .                     \tag{4}
$$

### A finite Gaussian moment calculation

Put $J_0=\sum_{r=-3}^4 |B_r|^2$. All expectations in the table
are under $\phi$.

| $f$ | $\mathbb E f$ | $\mathbb E fg$ | $\mathbb E fg^2$ |
|---|---:|---:|---:|
| $1$ | 1 | 0 | 18 |
| $A$ | 2 | 0 | 72 |
| $C$ | 4 | 0 | 108 |
| $J_0$ | 16 | 0 | 752 |
| $A J_0$ | 48 | 0 | 3776 |
| $A^2 J_0$ | 192 | 0 | 22816 |

| $r$ | −3 | −2 | −1 | 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $\mathbb E\lvert B_r\rvert^2$ | 1 | 2 | 2 | 3 | 3 | 2 | 2 | 1 |
| $\mathbb E\lvert B_r\rvert^2 g$ | 0 | 0 | −2 | 0 | 0 | 2 | 0 | 0 |
| $\mathbb E\lvert B_r\rvert^2 g^2$ | 36 | 106 | 112 | 122 | 122 | 112 | 106 | 36 |

For completeness each of the fourteen surviving permutations
selects $x_a,x_d,y_v,\bar y_w$ with $a+d+v=w$. Its contribution
to $g$ before permutation sign is

$$
x_{-a}x_{-d}\bar y_v y_w
   +\mathbf1_{a=-d}(1-|x_a|^2-|y_v|^2).
$$

This is the Gaussian product rule, since $a=-d$ iff $v=w$.
Multiply the resulting polynomial or its square into $f$, retain
only balanced monomials for each independent coordinate and
multiply the factorials of their positive multiplicities. This
gives the table and is implemented by the companion checker.

For $f(S_a z)=a^{j-1} f(z)$ the symmetric two-component mixture
in (3), before the final $\eta$ mixture, gives

$$
\frac{(1+q^{1-j})(\mathbb E f+\gamma^2\mathbb E fg^2)}{2D_0}
 \ \pm\ \frac{\gamma(1-q^{1-j})\mathbb E fg}{D_0}.
$$

Its initial conditional squared response $T$ and the midpoint $L_0$
of the low-pair responses are

$$
T=\frac{1411}{54},\qquad L_0=\frac{391}{108},
\qquad \mathbb E_{\rm mix,\pm}\|Y_{0,\rm low}\|^2=L_0\mp\frac5{12}.
$$

Every other individual complex variance is at most 3, also after
the final mixture. That mixture changes the conditional total
and low-pair energies by less than $10\eta$ each.

## 4. Extra steady samples and energy completion

Use the same labels and probabilities as in Section 1 with the
following changes, the same for both laws.

1. Set $\alpha=1/2$, $\beta=\sqrt{8R}$ in the accuracy branch, where
   $R=100(T-L_0)/4-T/4=120139/216$. Its multiplier has amplitude one
   and it contributes exactly $R$ to initial expected squared output.
2. With probability $1/16$ use the terminal block distribution,
   populate all eight original passive output pairs $k_r$ with
   scaled independent circular complex coefficients of variance
   256 along $b$, and omit all active modes. This is a steady
   parallel shear because $b\cdot k_r=0$. Conditional on each
   block its covariance equals 256 times the identity on the
   16-dimensional real passive subspace $V_b$ of these pairs.
3. Keep the original single-wave branch and adjust only the final
   multiscale parallel shear to attain $8192s^{-2/3}$ in expected
   kinetic energy on every dyadic shell $s\le|k|_\infty<2s$
   within the original cube. The remaining probability exceeds
   $5/32$.

Here the shell deficits are positive. From the table and (3)
the terminal conditional expectations obey $\mathbb E A\le3$
and $2\mathbb E C<81$. Thus the entire terminal branch contributes
at most $16n^{-2/3}$ in expected kinetic energy. The new steady
branch contributes $128n^{-2/3}$. Together these use at most
$(16+128)\cdot32s^{-2/3}$ on any shell since $s\le128n$.
The accuracy branch uses less than $570n^{-2/3}$ in shell $n$.
The earlier transfer branches and the single-wave branch together
use at most $4s^{-2/3}$. For each remaining deficit $L_s$ use
scaled-back physical amplitude $\sqrt{L_s/\pi_*}$ at wave $s e_j$,
with $\pi_*$ the remaining probability. Choose one uniform axis
$j$, one uniform unit real polarization perpendicular to it, and
independent phases for the dyadic waves in each such shear sample.
Add the conjugates. This supplies every deficit because the
normalized kinetic energy is half the squared norm.

The filling mixture is common to both laws, since the signed
difference (4) integrates every polynomial of degree at most
three to zero, including each input mode variance. The single-wave
branch ensures positive definite input covariance on the entire
mean-free solenoidal cube, although the mixture is singular.
The Euler energy is conserved samplewise. The simultaneous signed
permutation symmetry holds at every time. All means vanish by
translation invariance and absence of zero modes.

For the initial flux, the first two densities in (3) are even
under global sign reversal. The only nonzero mean contribution
within this branch is the last density. Independence of Gaussian phases leaves the
transfer at $k_{-1}$ and its opposite at $k_0$, including conjugate
waves, exactly as in [CUBIC_GAP.md](CUBIC_GAP.md). Thus
$F=(\eta/4)\mathbb E_\phi[G\tanh G]\in(0,\eta/2]$ is unchanged.
The earlier branches fill all lower cuts. All signed third-order
angular estimates at zero that depend on this expected transfer
measure carry over. The second and absolute third increment
estimates also persist, with changed constants. Indeed the final
shear deficits are bounded above and below by fixed multiples of
$s^{-2/3}$ and the two altered high-frequency branches still have
a bounded number of initial modes with uniformly bounded scaled
third moments. No later-time dyadic profile is required.

## 5. Uniform estimates for the current state

From the table, the terminal conditional bounds for either law
and any fixed block and orientation are

$$
\begin{aligned}
 b_1^2&\le16\mathbb E[A J_0]<29^2,
& b_2^2&\le128\mathbb E[A^2 J_0]<200^2,\\
 \mathbb E\|U_{\rm passive}\|^2&=2\mathbb E C<9^2,
& \mathbb E\|Y_0\|^2&<27 .
\end{aligned}
$$

For the global mixtures this gives $b_1^2\le29^2/4+R+4D<28^2$,
$b_2^2\le200^2/4+R+16D<104^2$. Set $B_*=T/4+R$.
Equation (2) gives

$$
 B_*-3400\tau^2-10\eta
 \le \mathbb E\|Y_\tau\|^2
 \le B_*+3400\tau^2+10\eta+D
 \qquad (|\tau|\le1/200).                                       \tag{5}
$$

For any fixed contraction $Q$ on outputs, the terminal expectation
conditionally on a block satisfies

$$
\left|\mathbb E\|QY_\tau\|^2-\mathbb E\|QY_0\|^2\right|
\le r(\tau)=2200\tau^2+300\eta|\tau| .                             \tag{6}
$$

Indeed the linear term $2\tau\mathbb E\langle QY_0,QV\rangle$
vanishes against the even part by parity. In the odd component
the underlying Gaussian has
$\mathbb E_\phi\|Y_0\|^2=32$ and
$\mathbb E_\phi\|V\|^2\le2\cdot48\cdot4=384$ by evaluating
$X(\xi)^4|Z(\xi)|^2$ pointwise. This gives the displayed
linear allowance. For the quadratic terms (1) bounds the
remainder in RMS by $100\tau^2$ and the first difference in
RMS by $30|\tau|$. Since $2\sqrt{27}\cdot100+30^2<2200$,
(6) follows.

## 6. Lower bound with every affine probe available

Let $P_{\rm old}$ be projection onto all original terminal output
pairs and their polarizations. At the three shared low pairs keep
the entire transverse plane. For the fixed nonlinear output vectors
of a proposed predictor let $Q$ first apply $P_{\rm old}$ and then
project off the span of $P_{\rm old}y_1,\ldots,P_{\rm old}y_d$.
Then $Q$ kills every nonlinear feature, with or without access to
a branch label. Discard the nonnegative errors of every branch
except the terminal one and the new steady one.

On a terminal block the truncated old output uses precisely that
block's $V_b$. Section 1 excludes newly generated frequencies
from every other block's old labels. Grant the predictor the whole
low subspace. Before the affine term the conditional error averaged
over terminal blocks at zero is therefore at least
$T-L_0+5/12-3d/M-20\eta$. Here each high-frequency eigenvalue is
at most $3/M$ because only one of the $M$ equally probable blocks
can generate it. Apply (6) to pass to time $\tau$.

The following step prevents a linear predictor from exploiting
a new mode, even with arbitrarily large coefficients. **Condition
on the full terminal block and orientation.** Write
$Y'_\tau=P_{\rm old}Y_\tau$, $U'_\tau=P_{V_b}U_\tau$.
Homogeneity makes every input Fourier pair outside $V_b$
uncorrelated with $Y'_\tau$. Within each original pair the
conditional velocity has only the polarization $b$. This
includes the shared low pair despite the different possible
polarizations in other blocks. For a full input, passage from
finite Fourier partial sums to any continuous linear probe is
valid in mean square by Parseval. Thus the cross term with
the affine map depends only on $L|_{V_b}$.
No analogous assertion about the nonlinear features is needed.

The cross covariance has Hilbert–Schmidt norm bounded by

$$
\|\mathbb E[Y'_\tau\otimes U'_\tau]\|_{\rm HS}
   \le 24\eta+300|\tau| .                                         \tag{7}
$$

At zero only the odd bias contributes and Gaussian Cauchy–Schwarz
gives $\eta\sqrt{32\cdot8}<24\eta$. For the change use the RMS
bounds $30|\tau|$ on the output difference, 9 on the current
passive input, $\sqrt{27}|\tau|$ on the input difference by
unitarity, and $\sqrt{27}$ on the original output. Then
$30\cdot9+27<300$.

On the companion steady samples with exactly this block and
orientation the predictor incurs error at least
$(256/16)\ell^2$ after the branch probability, where
$\ell=\|(QL)|_{V_b}\|_{\rm HS}$. Their input lives entirely in
$V_b$ with isotropic covariance there. There is no auxiliary
coordinate on these samples with which to cancel this penalty.
All means are zero, so the constant cannot help. On terminal
samples drop the squared norm of the linear prediction and bound
the improvement from the cross term by $2(1/4)\ell(24\eta+300|\tau|)$
using (7). Completing the square **before averaging over blocks**
bounds the total improvement by

$$
 g_*(\tau)=\frac{(24\eta+300|\tau|)^2}{256}.
$$

This argument permits the same linear coefficient to be used on
many blocks and permits cancellations in the terminal predictor.
It uses the mandatory steady-sample error in the same fixed
output projection $Q$.

For $d\le M/32$ the resulting global squared error is at least

$$
 \frac{T-L_0+5/12-3/32-r(\tau)}4-g_*(\tau)-10\eta .                \tag{8}
$$

## 7. A fixed quadratic estimator on the easy law

Here all trigonometric coefficients are in scaled units. In the
following sums the probe sets and weights are fixed in advance.
There is no branch selection.

**Terminal low frequencies.** For the low output $n e_j$ use
one signed representative of each unoriented block with its
rotation $R'$ satisfying $R'c=e_j$. Write $P=R'p$ in the sums.
For each transverse component $m\ne j$ output

$$
\mathrm i\sum_{s=1,2}
 \left(\sum_{\rm blocks} e_j\cdot U_{-sP}\right)
 \left(\sum_{\rm blocks} e_m\cdot U_{sP+ne_j}\right).              \tag{9}
$$

The first probe recovers the active scalar because $a\cdot c=1$.
The second already has its transverse component. The two supports
are disjoint by the residue argument. On every terminal sample
only its own block can contribute to either sum, by Section 1.
Changing to the negative representative conjugates coefficients
and changes both polarization signs, which cancel in their product.
The factor in scaled convection is $\mathrm i$ since
$a\cdot q_0=n$. Both targets give the same exact low mode, as
all passive inputs needed to interact with an active mode there
lie inside the cube.

At zero (9) recovers the full low mode. Later it omits the two
decompositions involving passive indices $r=-2,-3$. These were
initially absent. Their contribution has norm at most
$H\|U_{\rm passive}(\tau)-U_{\rm passive}(0)\|$, so the missing
conditional squared output is at most $29^2\tau^2$. Output zero
on the high pairs. The high-pair error, including all new modes,
is bounded by (6) for the complement of the low subspace.
The steady passive branch cannot hit an active probe and the
one-wave branch cannot hit both probe sets. All other branches
have a zero coordinate in each wave, while (9) samples only
three-nonzero-coordinate waves.

**Common accuracy outputs.** For $i<j$ set $p'=n e_i$,
$q'=n e_j$ and let $m$ be the remaining axis. Put

$$
 a'=e_j\cdot U_{p'},\quad b'=e_m\cdot U_{q'},\quad
 c'=e_m\cdot U_{p'},\quad d'=e_i\cdot U_{q'},\quad
 A'=a'+\mathrm i c',\quad B'=b'-\mathrm i d'.
$$

The desired contribution from these two axis pairs to the missing
coordinate of the outputs at $p'+q'$ and $p'-q'$ is
$\mathrm i(a'b'+c'd')$ and
$\mathrm i(-a'\bar b'+c'\bar d')$. On the common accuracy branch
only $(a',b')$ or $(c',d')$ can occur. Thus the two expressions are
$\mathrm i A'B'$ and $-\mathrm i A'\overline{B'}$.
The later passive sidebands are off the input axes. On every
other branch there is at most one axis pair of length $n$ in the
sample. In particular the earlier line $Q+hP$ meets the axes
at $h=0,1$ only, of lengths $s,2s$. Hence this rule gives zero
on those branches. The error on the common branch consists of
advection of noncentral passive modes, bounded in unconditional
mean square by $R\tau^2$ since $H=1$.

Four real products of real and imaginary parts supply both sign
choices for each of three unordered axis pairs. Equation (9) uses
twelve complex products, each realizable with three real products
by also multiplying the sums of the real and imaginary parts.
There are at most $12+36=48$ real products. The common modes
span twelve real directions, one polarization and two quadratures
at each of six pairs. The shared low modes span twelve more.
The long linear sums in (9) are free in this model. Their number
of input terms grows cubically.

Combining the errors and bounding the earlier transfer branches
by $(1+2|\tau|)^2 D\le4D$ gives the upper bound

$$
\frac{T-L_0-5/12+r(\tau)}4+\frac{29^2\tau^2}4+R\tau^2+4D+10\eta .
                                                                    \tag{10}
$$

### The numerical margins

Use $|\tau|=1/200$, $0\le D\le10^{-7}$ in (5), (8) and (10).
The lower bound (8) exceeds $0.0101$ times the upper energy
bound by more than $0.001$. The upper error (10) lies below
$0.0099$ times the lower energy bound by more than $0.014$.
All estimates improve at smaller $|\tau|$. The checker verifies
both inequalities in exact rational arithmetic.

A circuit with $d$ real scalar multiplication gates and free affine
operations has output in the affine span of the inputs and those
$d$ scalar gate values, by induction on the gates. Thus (8) also
lower bounds this cost irrespective of depth. A grid with $4K+1$
points per axis resolves the degree-$2K$ product of the projected
velocity and its derivatives exactly, giving $O(K^3)$ real products.
For the projected true update the RMS difference of the two
targets is at most $52\tau^2$ by (1). The same algorithm therefore
meets the stated tolerance even if only the projected input is
observed. From the full input, a cube twice as large also suffices
for exact computation on the family, since every active wave
remains inside the original cube. No ordinary runtime estimate
is claimed.

## 8. What the observations retain

### Identical data at each single time

All four-derivative projections in [TIME_INCREMENT.md](TIME_INCREMENT.md)
apply to (4). Here is the short verification. At three spatial
positions with phase coordinates $\xi_l$, test arbitrary differences
of the three active values and arbitrary complex passive values.
In the Fourier characteristic test the first two rows of the
determinant symbol use active weights $d_l$ summing to zero. The
last two rows use arbitrary passive weights and their conjugates.
Each column has a factor $\exp(-\mathrm i\beta_j\xi_l)$ in the
term at site $l$, with $\beta=(0,1,-1,2)$. Each row contributes
a factor independent of $j$. The two deleted zero modes give zero
automatically by $\sum_l d_l=0$. The symbol is therefore a sum
of three rank-one matrices and has zero determinant. Integration
by parts kills these tests against $\mathcal D\phi$, and scaling
preserves the assertion. The joint law of the two active
differences and all three complex $Z$ values agrees at zero.

Conditional on all active coordinates, the passive law is invariant
under a common phase. The density depends on passive coordinates
only through phase-invariant combinations. In the solution at any
fixed $\tau$, the common factor
$\exp(-\mathrm i\tau X(\xi_0))$ can therefore be removed in law.
The remaining passive phases depend only on active differences.
This proves the claimed whole increment-law match at every time.
The spatial mean vanishes in every sample. Two common-base
increments recover the full Fourier covariance by integration
over two displacements. Hence expected modal transfers
$w_k=\operatorname{Re}(\bar u_k\cdot N_k)$ agree by differentiating
$\mathbb E|u_k|^2$ in time. The shear bounds justify this
differentiation under expectation.

At a **single** site with no restriction on the active weight,
the symbol is rank one with two individual entries set to zero,
of rank at most three. Thus $(X,Z)$ agrees there jointly, and
the entire one-point Eulerian velocity process is a function of
that pair. The Euler pressure is constant, so each particle
velocity is constant along its trajectory. Particle displacements
are linear in time. This proves the Lagrangian process assertions.

At zero all complex modal transfers are preserved by $S_a$, since
the only nonzero products have one active and two passive factors.
Couple the $\psi_+$ component to its scaled copy and do the reverse
for $\psi_-$. Couple every common part identically. This gives the
claimed initial samplewise coupling.

### Lag and space-time contrast

Write $\Delta\mathbb E$ for expectation under the hard law minus
expectation under the easy law, and let

$$
 D_L=\tfrac12\sum_{|k|=n}
 \operatorname{Re}\Delta\mathbb E[u_k(t)\cdot\overline{u_k(0)}].
$$

The lag formula with the new mixture is

$$
 n^{2/3}D_L=
 \frac{\gamma(1-\eta)}{2D_0}\tau^2
 \left[e^{-2\tau^2}-q^{-1}e^{-2\tau^2/q^2}\right].             \tag{11}
$$

In fact, integrate by parts against $\mathcal D\phi$ on the
passive coefficient $y_r(\tau)\overline{y_r(0)}$. The two active
derivatives contribute $-\tau^2$ times their phases. The two
passive derivatives pick the labels $v,w$ with $w=r$.
Since $a+d+v=w$, all Fourier phases cancel. The remaining
Gaussian characteristic function is $e^{-2\tau^2}$ since
$\mathbb E_\phi X(\xi)^2=4$. The sums of permutation signs
for $w=-1,0,1,2$ are $-1,0,0,1$. Thus only $r=-1,2$ survive
with opposite signs. Scaling by $S_{1/q}$ replaces $\tau$ by
$\tau/q$ and multiplies the two passive factors by $q$.
Including the probability $1/4$ gives (11).

On $0<|\tau|\le1/200$, $n^{2/3}D_L>\tau^2/20$.
For $h=e_1/(65n)$ let

$$
 c_1=(2+\cos(1/65))/3,\qquad
 c_2=\mathbb E_p\frac13\sum_{j=1}^3
       \cos((3p+nc)_j/(65n)).
$$

The first high argument lies in $[127/65,136/65]$, so its cosine
is negative and $c_1-c_2>1/6$. Rotating the two surviving
frequency pairs yields

$$
 \Delta\mathbb E[u(x+h,t)\cdot u(x,0)]=2D_L(c_1-c_2),\qquad
 \Delta\mathbb E|u(x+h,t)-u(x,0)|^2=-4D_L(c_1-c_2).
$$

### Failure of the work-vector law at nonzero time

Let $\mathcal S$ be the union over blocks and orientations of
frequency pairs for $r=-2$. Define
$W(t)=\tfrac12\sum_{k\in\mathcal S} w_k(t)^2$.
Only that one pair contributes to the difference conditional on
a terminal sample, by the label argument. Scaled input and output
factors cancel in $w_k$. On this line put

$$
 w(\tau)=-\tfrac12\frac{d}{d\tau}|y_{-2}(\tau)|^2,
 \qquad H_*(\tau)=\mathbb E_\phi[g w(\tau)^2].
$$

Under $S_{1/q}$ the work becomes $w(\tau/q)$. Hence
$\Delta\mathbb E W(t)=\gamma(1-\eta)
[H_*(\tau)-H_*(\tau/q)]/(2D_0)$.

The first terms are

$$
 H_*(\tau)=4\tau^2-\tfrac{269}{4}\tau^4+O(\tau^6).
$$

For an explicit finite expansion rule, $y_{-2}(0)=0$ and its
coefficient of $\tau^j$ is

$$
 \frac{(-\mathrm i)^j}{j!}
  \sum_{s_1,\ldots,s_j}x_{s_1}\cdots x_{s_j}
       y_{-2-\sum s_i}
$$

with $s_i=\pm1,\pm2$ and absent $y$ values zero. Multiply by its
conjugate series, differentiate as above, square and use the same
Gaussian table rule. Odd orders vanish by $x\mapsto-x$.

For even $j\ge6$ an absolute bound for the order-$j$ coefficient is

$$
 \frac{4^j}{j!}
 \left[18\cdot4^4\,4!\,4^{j+2}(2j+3)!!\right]^{1/2}.
$$

Indeed the squared work involves four passive Fourier integrals
with two additional multipliers $X$. The exponential coefficients
sum in absolute value with factor $4^j/j!$. Apply Cauchy–Schwarz
to $g$ and Hölder across sites for the remaining Gaussian products,
using independence of the active and passive groups. Their one-site
variances are both four. Gaussian integrability permits the
termwise expansion. At $|\tau|\le1/200$ the bound for the sixth-order
term divided by $\tau^2$ is less than $0.44$. Successive ratios
are at most $64\tau^2(2j+7)/((j+1)(j+2))<1/100$. In the difference
at $\tau$ and $\tau/q$ each term gains a factor $1-q^{-j}\le1$.
It follows that

$$
 \Delta\mathbb E W(t)>0.19\,\tau^2
             \qquad (0<|\tau|\le1/200).
$$

This distinguishes the work-vector distributions despite identical
expected work in each mode.

## 9. Why a full-input linear probe needs a regularity assumption

On a finite projected space there is no issue. On an infinite
space a purely algebraic map can defeat the lower bound. Fix
$t\ne0$. Every full sample is a finite sum of vector terms
$f(x)\exp(P(x))$, where $f$ is a trigonometric polynomial and
$P$ is a purely imaginary mean-free trigonometric polynomial.
The steady parts have $P=0$. Every passive exponent is linear
in time, so its time derivative is $(P/t)f\exp(P)$.

The vector spaces associated to different $P$ form an algebraic
direct sum. To prove this, suppose a finite dependence after
grouping equal exponents. Write all trigonometric polynomials
as Laurent polynomials. Choose an integer vector whose dot
products separate all finitely many frequencies and are nonzero
on every nonzero frequency. Substitute $z_j=\zeta^{a_j}$ using
that vector $a$. Analytic continuation from the circle gives an
identity on the punctured complex plane. Every exponent difference
has positive Laurent degree because its Fourier support is symmetric
and contains a nonzero frequency. On a generic ray to infinity
the real part of every pairwise difference tends to positive or
negative infinity at a polynomial rate. Divide by the exponential
with largest real part. Its nonzero Laurent polynomial coefficient
cannot decay exponentially, a contradiction.

On this algebraic direct sum the rule
$f\exp(P)\mapsto-(P/t)f\exp(P)$ is linear and gives exact
convection on all sampled fields. Project it for the first
target. For the second target first project $f\exp(P)$, multiply
by $-P/t$ and project again. Every active multiplier remains
inside the cube, and every passive sideband has the same
transverse derivative factor. Conjugate terms are respected.
An arbitrary linear extension need not be continuous or measurable
on the ambient space. Such probes are excluded by the theorem.

## Reproduction and scope

Run `python3 -B checks/verify_evolving_cost.py` from the parent
of the checks directory. It verifies the Gaussian tables, the
two leading squared-work coefficients and their tail bound, both
uniform margins, determinant symbols, circuit signs and all block
labels through $n=16$. The general statements follow from the
proofs above.

The signed angular laws and dyadic energy comparison here are
initial ensemble properties. The persistent gap concerns fixed
linear probes and output directions on a short interval of scaled
time. No stationarity, continuously isotropic cascade, Navier–Stokes
invariant law or arithmetic runtime separation follows.
