# Identical increment laws can reverse the cost of filtering

The order of two operations matters. Estimating the filtered
acceleration of a fluid and evaluating the nonlinear term on its
filtered velocity can give **opposite** answers about which ensemble
is cheaper to handle.

Here is a bounded stationary construction. Its two laws agree on
the complete two-increment distributions of the true fields and
also on those of the measured fields. The proof for one does not
imply the other. A fourth-moment calculation on $O(4)$ explains
both the agreement and the reversal. The construction uses the
reflection idea in [the Haar example](HAAR_GAP.md) and the flat
velocity profiles of [the filtered shear example](STATIONARY_SHEAR.md).
The oscillating masks below prescribe the observed Fourier
coefficients directly, with no ill-conditioned moment inversion.

## 1. What is being predicted?

Take the three-torus of side $2\pi$ with normalized measure.
Let $n=2^J$ for $J\ge0$, $K=256n-1$ and $M=24n^3$. Let $P$
retain $|k|_\infty\le K$, and let $N$ be the **positive**
solenoidal projection of convection $(U\cdot\nabla)U$. For
a smooth solution $U$ of unforced incompressible Euler write

$$
 L=PU,\qquad Y=PN(U)=-\partial_t L,\qquad Z=PN(L).
$$

The targets have different meanings. $Y$ governs the observed
velocity. $Z$ is what a Galerkin solver evaluates on it. We do
not assume that $L$ solves the Galerkin equation.

From one current snapshot of $L$ allow an arbitrary affine map
plus $d$ fixed real output vectors, each multiplied by an arbitrary
measurable scalar feature of the snapshot. Count the least $d$
at relative squared loss
$\mathbb E\|\widehat T-T\|_2^2/\mathbb E\|T\|_2^2\le\epsilon$.
The same minima below hold for a full current snapshot of $U$
with continuous affine part in the spatial $L^2$ topology.

**Theorem.** There are two laws indexed by $\sigma=\pm1$ of real,
smooth, samplewise spatially mean-zero, uniformly bounded Euler
flows. They are invariant under translation, signed coordinate
permutations and time shifts of the whole trajectory. Take either
of two versions of the construction.

| Version | Law | Minimum for $Y$ | Minimum for $Z$ |
| --- | --- | ---: | ---: |
| No calibration branch, $\epsilon=4/5$ | $+$ | $8$ | $12+\lceil172 M/205\rceil$ |
| Same | $-$ | $12+\lceil8 M/55\rceil$ | $11$ |
| Common calibration branch, $\epsilon=1/100$ | $+$ | $21$ | $60+\lceil2267 M/4100\rceil$ |
| Same | $-$ | $24+\lceil103 M/275\rceil$ | $57$ |

At **10% RMS error** the two bounded cases use at most 54 and
108 real multiplications respectively. Both growing cases use
$\Theta(n^3)$, even for fixed arithmetic circuits of arbitrary
depth with free affine operations. This is an ensemble loss with
one circuit per law. It need not bound the cost of deciding
which law a sample came from.

The reversal persists throughout **every** squared tolerance in
$[0.78,0.80]$ without calibration, and $[0.0094,0.0105]$ with
calibration. On either interval at most twelve distinguishing
directions plus a constant number of common ones suffice in the
easy cases. In the hard cases more than $M/8$ are necessary.

### Observations

In *each* version the following statements hold at every time.

1. For any specified base point and displacements, the two laws of
   the simultaneous pair of vector increments agree, for $U$ and
   separately for $L$. The complete time series at any one fixed
   site also has the same law, for either field separately.
2. All single-time Fourier moments through degree three agree,
   even if the factors mix $U$ and $L$. There is a coupling under
   which the full processes of complex modal work agree simultaneously
   for $N(U)$ against $U$, and for both $Y,Z$ against $L$. These
   statements do not assert a joint law of work and increments,
   or of the two pairs of increments measured together.
3. The expected energy of $L$ is exactly $256s^{-2/3}$ in each
   dyadic shell $s\le|k|_\infty<2s$ in the cube. The second and
   absolute third moments of vector increments have orders
   $r^{2/3},r$ at $1/K\le r\le1$ for both fields.
4. One pair of displaced observations at different times can
   distinguish the laws. Section 7 gives a signed variance bound.

All true real modal works vanish. In particular this is a stationary
counterexample with **zero** mean energy flux. The [positive-flux
example](HAAR_GAP.md) has different hypotheses and is transient.

## 2. A stationary shear with a prescribed low spectrum

Use scaled velocity $n^{1/3}U$, scaled time $\tau=n^{2/3}t$ and
scaled responses $n^{-1/3}Y,n^{-1/3}Z$. Fix $e=e_1$. Choose independent
uniform integers $i,j,l$ in $[0,n)$ and put

$$
 p=(42n+3i,24n+3j,9n+3l),\quad
 a=\frac{e-p(p\cdot e)/|p|^2}{|e-p(p\cdot e)/|p|^2|^2},\quad
 b=\frac{p\times e}{|p\times e|}.
$$

Then $a\cdot e=1$, $b\cdot e=a\cdot p=b\cdot p=a\cdot b=0$,
$|b|=1$ and $|a|^2\le5$. Take independent uniform phases
$\alpha,\beta$ and $\xi=p\cdot x+\alpha$. Independently choose a
uniform signed permutation $R$ and apply $U(x)\mapsto R U(R^Tx)$.
Before permutation use

$$
 n^{1/3}U=aX(\xi)+
 b\left[e^{i\xi}+V(\xi)e^{i(ne\cdot x+\beta-c\tau)}
           +\text{complex conjugates}\right].                    \tag{1}
$$

Here $X$ is real and has mean zero, $V$ is complex, and $X=c$
on the support of $V$. The fixed $e^{i\xi}$ term is a phase
reference. The $b$ direction advects nothing, and $a$ differentiates
only the carrier. Thus (1) solves Euler with spatially constant
pressure. The shifted phase $\beta-c\tau$ is uniform even conditional
on all profile data. Shifting all times merely changes its origin,
so the process is stationary. The active and passive lines of
frequencies $hp$ and $hp+ne$ and the opposite passive line are
disjoint. Each coefficient on the positive passive line has
true convective response $i n^{2/3}c$ times that coefficient.

### Orthogonal coordinates

Use zero-based indices. Draw a real orthogonal matrix $O$ with
Haar probability on one determinant component $\rho=\pm1$. Write

$$
 C_2=2^{-1/2}\begin{pmatrix}1&i\\1&-i\end{pmatrix},
 \quad C=\operatorname{diag}(C_2,C_2),\quad W=COC^*,
 \quad \beta_j=(0,1,-1,2)_j .
$$

The symbol $\beta_j$ is a column label, distinct from the random
angle $\beta$. Define

$$
 x_1=W_{10}+W_{02},\quad x_2=W_{12},\quad x_{-s}=\bar x_s,\qquad
 y_{1-\beta_j}=W_{2j},\qquad c_0=\sqrt2\,\operatorname{Im} x_1 .
$$

In each law take the following branches, with probabilities measured
in the entire ensemble.

| Branch | Probability | $\rho$ | Active scale $A$ | Passive scale $B$ |
| --- | ---: | ---: | ---: | ---: |
| First | $1/8$ | $\sigma$ | 1 | 1 |
| Second | $1/8$ | $-\sigma$ | $1/16$ | 4 |

Prescribe $c=A c_0$. On the window $|h|\le6$ prescribe $X_h=A x_h$
for $h=\pm1,\pm2$ and $V_h=B y_{h-1}$ for $h=0,1,2,3$, with all
remaining coefficients zero. This suffices to specify the observed
profile, since $7\cdot42n-n>K$. Every active–passive product entering $Z$
is retained, since $5\cdot45n+n<K$.

### Interleaved smooth profiles

For each of the first two real rows of $O$ take its contribution
$P_i(\xi)$ to $\sum_{s=\pm1,\pm2} x_s e^{is\xi}-c_0$ by setting
all other entries to zero. These are real trigonometric polynomials
linear in their respective row. The
passive polynomial has a different useful factorization. Put
$$
 Q(\xi)=\sum_{h=0}^3 y_{h-1} e^{ih\xi}
 =e^{3i\xi/2}(O_{2,\cdot}+i O_{3,\cdot})\cdot
 (\cos(\xi/2),\sin(\xi/2),\cos(3\xi/2),\sin(3\xi/2)).
$$
To check it apply $C^*$ to the column with entries
$e^{i(2-\beta_j)\xi}$. In particular, every real linear test of
the complex value at one point uses only a single **real** right
factor. The half angles cancel in the periodic polynomial.

Take three disjoint nonnegative smooth masks $m_0,m_1,m_2$ on
the circle, each of mean one with Fourier support in $13\mathbb Z$.
For instance, in a circle variable take the indicators of three
intervals of length $2\pi/4$ centered at the three evenly spaced
points. Convolve each with the same nonnegative smooth probability
density supported in $(-\pi/100,\pi/100)$, multiply by four, and
evaluate at $13\xi$. All three are bounded by four. Define

$$
 X=A(c_0+m_0P_0+m_1P_1),\qquad V=B m_2 Q.                       \tag{2}
$$

The supports give $XV=cV$. No nonconstant mask harmonic can send
an input harmonic of degree at most three into $[-6,6]$. Thus
(2) gives exactly the prescribed window, including the zero
mean of $X$. These profiles are uniformly bounded before the
physical amplitude factor, by the triangle inequality and compactness
of $O(4)$. They are smooth and have genuine high-frequency tails.
In particular one must not discard those tails when evaluating $Y$.

## 3. What the two laws hide

A real linear test on $O$ with coefficient matrix $H$ of rank
at most three has the same distribution on the two components.
Indeed reflect orthogonally across a hyperplane containing the
column space of $H$. Left multiplying $O$ by that reflection
preserves the test and interchanges the components. To compare a
vector of observations it suffices that **every** real linear
combination admits such a reflection. The reflection can depend
on the combination, by uniqueness of characteristic functions.

Condition on geometry, arm, $\alpha$ and the current carrier
phase. These data have identical laws for both signs and are
independent of the draw of $O$ given the arm and sign. The phase
reference contributes deterministically.

* **Full field.** In the two increments the constant $Ac_0$ in
  $X$ cancels. At each of the three sites at most one mask
  can contribute. A top mask uses one real row. The passive mask
  has the single real right factor just computed. Each contributes
  a matrix of rank at most one to any real test. Their sum has rank at most three.
* **Projected field.** Here the masks have disappeared. In the
  $W$ coordinates an arbitrary combination of the two active
  differences and the three complex passive values has matrix
  entries
  $$
    H_{ij}=\sum_{s=0}^2
     (d_s,d_s e^{i\xi_s}, f_s e^{i\xi_s},\bar f_s)_i
                          e^{-i\beta_j\xi_s} ,
  $$
  as in [the orientation experiment](HAAR_GAP.md). The $d_s$ are
  real with zero sum, so the two missing entries vanish. The
  complex $f_s$ absorb the extra carrier phases and scales.
  The rank is at most three. Pullback to $O$ gives the real
  matrix $C^T H\bar C$ without increasing rank. This proves a
  separate equality for the projected increments.
* **One fixed site followed over time.** At one site take the
  two real values $X(\xi),c$ and the complex $V(\xi)$. Their
  linear tests use at most two top rows plus one rank-one
  passive test. For the observed profiles use the same argument
  with the projected active and passive values. The projected
  passive row and its conjugate have a common right factor
  $(e^{-i\beta_j\xi})_j$ in the displayed formula, hence contribute
  rank at most one. These data, geometry and initial phases give
  the whole trace by (1). No multiple-time joint law across
  different sites is asserted.

Every single-time polynomial moment through degree three agrees
because, after conditioning, each monomial involves at most three
real rows. Flipping an unused row preserves it. This works for
Fourier data at arbitrary frequency including the unobserved
modes.
On the two distinguishing branches **neither** $Y$ nor $Z$ has
an affine fit better than zero, for either input. Here use the
symmetry $O\mapsto-O$ within each component. It preserves the
quadratic response and negates the random linear part of each
input. The marker is orthogonal in expectation by averaging the
carrier phase. All means vanish by homogeneity. Fourier partial
sums pass to continuous probes of the full input in mean square.

For a different coupling pair the first branch of one law with
the second of the other with the same $O$, and vice versa.
At every passive frequency the true complex work is
$i n^{2/3}c|U_k|^2$ on the positive line. It is unchanged
because $AB^2=1$. In the observed convolution every nonzero
work term also has one active and two passive factors and its
moving phases cancel. The marker is never an advecting component,
never a differentiated passive carrier and never at an output
wave. Coupling all common branches identically proves the claimed
simultaneous work-process matching.

## 4. The two covariance tables

Strip the phases, the vector $ib$ and the physical factor
$n^{1/3}$. On the positive passive line $k_r=(r+1)p+ne$ the
unscaled coefficients of $Y$ and $Z$ are respectively

$$
 c_0 y_r,\qquad B_r=\sum_{s+v=r} x_s y_v .
$$

Both acquire a factor $AB$ in the two branches. Missing indices
mean zero. The second expression is a convolution. The first uses
all unresolved interactions through the plateau identity. These
are **different quadratic functions of the phase-stripped
coefficients**. The decoder for $Y$ below is cubic as a function
of the measured coefficients including the phase reference.

Here is the fourth-moment computation before the arm scaling.

| $\rho$ | $12\mathbb E\lvert c_0 y_r\rvert^2$, $r=-1,0,1,2$ | $18\mathbb E\lvert B_r\rvert^2$, $r=-3,\ldots,4$ |
| --- | --- | --- |
| $-1$ | $1,2,1,2$ | $1,3,5,3,3,2,3,1$ |
| $+1$ | $2,1,2,1$ | $1,3,2,3,3,5,3,1$ |

For reproducibility, $c_0^2=|x_1|^2-\operatorname{Re}(x_1^2)$.
In the second term $\mathbb E x_1^2|y_r|^2=0$. For example,
under $W_{ij}\mapsto e^{i(\alpha_i-\beta_j)t} W_{ij}$ with
row labels $\alpha_i=(0,1,1,0)_i$, the
two summands of $x_1$ both gain $e^{it}$, and $y_r$ gains $e^{irt}$.
Subtracting $1/2$ from all row and column labels gives real
left and right rotations in $O$ coordinates because both sets
of paired labels have sum one. The fourth-moment rule of [the Haar calculation](HAAR_GAP.md)
on $|W_{10}+W_{02}|^2|W_{2j}|^2$ gives
$1/8+\rho/24$ for $j=3,0$, $1/8-\rho/24$ for $j=1,2$.
The same rule on the convolution gives the last column.

Measure squared response in units $n^{2/3}/4608$. Include the
probabilities $1/8$ and the squared scales $1,1/16$, but so far
only **one** sign of each wave. For example, at $r=-1$ in
the $+$ law, $Y$ gives $576(2+1/16)/12=99$. The resulting
power lists are

| Target | Law | Powers in increasing $r$ in the respective table |
| --- | --- | --- |
| $Y$ | $+$ | $99,54,99,54$ |
| $Y$ | $-$ | $54,99,54,99$ |
| $Z$ | $+$ | $34,102,74,102,102,164,102,34$ |
| $Z$ | $-$ | $34,102,164,102,102,74,102,34$ |

The carrier $r=-1$ is special. Every $p$ gives the same $ne$
there. The twelve real directions comprise three axes, two
transverse polarizations and two quadratures. Signed permutations
make their energies equal. At each other retained label there
are $M$ different unoriented blocks. Indeed for $h=r+1\ne0$
the three absolute components of $hp+ne$ are strictly decreasing
in the original order and its largest is
$|h|p_1+n\operatorname{sgn} h$. The residue modulo three recovers
the sign since $3\nmid n$. Subtract the signed $n$. The intervals
$[42n|h|,45n|h|)$ are disjoint for $1\le|h|\le5$, so the wave
pair recovers $h,p$ and the signed permutation up to overall
negation. There are $24n^3$ choices. Each uses one real polarization
and two quadratures. Active waves have maxima divisible by three
and are disjoint from these probes. They too identify their blocks
up to sign by the same magnitude argument.

Spatial homogeneity makes distinct pairs uncorrelated and the two
real quadratures equally strong. The orthonormal sine and cosine
eigenvalues at a high pair are each its tabulated power divided
by $M$. At the shared carrier each of the twelve eigenvalues is
twice its power divided by twelve. Including both wave signs gives

| Target | Law | Total | Carrier | Remaining | Largest remaining eigenvalue |
| --- | --- | ---: | ---: | ---: | ---: |
| $Y$ | $+$ | 612 | 198 | 414 | $99/M$ |
| $Y$ | $-$ | 612 | 108 | 504 | $99/M$ |
| $Z$ | $+$ | 1428 | 148 | 1280 | $164/M$ |
| $Z$ | $-$ | 1428 | 328 | 1100 | $102/M$ |

Each listed maximum occurs at least $2M$ times. Even the
smallest carrier eigenvalue is strictly larger than the largest
noncarrier eigenvalue, since $M\ge24$.

## 5. Common branches and scale dependence

When using calibration, allocate probability $1/4$ to (1) with
the following substitutions, independent phases and the same
random permutation rule. Take $p=60n e_2$, replace the carrier
$ne$ by $2ne$, put $a=e/2$, $b=e_3$, and omit the marker.
Use $c=\sqrt{20}$, $D=\sqrt{51/4}$ and prescribe
$X_{\pm1}=X_{\pm2}=D$, $V_0=1$. One implementation is
$X=c+m_0(2D(\cos\xi+\cos2\xi)-c)$, $V=m_1$.
Then $a\cdot(2ne)=n$ and the same Euler solution rule applies.
In ordinary scaled squared-response units the weighted energies
are $2c^2/4=10$ for $Y$ and $8D^2/4=51/2$ for $Z$.
In the units of the covariance table these add 46080 and 117504.

The common $Y$ uses only the $2n$ carrier with twelve equal real
eigenvalues. Although it shares this mode with its input, reversing
only the carrier axis reverses the phase speed observed at a
positive axis and leaves the transverse line unchanged. There is
zero mixed covariance. Common $Z$ uses the four pairs
$2ne+60nh e_2$ for $h=\pm1,\pm2$ and their signed permutations.
They have no coincident input coefficient, including on the full
field. There are twelve unoriented pairs for each absolute $h$,
each with one transverse line and two quadratures. These 48
eigenvalues are equal. The common modes are disjoint from all
distinguishing responses and have larger eigenvalues.

Use the entire remaining probability $\pi_*$, either $3/4$ or
$1/2$, for one steady sample type. At each dyadic wave
$s(e_1+e_2)$, $1\le s\le128n$, choose a complex coefficient
along $e_3$ with independent uniform phase and physical modulus
$\sqrt{(256s^{-2/3}-E_s)/\pi_*}$, where $E_s$ is the expected
observed kinetic energy already supplied in shell $s$.
Include conjugates and apply a common uniform signed permutation.
This branch has $Y=Z=0$. The deficit is positive and comparable
to $s^{-2/3}$. Indeed in units of $n^{-2/3}$ all the moving
branches together contribute at most

$$
 \frac{(5\cdot3/4+1+1)+(5\cdot3/1024+1+16)}{8}
     +\frac{2D^2/4+1}{4}<5 ,
$$

using the Haar second moments and marker orthogonality. Since
$s^{2/3}/n^{2/3}<32$, the deficits are at least $96s^{-2/3}$.
No steady input touches a probe on a three-coordinate wave or
on an axis. Calibration may be omitted completely. Its only job
is placing the relative-error window.

The steady series is uniformly bounded in velocity as a geometric
sum. On a displacement of length $r$, its increments have magnitude
at most a constant times $\sum_s s^{-1/3}\min(1,sr)=O(r^{1/3})$.
For the moving samples all profiles and their first derivatives
are bounded by fixed constants independent of $n$ since the masks
are fixed. Thus their spatial increments are
$O(n^{-1/3}\min(1,nr))$, also for the measured field. For a
second-moment lower bound at $1/K\le r\le1$, take the largest
dyadic $s\le1/r$. Then $1/2\le sr\le1$. With probability bounded
below the steady wave includes the largest displacement component
and its two signs add magnitudes. Its phase change is between
$1/(2\sqrt3)$ and $\sqrt2$. Averaging the independent phases gives
a lower bound of order $r^{2/3}$. Monotonicity of probability
norms gives the third-moment lower bound. These are unsigned
comparisons. No signed third-order inertial law is used.

## 6. Optimal directions and actual products

### A fixed decoder

On the distinguishing branches the phase reference makes the
signed speed readable. Fix an axis $j$ and choose one representative
$R$ per block on it with $Re=e_j$. Put $P_0=Rp$, $b'=Rb$.
With observed Fourier coefficients form

$$
 u_j=n^{1/3}\sum e_j\cdot L_{P_0},\qquad
 v_j=n^{1/3}\sum b'\cdot L_{P_0},\qquad
 C_j=\sqrt2\,\operatorname{Im}(u_j\bar v_j).
$$

Only the actual block contributes. At orientation $R$ the two
probes return $A x_1e^{i\alpha},e^{i\alpha}$, and at $-R$ both
are negated and conjugated. Consequently $C_j$ returns $c$ or
$-c$ as required for the chosen positive carrier. The true low
target is $i n^{2/3} C_j L_{n e_j}$. Computing it takes two real
multiplications to find the imaginary part and four to scale
the transverse complex components per axis. This is 18 products.

For the Galerkin low target use

$$
 Z_{n e_j}=i n\sum_{s=1,2}
 \left(\sum e_j\cdot L_{-sP_0}\right)
 \left(\sum L_{sP_0+ne_j}\right).
$$

Keep just the two transverse components of the second sum.
The marker is perpendicular to $e_j$. The conjugate orientation
requires no branch test. The twelve complex products need 36
real products, since the product of two complex numbers uses
the products of the real parts, the imaginary parts and the
two sums of parts. Both constructions vanish off the intended
branches. Repeating the computations per block for all the
remaining labels gives $O(n^3)$ real products. For $Y$ multiply
each possible passive coefficient by its block's extracted signed
speed. For $Z$ sum all allowed pairs of the four active and four
passive indices. No output needs the missing high modes as extra
input.

For calibration, use the common-branch decoder of
[the stationary shear example](STATIONARY_SHEAR.md), replacing
$\sqrt{346}$ by $D$ and $\sqrt{296}$ by $c$. In detail, for
each ordered $j\ne k$, normalize the $e_j$ components at
$60n e_k,120n e_k$ by $2n^{1/3}/D$. When occupied the results
are $w=\kappa e^{i\theta},z=\kappa e^{2i\theta}$ for a sign
$\kappa$ giving the carrier orientation. Recover it by
$\operatorname{Re}(w^2\bar z)$, zero when absent, at cost four
real products. Sum over $k$, then multiply the two complex
transverse components at $2n e_j$ by the result and
$i n^{2/3}c$. This costs $6\cdot4+3\cdot4=36$ products.
For $Z$ the common convolution at $2n e_j+60nh e_k$ takes
the product of the $e_j$ component at $60nh e_k$ and the
remaining-axis component at $2n e_j$, scaled by $2in$.
The 24 complex products cost 72. All common probes vanish
where needed on the other branches.

These explicit formulas show that both responses are determined
by the measured input. In a real arithmetic circuit, every output
is affine in the input and the list of scalar product-gate values,
by induction on the gates. Each charged product therefore adds
at most one nonlinear output direction, even if its result is
used repeatedly. All linear operations are free here, including
the long sums scanning the possible blocks.

### Sorting and rounding

Since the affine cross terms vanish, the minimum squared loss
numerator at width $d$ is the sum of all covariance eigenvalues
after the largest $d$. Indeed for any proposed span of the fixed
directions, project onto its orthogonal complement. There the
affine prediction cannot improve on zero. The response projection
onto the span is attainable by scalar features of the measured
input. Optimizing the span gives the ordered eigenvalue tail.
This reasoning also proves why full input cannot lower these
numbers.

Write $T$ for the total in Section 4, $a$ for the carrier power,
$H=T-a$, $w/M$ for the largest high eigenvalue, $B_0$ for the
additional common energy and $d_0$ for the common dimension.
When omitted both common quantities are zero. For the table and the two intervals the leading common
eigenvalues all occur in the sorted prefix needed for feasibility.
Even one omitted common eigenvalue exceeds the allowed loss. This
argument only refers to sorted minima. An arbitrary feasible
space can be tilted relative to the eigenspaces. After them use

$$
 d-d_0 =
 \begin{cases}
 \lceil 12(T-\epsilon(T+B_0))/a\rceil ,
       & H\le\epsilon(T+B_0),\\
 12+\lceil M(H-\epsilon(T+B_0))/w\rceil ,
       & H>\epsilon(T+B_0).
 \end{cases}                                                     \tag{3}
$$

The first numerator is positive and the extra count in the second
case is at most $2M$ for the stated tolerances. Substitution gives
the integer minima in Section 1. For the interval claims, the easy
losses 414 and 1100 after taking both leading sectors are below
the respective left-endpoint budgets. Even at $M/8$ extra high
directions the hard losses are at least $504-99/8$ for $Y$ and
$1280-164/8$ for $Z$, above the right-endpoint budgets.

## 7. The lagged measurement

Put $h=\pi e_1/(128n)$, $t=\tau n^{-2/3}$ and take the observation
$D=n^{1/3}(L(x+h,t)-L(x,0))$ on the same realization. Then

$$
 \mathbb E_+|D|^2-\mathbb E_-|D|^2\ \ge\ \tau^2/2000
 \qquad (0<|\tau|\le1/32).                                    \tag{4}
$$

The common branches cancel. Spatial homogeneity makes the terms
diagonal in Fourier space. On each passive pair the terms
odd in the speed vanish in expectation by $O\mapsto-O$.
The zero-lag difference is zero. For each positive wave
$k_j=jp+ne$, $0\le j\le3$, average the cosine of the displacement
phase over signed permutations. This gives
$f_j=\tfrac13\sum_i\cos(\pi(k_j)_i/(128n))$. The contribution
including the conjugate wave is the difference of
$4\mathbb E[B^2|y_{j-1}|^2 f_j(1-\cos(c\tau))]$, including branch
weights. The quadratic coefficient summed over the four pairs
is therefore
$$
 \frac{90}{4608}\mathbb E_p[f_0-f_1+f_2-f_3].
$$
The carrier has $f_0>11/12$. For $f_1$ the first argument
exceeds $\pi/3$ and the others give cosines at most one,
so $f_1\le5/6$. For $f_2$ the first cosine exceeds $-3/4$,
the second is positive and the third exceeds $3/4$, by bounding
the arguments above by $91\pi/128,54\pi/128,24\pi/128$
respectively. For $f_3$ the first argument is within $\pi/16$
of $\pi$ and the second between $\pi/2$ and $\pi$. Hence
$f_3\le1/24$. The alternating sum is at least $1/24$.
The remainder from $1-\cos v$ is bounded by $|v|^4/24$.
Using $c^2\le8$ and the total $Y$ powers of both laws bounds
the absolute remainder by
$(8/12)(2\cdot612/4608)\tau^4$. This proves (4).

There is no conflict with the matching one-site path laws.
At zero displacement all four weights become one and this
quadratic contrast vanishes. Measuring the time derivative at
spatially separated points also recovers the two different
$Y$ covariance spectra immediately.

## 8. Checking the claim

The observation is finite resolution even in the stationary
case. No full trajectory in the moving branches is assumed
band-limited. In a strictly finite Fourier support class the
zero-mean unforced Euler result of
[Kishimoto and Yoneda, Theorem 1.4](https://arxiv.org/pdf/2110.08039#page=6)
forces time independence. The construction here avoids that
hypothesis using the explicit high modes in (2). The hidden
energy in the moving branches can be comparable to
their measured energy. For the whole mixture the tail energy is
$O(n^{-2/3})$ by the uniform profile bounds and the absence of
unresolved modes on the steady branch. The construction supplies
no Navier–Stokes invariant law. The examples describe conditional
ensemble costs, without accounting for input access, mesh transport
or a physical clock.

Run `python3 -B checks/verify_stationary_filter.py` for the two
independent fourth-moment calculations, frequency and mask checks,
phase reference, sharp integer thresholds and lag margins.
`lean/core/FilterReversal.lean` treats the finite comparison
after the covariance calculation. The smooth extension, probabilistic
equalities, Fourier calculation and computational model require
the arguments above.
