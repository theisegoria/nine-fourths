# A resolved movie can be a translation of any picture

Use the normalized $2\pi$ torus in three dimensions. Let $P=P_K$
be the Fourier cutoff $\|k\|_\infty\le K$ and $T_a v(x)=v(x+a)$.
Write $H_K$ for the real space of solenoidal trigonometric polynomials
in that cube, including constants. For an unforced Euler field $U$ set

$$
 L=PU,\qquad Y=-\partial_t L=P N(U),\qquad Z=P N(L),
 \qquad N(v)=\mathbb P\operatorname{div}(v\otimes v)
$$

where $\mathbb P$ is Leray projection. Consider the tasks of
predicting $Y$ and evaluating $Z$ given $L$. Linear operations are
free, including Fourier transformations and fixed differentiations.

**Three results.**

1. For every $L_0\in H_K$ and $c\in\mathbb R^3$ there is a real smooth
   global solution with constant pressure and
   $L(t)=T_{-tc}L_0$. This includes every mean-free picture with any
   prescribed translation speed, even though the spatial mean of
   the full velocity must then be zero. The construction is linear in
   $(L_0,c)$ at time zero.
2. Among stationary homogeneous laws of these **measured** fields
   which are ergodic for spatial translations, the best predictor of
   $Y$ from $L$ is always linear. This statement uses
   continuously differentiable measured paths with a finite derivative
   second moment. It allows arbitrary pressure and
   hidden randomness. Conversely, every spatially ergodic measured law
   and any fixed drift can occur in the construction in item 1.
3. Even allowing the same entire space $H_K$ of inputs, the
   symmetric Galerkin vertex recovers order $K^3$ independent products
   on the pictures from item 1. The true projected update for fixed
   drift needs **zero** products. This distinction survives on every
   neighborhood of zero if the Galerkin calculation must be exact.

The first result has an energy cost. The last section bounds that cost
from below for a large set of inputs. The finite support is a condition
on the measurement. The constructed **full** fields are smooth and
generally have infinite Fourier support.

## 1. Exact interpolation by disjoint tubes

We use the disjoint straight tubes of
[Daneri and Székelyhidi, §2.3, (2.21)–(2.22)](https://arxiv.org/pdf/1603.09714#page=9).
There they prescribe a spatial average of a quadratic stress.
Here the constraints are finitely many Fourier coefficients of the
velocity, including its mean.

For an integer vector $q\ne0$ with relatively prime coordinates let
$\pi_q$ denote quotient by the periodic lines in direction $q$.
The quotient is a two-torus with characters indexed by
$k\in\mathbb Z^3$ perpendicular to $q$. Indeed, complete $q$ to a
unimodular basis and drop that coordinate. Normalized torus volume
pushes forward to normalized quotient volume. For a
real function $f$ on the quotient, $q f(\pi_q x)$ is a solenoidal
pressureless steady flow.

**Interpolation lemma.** For any finite symmetric subset of those
characters, arbitrary Hermitian scalar Fourier data can be prescribed
by a real smooth $f$ supported inside any given nonempty open patch
of the quotient. The right inverse can be chosen real linear.

Take the real test functions consisting of $1$ if requested, and the
cosines and sines of one of each pair of nonzero opposite frequencies.
Choose a nonnegative smooth bump $b$ supported inside the patch and
positive on a smaller open set. The Gram matrix

$$
 G_{ij}=\int b\,\phi_i\phi_j
$$

is positive definite. A combination of the test functions vanishing on
the open set vanishes everywhere by analyticity and then has all
coefficients zero by orthogonality. For Fourier convention
$\widehat f_k=\int f(x)e^{-ik\cdot x}\,dx$, form the real moment
vector $m$ using the requested constant and the real and **negative**
imaginary parts. The formula $f=b\sum_j(G^{-1}m)_j\phi_j$ works.
There is no claim of good conditioning for a small patch.

**Simultaneous construction.** For every nonzero pair $\pm k$ in
the cube choose two independent primitive integer directions spanning
$k^\perp$. For example cross $k$ with a nonparallel coordinate vector,
cross $k$ with the result and divide each by its content. Include
three coordinate directions for the mean. Use the finite union of
these directions, identifying opposites.

Choose one affine circle in each direction with all circles disjoint.
For a new direction $q$, the translations making its circle meet one
fixed earlier circle lie on a translate of the sum of two rational
lines modulo the period lattice. That set has dimension at most two
and volume zero. The finite union cannot exhaust the three-torus.
Positive minimum distance now gives disjoint open tubes, each the
preimage of a nonempty open quotient patch.

Decompose each prescribed Fourier vector of $W\in H_K$ linearly in
its chosen directions, using conjugate decompositions for $-k$.
Decompose the mean along the coordinate axes. For each $q$ prescribe
its scalar contributions, **including zeros at every other retained
frequency perpendicular to it**. Frequencies off that plane vanish
by translation invariance along $q$. The interpolation lemma gives

$$
 E W=\sum_q q f_q(\pi_q x),\qquad P E W=W.                     \tag{1}
$$

The resulting $E$ is a fixed real linear operator at this $K$.
The supports are disjoint and every summand is constant on its own
flow lines. Hence $(E W\cdot\nabla)E W=0$. Even
$(E W\cdot\nabla)E W'=0$ for *different* $W,W'$, since the tubes
and directions are fixed. Thus the image is a common linear subspace
on which all these advection products vanish.

Write $W=L_0-c$ and apply the Galilean transformation

$$
 U(t,x)=c+E(L_0-c)(x-tc).                                     \tag{2}
$$

Direct differentiation cancels the transport by $c$. The full spatial
mean is the mean of $L_0$, and $P U=T_{-tc}L_0$ exactly. The solution
for $c=0$ is steady. For any $c$ its measured target is
$Y=(c\cdot\nabla)L$, with positive sign. The same identity holds
before projection. Each Fourier coefficient moves by a phase, with
zero real modal work and zero real flux through every cutoff.

**Randomization.** Draw $(L_0,c)$ with any joint law and independently
$a$ uniform on the torus. Apply $T_a$ to (2). The full law is spatially
homogeneous and stationary, including all multi-time distributions,
since a time shift changes $a$ by a fixed translation conditional on
$(L_0,c)$. If the original joint law is invariant under
$(L_0,c)\mapsto(T_b L_0,c)$, the measured joint snapshot law is
preserved. In particular a translation-invariant speed rule based on
$L_0$ still applies to the measured snapshot. The operator $E$ need
not be translation equivariant.

## 2. What one spatial orbit forces

Suppose $L(t)$ is an $H_K$-valued process with almost surely $C^1$
paths. Its law on paths is homogeneous under $T_a$ and stationary
in time. Suppose its snapshot law is ergodic for the **spatial**
translation group and $\mathbb E\|Y\|^2<\infty$. The assumptions
hold, for example, for a smooth stationary homogeneous Euler law
ergodic under spatial translations, with the indicated moment.
A projection of such a spatially ergodic law remains spatially
ergodic by pulling back invariant events.

### The tangent observation

As in [the single-orbit calculation](FOUR_FIFTHS_RECORD.md#1-what-is-measured),
the snapshot law is uniform on a single compact orbit
$\mathcal O=\{T_a v\}$ for some $v\in H_K$. Indeed the orbit
average of each bounded continuous function is invariant and
equals the law average almost surely. Use a countable determining
family and select a point in the intersection. Stationarity at
rational times and continuity now put the *whole path* in this same
closed orbit almost surely.

At every time there exists a unique vector $c_*$ in the real span
$S$ of the occupied frequencies such that

$$
 Y_k=i(k\cdot c_*) L_k.                                        \tag{3}
$$

To see this, take a basis $k_1,\ldots,k_s$ of $S$ from the occupied
list. At each mode $L_k$ differs from $v_k$ by a scalar phase
$\rho_k(t)$, recoverable using $v_k^*L_k/|v_k|^2$. The phases are
$C^1$. Specify $k_j\cdot c_*=i\dot\rho_{k_j}/\rho_{k_j}$.
For any other occupied mode choose integers $r>0,r_j$ with
$r k=\sum r_jk_j$. On the orbit $\rho_k^r=\prod \rho_{k_j}^{r_j}$.
Logarithmic differentiation proves (3), without a global choice of
phase lift. When $S=0$ take $c_*=0$. The vector $c_*$ is a measurable
translation-invariant function of the pair $(L,Y)$. Its second
moment is finite by the fixed nonzero moduli at the basis modes.

### Exact prediction limit

For any bounded functions $b,f$, homogeneity gives
$\mathbb E[b(c_*)f(L)]=\mathbb E[b(c_*)\int f(T_aL)\,da]$.
The integral is constant on the orbit. Thus $c_*$ and $L$ are
independent. The conditional mean and irreducible squared error are

$$
 \mathbb E[Y\mid L]=(\bar c\cdot\nabla)L,\qquad
 \inf_g\mathbb E\|Y-g(L)\|^2
   =\sum_k |v_k|^2 k^\top\operatorname{Cov}(c_*)k,\qquad
 \bar c=\mathbb E c_*.                                         \tag{4}
$$

Use (3), Parseval and orthogonality of conditional expectation.
The infimum includes every measurable predictor. An attainable RMS
tolerance therefore costs zero charged products. Any smaller error
is impossible. Both alternatives occur by (2), taking the speed
fixed or an independent random vector.

If $Y$ is determined by $L$, then $c_*$ is deterministic.
Stationarity and continuity extend the same constant to all times
almost surely. The measured path is $T_{-t\bar c} L(0)$. When the
*full* smooth spatial law is ergodic, the full path itself is a
translation with a deterministic speed for autonomous Euler. To see
this, use the same compact-orbit argument in the space of smooth
fields and take a finite frequency basis for the entire support.
Now $\partial_t U=-N(U)$ is a function of $U$, so the invariance
of $c_*$ makes it constant by ergodicity. This last conclusion
does not require a pressureless solution.

A mixture of spatial orbits changes (4). The conditional mean of the
speed may depend on the orbit, so the optimal multiplier can depend
nonlinearly on the observed picture. Even arbitrarily rich measured
snapshots need not disclose which rule governs the speed. In a
stationary law this is a distinction between spatial ergodicity and
a mixture of invariant classes. Neither statement asserts time
ergodicity or fast mixing.

## 3. The matrix test survives on projected data

For $u,v\in H_K$ the [Workshop vertex](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/lean/mathlib/Whole/RecordFourier.lean#L56-L62)
uses both cross terms, so

$$
 V_K(u,v)=Z(u+v)-Z(u)-Z(v),\qquad V_K(u,u)=2 Z(u).               \tag{5}
$$

Here $Z(w)=P N(w)$ for a picture $w$. Take $c=0$ in (2). Every
$u,v,u+v$ occurs as a picture even in a **single linear family** of
smooth steady solutions. On these solutions the actual cross terms
vanish identically before projection, by (1). Taking the vertex after
projection instead gives the full map (5). In particular the
[finite comparison](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/lean/mathlib/Whole/RecordMatch.lean#L379-L412)
gives

$$
 D_{q(K)}\preceq V_K\preceq D_{6(3K+1)^3},\qquad
 q(K)=(2\lfloor(K-1)/4\rfloor+1)(2\lfloor K/2\rfloor+1)
             2\lfloor K/2\rfloor \ge K^3/8\quad(K\ge2).
$$

$D_d$ means $d$ independent products. The relation allows arbitrary
real linear maps on both inputs and the output. The lower encoders
there also work with zero spatial mean. Their unmasked spectra vanish
on the whole zero-vertical plane by
[the retained-plane condition](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/lean/mathlib/Whole/RecordMatch.lean#L215-L233).
The mask shifts only the first coordinate. The divergence output
always has mean zero. Thus using the mean-free subspace retains
the same bounds.

A circuit for $Z$ on the entire space with $g$ binary real products
and free affine maps has a homogeneous quadratic part in the span
of $g$ fixed products of linear forms. At each gate the new quadratic
term is the product of the two linear parts plus a linear combination
of earlier quadratic parts. The output is affine in inputs and gate
values. Polarizing the quadratic part therefore gives a bilinear
decomposition of $V_K$ with at most $2g$ terms. Since the output
span of $D_{q(K)}$ has dimension $q(K)$, necessarily
$2g\ge q(K)$. The six-probe upper bound on $V_K$ gives one on
$Z$ by (5). This proves exact complexity $\Theta(K^3)$.
The same polynomial identity argument works for exactness on an
open set or almost surely under a full-support law by continuity.
The energy amplification of $E$ does not prevent lifting a small
open ball at any fixed $K$, since a linear map from a finite-dimensional
space to smooth fields is bounded in every fixed smooth norm.

Thus full support and exact realizability of the records do not make
the cost of the Galerkin vertex a lower bound on the cost of the
actual evolution of those records. For that inference one would need
a **dynamical** condition connecting the two maps. An exact
commutation $P N(U)=P N(P U)$ on the encoded inputs would suffice.
The construction forces the opposite behavior. With the external
rank exponent and cutoff used in
[Resolved side](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/docs/RESOLVED_SIDE.md),
the matrix side on the pictures has logarithmic exponent one in the
specified Reynolds parameter even on this steady family. The family
does not itself generate that cutoff or a turbulent flux.

## 4. What an unseen translation costs in kinetic energy

These lower bounds apply even to **other** pressureless realizations
on an open time interval. Norms use normalized volume. Energy here
is squared velocity, twice kinetic energy. Constants are absolute.

**Ballistic test.** Let $W=U(0)-c$ and suppose the measured movie
is $T_{-tc}L_0$ on an interval containing zero. For each retained
$k\ne0$,

$$
 (L_0)_k=\int_{\{k\cdot W=0\}} W(x)e^{-ik\cdot x}\,dx.          \tag{6}
$$

Indeed in the frame with velocity $c$, particles follow $x+tW(x)$.
Volume preservation expresses this coefficient as
$\int W(x)e^{-ik\cdot x-it k\cdot W(x)}dx$. It is constant on the
interval, hence on the real line by analyticity in $t$ of this
integral for bounded $W$. Average over long times and apply dominated
convergence. No stationarity is needed. Compare
[the spectral formula](STATIONARY_RIGIDITY.md#1-the-spectral-argument).

### A plane with large energy

Write $k=(1,y)$ with $y\in\{-K,\ldots,K\}^2$. For each such $k$
fix a real unit $t_y\perp k,e_1$ (any such direction at $y=0$).
Let $g_y$ be the two real coordinates of the coefficient of $L_0$
along $t_y$ in the orthonormal basis
$\sqrt2\cos(k\cdot x),\sqrt2\sin(k\cdot x)$.
Suppose the $g_y$ are independent standard two-dimensional Gaussians.
No restriction is needed on the remaining coordinates for the first
bound. For all large $K$, with probability tending to one, **every**
pressureless realization and every drift satisfy

$$
 \|U(0)-c\|_2^2\ \gtrsim\ \frac{K^{7/2}}{\log K}.               \tag{7}
$$

If $U(0)$ is mean-free, subtract $|c|^2$ to bound $\|U(0)\|_2^2$.
For the distribution with independent standard quadratures per
polarization divided by $|k_1|$ on all $k_1>0$ and bounded mean
power per static quadrature, the expected measured squared norm is
$\Theta(K^2)$ by summing $j^{-2}$. Hence (7) costs a factor at least
of order $K^{3/2}/\log K$ in **expected** energy for drifts with
bounded mean square.

**Sparse weighted lines.** Put $M=\lfloor\sqrt K/16\rfloor$ for
$K\ge256$. Delete points $y$ satisfying

$$
 r\cdot y=h,\qquad
 r\in\mathbb Z^2\text{ primitive},\quad
 1\le m=\|r\|_\infty\le M,\qquad h\in\mathbb Z,\quad h^2\le m M.
$$

For each $m$ there are at most $8m$ choices of $r$, at most
$3\sqrt{m M}$ choices of integer $h$, and at most $1+2K/m\le3K/m$
points per line, since the primitive step has maximum norm $m$.
At most $72 K M^2$ points are deleted, leaving a set $S$ of at least
$3K^2$ points. For every unit vector $v\in\mathbb R^3$,

$$
 \sum_{\substack{y\in S\\(1,y)\cdot v=0}} |v\cdot t_y|^2
 \ \le\ 6K/M .                                                  \tag{8}
$$

Indeed zero or one point is immediate. With two distinct points the
line has primitive integer normal $r$ and integer offset $h$.
Thus $v=\pm(-h,r)/\sqrt{h^2+|r|^2}$. For $m>M$ use the count
$1+2K/m$ alone. Otherwise the remaining line has $h^2>mM$, and
$|v\cdot t_y|^2\le |r|^2/h^2\le 2m/M$. This proves (8).
Suppressing the axial component with the choice of $t_y$ is crucial.

**Gaussian test.** Let $\Phi_y$ denote the real pair of basis functions
above. For fixed $x$ and unit $v$ put

$$
 B(x,v)=\sum_{\substack{y\in S\\(1,y)\cdot v=0}}
              (v\cdot t_y)(g_y\cdot\Phi_y(x)).
$$

This is centered Gaussian of variance at most $12K/M$ by (8).
Whenever two or more points occur, the set of candidate directions
up to sign has size at most $|S|^2$. In the one-point case bound the
absolute value by $|g_y\cdot\Phi_y(x)|$, of variance two before taking
absolute value. Write $B_*(x)$ for the maximum of these finitely many
absolute values. The standard Gaussian tail bound and the union bound
give

$$
 \Pr(B_*(x)>s)\le 2(|S|^2+|S|) \exp[-s^2 M/(24K)] .
$$

The estimate is uniform in $x$. By integrating this tail,
$\mathbb E\int(B_*^2-240(K/M)\log K)_+\,dx=o(1)$.
Markov's inequality then gives
$\int B_*^2\lesssim (K/M)\log K$ with probability tending to one.
At the same time $\sum_S |g_y|^2\ge |S|$ with probability tending
to one by the mean and variance of the sum. Pair (6) against these
same observed coordinates. On $W\ne0$ set $v(x)=W(x)/|W(x)|$,
and use any unit vector elsewhere. We obtain

$$
 \sum_S |g_y|^2
   =\int |W(x)|\,B(x,v(x))\,dx
   \le \|W\|_2\,\|B_*\|_2 .
$$

This implies (7), without any independence between the field and
its selected directions. The event is determined by the measured data.

**No logarithmic loss for affine lifts.** Suppose $W(x)$ is affine
in the Gaussian list $(g_y)$ conditional on independent auxiliary
variables. Fix these variables and $x$. Every event
$(1,y)\cdot W(x)=0$ has conditional probability zero or one, since
it is the vanishing of an affine form of a nonsingular Gaussian.
For a nonzero affine vector map, form $F_x$ by summing
$t_y(g_y\cdot\Phi_y(x))$ just on the sure events. Let $V_x$ span
the image of the affine map, including its offset. Every included
$(1,y)$ annihilates $V_x$. In an orthonormal basis of $V_x$, (8)
in each direction gives
$\mathbb E|\operatorname{proj}_{V_x}F_x|^2\le36K/M$.
For the zero map use zero. By Fubini and Cauchy–Schwarz in the
joint law and space norm, the same pairing now yields

$$
 2|S|\le (\mathbb E\|W\|_2^2)^{1/2}(36K/M)^{1/2},\qquad
 \mathbb E\|W\|_2^2\gtrsim K^{7/2}.                             \tag{9}
$$

The construction (2) meets this affine condition when the speed
depends only on independent static coordinates. Independent uniform
translation preserves the calculation, by conditioning on the shift
and rotating each Gaussian pair. These are large-$K$ lower bounds
on one type of extension. They give no well-conditioned realization
and no norm restriction on arbitrary turbulent flows.

## Reproduction

Run `python3 -B checks/verify_translation_orbits.py` for the
Fourier direction, Gram, orbit tangent, conditional risk, weighted
resonance and polarization checks. The discrete Gram example uses
a positive weight on a finite set. It does not test continuum
smoothness or extrapolate a condition number. The continuum
interpolation, ergodicity argument and asymptotic energy inequalities
are written proofs. [A full-density experiment](ORBIT_COST.md)
uses (2) and (9) to exhibit exactly what can change under a mixture of
orbits. Its differentiating measurements concern resolved sites.
