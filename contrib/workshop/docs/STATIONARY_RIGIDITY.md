# When a stationary pressureless Euler law can move

Under unforced incompressible Euler with **zero pressure gradient** on
the torus, a time-stationary law of spatially real analytic, samplewise
mean-free velocities is concentrated on steady solutions. In three
dimensions there is an exact smooth alternative. On almost every sample of a
stationary law, each moving region carries a shear translated at
constant speed. A nonzero temporal frequency of a
spatial Fourier mode on such a sample requires an open plateau of
the corresponding velocity component.

The analytic conclusion uses a short spectral argument. The smooth
classification and quantitative bounds below explain why replacing
analyticity by smoothness changes the result and how to test the
zero-pressure-gradient assumption over a finite time interval.

## 1. The spectral argument

Use normalized Haar volume on $\mathbb T^d=(\mathbb R/2\pi\mathbb Z)^d$.
Consider classical pressureless solutions
$\partial_tu+(u\cdot\nabla)u=0$ with $\nabla\cdot u=0$. Write
$U=u(0)$ and $u_k(t)=\int u(t,x)e^{-i k\cdot x}\,dx$.
Stationarity means that the law of the **whole field** is the same
at every time. It suffices that this hold for $t\ge0$. We assume
measurable random fields with the stated spatial regularity. We do
not assume spatial homogeneity, ergodicity or bounded ensemble moments.

The volume-preserving particle map is $F_t(x)=x+tU(x)$ and
$u(t,F_t(x))=U(x)$. For any $k\in\mathbb Z^d$ define the finite
complex vector measure

$$
 \mu_k(B)=\int_{\{k\cdot U\in B\}} U(x)e^{-i k\cdot x}\,dx.
$$

Then

$$
 u_k(t)=\int e^{-it\omega}\,d\mu_k(\omega),\qquad
 \mu_k[u(t)](d\omega)=e^{-it\omega}\mu_k[U](d\omega).        \tag{1}
$$

In particular $M=\|U\|_2$ is conserved and $|\mu_k|(\mathbb R)\le M$.

**Analytic rigidity.** Suppose $U$ is real analytic almost surely
and $\int U=0$ almost surely. For each $k$, either $k\cdot U$
is identically zero or every level set has volume zero, by
[the real analytic zero-set theorem](https://arxiv.org/abs/1512.07276).
In the first case $u_k(t)$ is constant. In the second case $\mu_k$
has no atoms. The continuous-time Wiener identity is

$$
 \lim_{T\to\infty} \frac1T\int_0^T |u_k(t)|^2\,dt
       = \sum_{\omega}|\mu_k(\{\omega\})|^2.                 \tag{2}
$$

Indeed the time average of $e^{-it(\omega-\omega')}$ is bounded
by one and tends to the diagonal indicator. Apply Fubini and
dominated convergence against the product measures for each
component. See also [Lampart, Theorem 3.61](https://www.mathematik.uni-muenchen.de/~lampart/FA2_WS19_Lampart_week9.pdf#page=58).

The event that $k\cdot U$ is nonconstant is invariant, since
the velocity is transported. Multiply (2) by its indicator and by
$\mathbf1_{\{M\le R\}}$. By stationarity the expectation of the
left time average before taking the limit equals the corresponding
expectation at zero. Dominated convergence makes it zero in the
limit. Hence on the nonconstant event $u_k(0)=0$ almost surely.
Apply the same argument at all nonnegative rational times and use continuity,
then exhaust integer $R$ and all $k$. Every mode is constant in
time almost surely. This proves the claim.

The same proof works if nonconstant projections have atomless
level distributions. With a random nonzero spatial mean $\bar U$,
apply it after subtracting the mean and translating by $t\bar U$
in each sample. The centered field need not be stationary, but its
Fourier **magnitudes** for $k\ne0$ are unchanged and the invariant
events above are still available. The conclusion is a steady
profile in that sample's moving frame. Mean zero only in expectation
does not remove this drift.

### An exact criterion without analyticity

In any dimension, under stationarity all $\mu_k$ are almost surely
purely atomic. In fact split each $\mu_k$ into its atomic part and
the remaining continuous measure $\mu_k^c$. The split commutes
with the modulation in (1). For measurability, one may obtain
$\mu_k(\{s\})$ as the limit of masses of shrinking closed intervals,
jointly measurable in $U,s$. Restrict $\mu_k$ to
$\{s:|\mu_k(\{s\})|=0\}$ to obtain $\mu_k^c$.
Thus $\widehat{\mu_k^c}(t)$ is the total mass of the continuous
part formed from the current velocity. Repeat (2) and the energy
truncation on this observable. Its transform vanishes at every
nonnegative rational time almost surely, hence at every nonnegative
time by continuity.
Uniqueness of Fourier transforms gives $\mu_k^c=0$. Here each
measure is compactly supported, so uniqueness also follows by
polynomial approximation using derivatives at zero.

Consequently a sample in this full-probability set is steady
**if and only if** for every $k$ and every $\omega\ne0$,

$$
       \int_{\{k\cdot U=\omega\}} U(x)e^{-ik\cdot x}\,dx=0.   \tag{3}
$$

A level of positive volume can have zero vector Fourier weight.
The criterion concerns the signed vector weights themselves.
In three dimensions the next argument reduces every nonzero
weight to open regions, even for smooth functions with level sets
of positive volume and empty interior.

## 2. Continuously differentiable stationary laws in three dimensions

Here assume at least $C^1$ spatial regularity and samplewise mean
zero. The following statements hold almost surely for a stationary
law. Use $A=DU$ as the Jacobian acting on column vectors and
$B=AU=(U\cdot\nabla)U$.

1. $A^2=0$ pointwise. In particular $\operatorname{rank}A\le1$.
2. On each connected component $\Omega$ of $\{B\ne0\}$ there
   are a primitive integer vector $q\ne0$, a constant vector $c$
   and a scalar profile $g$ such that
   $U=c+qg$, $q\cdot\nabla g=0$. The region is invariant under
   translations along $q$. At time $t$ it occupies $\Omega+tc$
   with profile $c+qg(x-tc)$ there.
3. The complement at time $t$ is the image under $F_t$ of
   $\{B=0\}$. Its convective term vanishes. The nonzero temporal frequencies
   of mode $k$ come from components with
   $k\cdot q=0$ and $\omega=k\cdot c\ne0$. In particular
   $k\cdot U=\omega$ on the entire corresponding open component.

Thus the absence of a **nonzero open plateau** of any $k\cdot U$
already forces steadiness. This condition is weaker than excluding
positive-volume level sets. Exact steadiness is given by (3), or
equivalently by $\{B\ne0\}$ being empty. The regions in item 2
may be countably many. No finite partition or single common
translation speed is assumed.

### Proof of the differential restrictions

The identities $\det(I+tA)=1$ and
$Du(t,F_t(x))=A(I+tA)^{-1}$ follow from volume preservation
and differentiating the particle formula. In particular $A$ is
nilpotent, and in three dimensions

$$
               Du(t,F_t(x))=A(x)-tA(x)^2.                   \tag{4}
$$

This classical computation is [Drivas and Elgindi, Theorem 6.1](https://ems.press/content/serial-article-files/37045#page=82),
which credits Serfati and Yudovich. The pressureless solution
extends to all real times. Indeed $\det(I+tA)=1$ for all $t$
as a polynomial identity. The map $F_t$ is a local diffeomorphism
of the compact torus, globally one-to-one by its degree one
and positive Jacobian. These formulas determine its solution.

If $A^2$ is nonzero anywhere, (4) forces $\|Du(t)\|_\infty$
to tend to infinity. Stationarity rules this out without a moment
assumption. For every $R$, Fatou's lemma along the positive integers
bounds the probability of that divergence event by
$\Pr(\|DU\|_\infty>R)$. Send $R$ to infinity.

We can recover an additional line invariance directly under $C^1$
regularity. Put $W_t=(u(t),Du(t))$. Then
$W_t(F_t(x))=W_0(x)$, where $F_t(x)=x+tU(x)$.
Let $\omega_H$ denote the spatial uniform modulus of continuity of $H$.
For a fixed vector $v$ and integer $m>0$,

$$
 \sup_x |F_m(x+v/m)-F_m(x)-A(x)v|
 \le \delta_m:=|v|/m+|v|\,\omega_A(|v|/m)\longrightarrow0 .
$$

Use consistent lifts. Since $F_m$ is onto,

$$
 R(W_m):=\sup_z |W_m(z+Du(m,z)v)-W_m(z)|
 \le \omega_{W_m}(\delta_m)+\omega_{W_0}(|v|/m).
$$

For each $\eta,h>0$ the probability that the first term exceeds
$\eta$ is at most $\Pr(\delta_m>h)+\Pr(\omega_{W_0}(h)>\eta)$ by
stationarity, with no independence needed. First send $m$ to infinity,
then $h$ to zero. Thus $R(W_m)\to0$ in probability. Its law is fixed,
so $R(W_0)=0$ almost surely. Take countably many rational $v$ and
extend by continuity. Both $U$ and $A$ are constant on every full
line through $x$ in $\operatorname{im}A(x)$.

For comparison, with $C^2$ regularity there is a short local proof.
Write $H=D^2U$. Since $Du(t,F_t(x))=A(x)$ now, differentiation
in a direction $v$ gives

$$
         D^2u(t,F_t(x))[v,w]=H(x)[v-tA(x)v,w].
$$

The same divergence argument forces
$H(x)[A(x)v,w]=0$ for every $x,v,w$. This step uses second
derivatives. In particular both $A$ and $U$ are constant on
every straight line through $x$ in a direction in $\operatorname{im} A(x)$.
To see this, solve $x'(s)=A(x(s))v$ for fixed $v$.
The derivative of $A$ on that curve vanishes by the Hessian
identity and the derivative of $U$ is $A^2v=0$.
The curve exists for all $s$ by compactness and is precisely
the claimed straight line.

### Why the moving directions are rational

At a point where $A\ne0$ its image is a line. If the line does
not have a rational direction, its closure modulo the period
lattice is either the whole three-torus or a two-torus with
primitive integer normal $p$. This is the continuous version of
[Kronecker's theorem](https://encyclopediaofmath.org/wiki/Kronecker_theorem).
For a direct proof, averaging each character along the line
keeps exactly those integer characters orthogonal to its direction.
The time averages therefore converge weakly to Haar probability
on the indicated subtorus by trigonometric approximation. An
irrational line in dimension three has at most one independent
integer normal. The full-torus case would make $U$ constant
despite $A\ne0$.

In the two-torus case $A$ and $U$ are constant on its affine
translate through $x$. Every other nonzero image line must be
parallel to that plane. Otherwise its straight trajectory
intersects the plane, where the constant Jacobian on the line
must agree with the plane's Jacobian, a contradiction. Thus
$D(p\cdot U)=0$ globally, so $p\cdot U=0$ by the sample mean.
On the plane $A$ kills both tangent directions, hence $A(x)U(x)=0$.
An irrational image line is therefore impossible on $\{B\ne0\}$.

On each connected component of that open set the image line
varies continuously in the projective plane and takes values
in a countable set. It is constant, since a connected subset of
a metric space containing two points has uncountably many distances
from one of them. Take its primitive integer direction $q$.
The projection of $U$ orthogonal to $q$ is constant there, giving
$c$ and $g$. Since $U,A$ are constant on the whole $q$-line,
so is $B$, and the whole line remains in the same component.
The formula for $F_t$ now proves item 2, since the shift by
$tqg$ is a translation on each such line.

### The zero set and the exact Fourier weights

The transported convective term satisfies
$(Du\,u)(t,F_t(x))=B(x)$ by (4). Thus the zero set travels
as a set of particles. It need not stay fixed in space. For example
the critical points of a translated sinusoidal profile also move.
Nevertheless the convective term gives the exact identity of measures

$$
 (k\cdot U)_*(B(x)e^{-ik\cdot x}\,dx)=i\omega\,\mu_k(d\omega).
                                                                  \tag{5}
$$

Indeed taking Fourier transforms in $\omega$ gives the $k$th
coefficient of the transported convective term on the left and
$-\partial_t u_k(t)$ on the right. Apply uniqueness as before.
The left side receives no contribution from $\{B=0\}$.
On each moving component the integrand apart from the character
is invariant under translation along $q$. If $k\cdot q\ne0$,
averaging that character along the line kills the entire component.
Otherwise $k\cdot U=k\cdot c$ throughout the component. Hence
for every $\omega\ne0$,

$$
 i\omega\mu_k(\{\omega\})=
  \sum_{\Omega:\ k\cdot q_\Omega=0,\ k\cdot c_\Omega=\omega}
             \int_\Omega B(x)e^{-ik\cdot x}\,dx .           \tag{6}
$$

The series converges absolutely by disjointness and integrability.
This proves item 3 and the assertion about open plateaus. It also
specifies precisely which cancellations matter in (3).

### Stationarity, periodicity and mixing

Every such sample has a uniformly almost periodic velocity in time
in the spatial $L^2$ norm. Indeed each $u_k(t)$ has an absolutely
convergent exponential series by (1) and the atomic conclusion.
The Fourier tail of the field is uniformly small in $L^2$ since
(4) bounds the gradient for all $t$. Thus the field is a uniform
limit in that norm of finite trigonometric sums with real time
frequencies. The frequencies may depend on the sample. This
argument alone gives no common recurrence time over a mixture.

If the time-stationary law is also ergodic, the positive finite
measures $|\mu_k|$ are deterministic almost surely. They are
invariant by (1), and their values on a countable determining family
of intervals suffice. A moving ergodic law then has some fixed
$k,\omega\ne0$ with $\mu_k(\{\omega\})\ne0$ almost surely.
The modulus of each component is also invariant. Take a nonzero
component and divide by its constant modulus.
Equation (1) gives a bounded nonconstant eigenfunction of time
translation, excluding weak mixing. If all samples are steady,
ergodicity forces a point mass. In particular there is no
nontrivial weakly mixing law under these hypotheses. This last
argument uses only (1) and the atomic conclusion and hence works
in all dimensions.

### Two checks on the hypotheses

Take smooth periodic real functions $f,g$ with $f$ of mean zero,
$f=c\ne0$ on an open interval, and $g\ne0$ supported inside it.
A normalized smooth bump away from the interval can correct
the mean of the constant $c$. On the three-torus set

$$
      u(t,x,y,z)=(0,f(x),g(x)\cos(y-ct+\Theta)).
$$

The divergence is zero, the spatial mean vanishes and the two
terms in the third Euler equation sum to
$(c-f)g\sin(y-ct+\Theta)=0$. A uniform phase $\Theta$ makes
the law stationary, and every sample moves. One can also translate
$x$ uniformly to obtain spatial homogeneity. Taking $g=0$ gives
a steady law with the very same nonzero plateau of $f$. Without
samplewise centering even analytic moving examples are possible
by taking $f=c$ and $g=1$ with uniform phase.

The irrational image direction excluded on $\{B\ne0\}$ may occur on
the steady set. The stationary field $(0,\sin x,\sqrt2\sin x)$ has
this feature wherever $\cos x\ne0$. Adding a nonzero constant first
component and translating the profile accordingly gives a moving
solution with the same irrational image. Its uniformly translated law
is stationary, with nonzero sample mean.

There is an exact elementary converse within this shear family.
The general uncut passive advection is
$g(x)\cos(y-t f(x)+\Theta)$. In (4) the only possibly nonzero
entry of $A^2$ is $-f'(x)g(x)\sin(y+\Theta)$ in position $(3,1)$.
Thus stationarity requires $f'g=0$. Equivalently $f$ is constant
on each component of $\{g\ne0\}$. Conversely, to realize those
profiles in a stationary law, **translate the whole initial
passive profile by the flow and take its orbit closure**, as
explained next. A single uniform common phase need not suffice
for different speeds.

For each component give the initial cosine there the phase
$-c_j t$ where $c_j$ is its speed. All spatial derivatives of
the evolving field are bounded uniformly in time. On each open
component this follows by constant translation. On the boundary
it follows by continuity from the open components, and inside
the zero set the passive profile is zero. The orbit is therefore
precompact in the smooth topology by successive compact
embeddings and a diagonal subsequence. Averaging its time shifts
over $[0,T]$ and taking a weak limit on the compact closure
gives an invariant law, since a fixed shift changes each bounded
time average by $O(1/T)$. All samples preserve the pointwise
modulus of the first passive harmonic, and its frequency on
each component. This argument handles accumulating intervals
without imposing unrelated random phases across their boundaries.

## 3. Finite observation time and a pressure error budget

This section allows a nonzero pressure gradient. Assume smooth
unforced incompressible Euler on $0\le t\le T+\ell$, with $T,\ell>0$.
All quantities below can be measured pathwise before taking ensemble
averages. Put $P(t)=\|\nabla p(t)\|_2$ and retain $M=\|U\|_2$.
The ballistic comparison

$$
 b_k(t)=\int U(x)e^{-ik\cdot(x+tU(x))}\,dx
$$

uses the actual initial field. It is well-defined even when
$x+tU(x)$ is not invertible. For the actual particle map $\Phi_t$,

$$
\begin{aligned}
 \|u(t,\Phi_t)-U\|_2&\le\int_0^t P(s)\,ds,\\
 \|\Phi_t-\mathrm{id}-tU\|_2&\le\int_0^t(t-s)P(s)\,ds,\\
 |u_k(t)-b_k(t)|&\le E_k(t)
     :=\int_0^t[1+|k|M(t-s)]P(s)\,ds .                     \tag{7}
\end{aligned}
$$

Use consistent lifts for the displacement. The first two estimates
follow by integrating particle acceleration twice, using volume
preservation and Minkowski's inequality. For the third, compare
the Fourier integrals in particle coordinates and use
$|e^{i a}-e^{i b}|\le|a-b|$ and Cauchy–Schwarz.

### A finite-lag obstruction

Define the normalized triangular average

$$
 \mathcal A_T f=\frac2T\int_0^T
       (1-|2t/T-1|)\,f(t)\,dt
$$

and the weighted positive measure
$\sigma_{k,\ell}=|e^{-i\ell\omega}-1|\,|\mu_k|$.
For prescribed $\ell$ define the squared increment discrepancy

$$
 \Delta_{k,\ell,T}=
 \left|\mathbb E|u_k(\ell)-u_k(0)|^2
  -\mathcal A_T\mathbb E|u_k(t+\ell)-u_k(t)|^2\right|.
$$

It vanishes for a stationary process. The two-time requirement
matters here. The one-time marginals of a deterministic autonomous
smooth Euler flow determine the forward solution whenever it is
unique. In other settings equality of isolated one-time energies
does not imply equality of lag laws.

For any finite positive measure $\sigma$ set

$$
 Q_\sigma(h)=\sup_y\sigma([y-h,y+h]),\qquad
 R_T(\sigma)=\iint
   \operatorname{sinc}^2\!\left(\frac T4(\omega-\omega')\right)
                      d\sigma(\omega)\,d\sigma(\omega'),
$$

where $\operatorname{sinc}(x)=\sin(x)/x$ with value one at zero.
Then

$$
\begin{aligned}
 \big(\mathbb E|u_k(\ell)-u_k(0)|^2-\Delta_{k,\ell,T}\big)_+^{1/2}
 &\le \big(\mathbb E R_T(\sigma_{k,\ell})\big)^{1/2}
             +2\|E_k(T+\ell)\|_{L^2(\mathbb P)},\\
 R_T(\sigma)&\le
 \min\{ \sigma(\mathbb R)^2,\,
             5\sigma(\mathbb R)Q_\sigma(4/T)\}.               \tag{8}
\end{aligned}
$$

Take finite expectations in these bounds, for instance by conditioning
on an initial energy bound when appropriate. The triangular average
is the law of the sum of two independent uniforms on $[0,T/2]$.
Its Fourier transform has modulus
$\operatorname{sinc}^2(T\omega/4)$. Expand the squared ballistic
increment using the Fourier integral for $b_k$ and take total
variations. This gives the $R_T$ term. The triangle inequality
in the combined probability and time norm with (7) gives (8).
For the concentration bound integrate over the central interval
$|\omega-\omega'|\le4/T$ and the two shells
$j4/T<|\omega-\omega'|\le(j+1)4/T$ for each $j\ge1$.
Each side costs at most $Q_\sigma(4/T)/j^2$, and
$1+2\sum_{j\ge1}j^{-2}<5$.

If the controlled quantities are instead one-time energies, the
same proof gives

$$
 \left(\mathcal A_T\mathbb E |u_k(t)|^2\right)^{1/2}
 \le (\mathbb E R_T(|\mu_k|))^{1/2}
                    +\|E_k(T)\|_{L^2(\mathbb P)}.            \tag{9}
$$

One may replace the time average inside the left side by the initial
expectation less its absolute discrepancy, taking the positive part.

These inequalities allow the analyst to put a lower bound on the
pressure needed to sustain a measured signal. For example, if
$M\le M_*$ almost surely, $H=T+\ell$ and
$P_*=(H^{-1}\int_0^H\mathbb E P(t)^2\,dt)^{1/2}$, then
$\|E_k(H)\|_{L^2(\mathbb P)}\le H(1+|k|M_*H/\sqrt3)P_*$ by Cauchy–Schwarz.
Subtract the first term on the right of (8) from its left side
and take the positive part. Dividing by
$2H(1+|k|M_*H/\sqrt3)$ gives a lower bound on $P_*$.
The pressure error can grow with observation time. These estimates
do not justify ignoring a small fixed pressure indefinitely.

The lag weight kills the zero atom. If all nonzero levels have
zero Fourier weight, $Q_{\sigma_{k,\ell}}(h)\to0$ as $h\downarrow0$.
This follows from compactness of the support and continuity of a
finite atomless measure on decreasing intervals. If on each sample
$Q_{\sigma_{k,\ell}}(h)\le C h^\beta$ for $0<h\le h_0$,
the first term of (8) is at most
$(10\,\mathbb E[MC])^{1/2}(4/T)^{\beta/2}$ for $T\ge4/h_0$.
No uniform analytic sublevel exponent over all analytic profiles
is needed or assumed.

### An instantaneous convection test using only pressure gradients

The lag test does not divide the trajectory errors in (7) by
a small lag. One can also probe the convection directly. Put

$$
 W_k(t)=i\int (k\cdot u(t,x))u(t,x)e^{-ik\cdot x}\,dx,\qquad
 \sigma_k^B=|\omega|\,|\mu_k|.
$$

This is the $k$th coefficient of $(u\cdot\nabla)u$ before the
Leray projection. It agrees with the projected response when
the pressure gradient is zero. Assume $U$ bounded and write
$V=\|U\|_\infty$. Define

$$
 E_k^B(t)=2|k|M\int_0^t P(s)\,ds
      +|k|^2 MV\int_0^t(t-s)P(s)\,ds .
$$

We have

$$
 \left(\mathcal A_T\mathbb E |W_k(t)|^2\right)^{1/2}
 \le (\mathbb E R_T(\sigma_k^B))^{1/2}
                 +\|E_k^B(T)\|_{L^2(\mathbb P)}.             \tag{10}
$$

For the velocity-product error use
$|(k\cdot v)v-(k\cdot w)w|\le |k|(|v|+|w|)|v-w|$,
Cauchy–Schwarz, energy conservation and (7). For the phase error
the initial product has $L^2$ norm at most $|k|MV$. This proves
the same bound as (7) with ballistic comparison
$i\int\omega e^{-it\omega}\,d\mu_k$ and error $E_k^B$.
Apply the triangular average as before. The estimate also holds
with $W_k$ replaced on the left by its Leray projection, a
contraction. Thus approximate equality of even **one-time**
projected convection energies suffices in (10). All estimates
are for genuine Euler evolution, with untruncated velocities.

### A local-in-time identity specific to pressureless dynamics

In three dimensions the pressureless gradient identity (4)
gives a direct test of departure from stationarity without any
level-set estimates. For $J(t)=\|Du(t)\|_2^2$ using Frobenius
norms, and any $s>0$,

$$
 J(2s)-2J(s)+J(0)=2s^2\|(DU)^2\|_2^2.                     \tag{11}
$$

This follows samplewise by expanding the squared affine dependence
on time and using particle volume preservation. If the expected
gradient energies at $s,2s$ both differ from the finite initial
expectation by at most $\epsilon$, then
$\mathbb E\|(DU)^2\|_2^2\le3\epsilon/(2s^2)$.
For the [evolving shear](EVOLVING_COST.md) this detects the
active gradient interacting with the passive derivative.
In a translated plateau shear the right side vanishes and
the nonzero atoms in (8) and (10) can persist.

### Explicit separation of the two example mechanisms

Here is the size of (11) for the evolving example in scaled
variables. Put $U=n^{1/3}u$, $\tau=n^{2/3}t$ and
$D_n=n^{-1}\nabla$. The resulting equation has convection
$(U\cdot D_n)U$ and the same proof gives (11) with $D_n,\tau$.
On its terminal branch take the two independent phase coordinates
$\xi=p\cdot x$, $\upsilon=q_0\cdot x$ and write
$Y=2\operatorname{Re}(e^{i\upsilon}Z(\xi))$. Initially
$U=aX(\xi)+bY$, where $a\cdot p=b\cdot p=b\cdot q_0=0$,
$a\cdot q_0=n$ and $|b|=1$. Matrix derivatives here use the same column convention
as (4). Then

$$
 (D_n U)^2=b\otimes(p/n)\ X'(\xi)\partial_\upsilon Y,\qquad
 \|(D_n U)^2\|_2^2=
          2|p/n|^2\int |X'(\xi)|^2|Z(\xi)|^2\,d\xi .        \tag{12}
$$

The integral uses normalized circle measure. Integer independence
of the two carriers makes their phases jointly uniform.
The scaled interaction has a particularly simple expected value.
Let $I=\int |X'|^2|Z|^2$. With $\phi=\phi_1$ the unit circular
complex Gaussian and $g=\mathcal D\phi/\phi$ as in
[the evolving construction](EVOLVING_COST.md), the Gaussian
moment row is

$$
       (\mathbb E_\phi I,\mathbb E_\phi Ig,\mathbb E_\phi Ig^2)
                       =(40,0,1896).
$$

For a finite verification, expand
$I=\sum_{s+v=d+w}sd\,x_s x_{-d}y_v\bar y_w$, with
$s,d\in\{-2,-1,1,2\}$ and $v,w\in\{-1,0,1,2\}$.
For each $s,d$ omit the factor $sd$ and sum the allowed $v,w$.
The first two matrices of moments are four times the identity and zero.
The third, obtained by keeping balanced powers of each complex
coordinate and multiplying their factorials, is

$$
 \begin{pmatrix}
 156&-4&-8&0\\
 -4&276&-32&-8\\
 -8&-32&276&-4\\
 0&-8&-4&156
 \end{pmatrix}.
$$

Since $I(S_a z)=a I(z)$, the conditional mean in the modified
pair, before the last bias mixture, is
$(1+1/16)(40+1896/36)/3=2363/72$ on either side.
The odd bias integrates to zero against $I$. Its Gaussian
component only increases this lower bound. For the original
pair the mean is exactly 40, because integration of the
homogeneous quartic against a fourth Gaussian derivative is
independent of the Gaussian variance and the middle Gaussian moment is zero.
Using $|p/n|^2\ge2421$ and terminal probability $1/4$ gives
the unconditional bound in both examples

$$
 \mathbb E\|(D_n U)^2\|_2^2
     \ge (2421/2)(2363/72)=635647/16.
$$

These estimates are independent of the number of occupied labels.
For every scaled step $s>0$ at least one of the changes of the
mean scaled gradient energy from zero to $s$ or $2s$ therefore
has absolute value at least $(635647/24)s^2$.

In a [stationary plateau example](STATIONARY_SHEAR.md), the
translating passive profile is supported where $X'=0$. A passive
term independent of $\upsilon$ has zero derivative in (12).
Hence the right side vanishes. The distinction is visible through
the gradient energies of the **unfiltered** fields, even when the
prediction problem concerns a filtered response.

No uniform finite duration can rule out approximate stationarity
from analyticity alone. For instance take the translated cosine
example of Section 2 and approximate $f,g$ by mean-corrected
trigonometric polynomials $f_j,g_j$ converging in every smooth
norm. Use the exact analytic pressureless evolution with passive
component $g_j(x)\cos(y-t f_j(x)+\Theta)$. On any fixed finite
time interval these fields converge uniformly with all fixed-order
spatial derivatives to the stationary-in-law example under the
same phase coupling. The initial convection norm converges to
the strictly positive norm of $-cg(x)\sin(y+\Theta)$.
Thus finite-time estimates need a quantitative assumption such
as level concentration or the gradient interaction in (11).

### Approximate stationarity with a nonzero pressure gradient

There is a version of (11) using just the pressure gradient, without
measuring its Hessian. For a smooth three-dimensional Euler field
write $A=Du(t)$ and use row divergence for matrices. Put

$$
 C=A^2+AA^\top+A^\top A-|A|^2 I .
$$

Then the following identity and bound hold at each time,

$$
 \frac12 J''(t)=\|A^2\|_2^2-\int\nabla p\cdot\operatorname{div} C\,dx,
 \qquad
 \|\operatorname{div} C\|_2
          \le5\|A\|_\infty\|D^2u\|_2 .                      \tag{13}
$$

To prove it, set $H_p=D^2p$ and use
$D_t A=-A^2-H_p$ with material derivative $D_t$.
The spatial integral of a material derivative is the ordinary
time derivative of the integral by incompressibility.
Since $\int A:H_p=0$ by integration by parts and zero divergence,
$J'/2=-\int A:A^2$. Differentiate once more to obtain

$$
 J''/2=\int\big[|A^2|^2 +2 A:A^3
                   +H_p:(A^2+AA^\top+A^\top A)\big] .
$$

For trace-free three-by-three matrices, Cayley–Hamilton gives
$A^3=\tfrac12\operatorname{tr}(A^2) A+(\det A)I$.
The pressure equation is $\operatorname{tr}(A^2)=-\Delta p$,
so $2 A:A^3=-(\Delta p)|A|^2$. One more integration by parts
gives (13). Direct differentiation also gives

$$
 \operatorname{div} C
   =D^2u:(A+A^\top)+(A+A^\top)\Delta u-\tfrac12\nabla |A|^2 ,
$$

with the first contraction on the two derivative indices.
Use $\|\Delta u\|_2=\|D^2u\|_2$ on the torus for the stated bound.

Take $T=2s$ and the triangular average above. Integrating the
second derivative gives exactly
$J(2s)-2J(s)+J(0)=s^2\mathcal A_{2s}J''$.
If both expected changes from zero have magnitude at most
$\epsilon$, then

$$
 \mathcal A_{2s}\mathbb E\|A^2\|_2^2
 \le\frac{3\epsilon}{2s^2}
    +5\big(\mathcal A_{2s}\mathbb E\|\nabla p\|_2^2\big)^{1/2}
        \big(\mathcal A_{2s}\mathbb E[
          \|A\|_\infty^2\|D^2u\|_2^2]\big)^{1/2}.            \tag{14}
$$

Assume integrability of the displayed quantities. This is an
obstruction over the observed interval. Small pressure gradient
alone provides no such estimate without control of the spatial
derivatives. For a steady cellular flow such as
$(\sin x\cos y,-\cos x\sin y,0)$, $A^2$ need not vanish.
The pressure term in (13) cancels it exactly.

## 4. Context, reproduction and limits

The geometric flow map and nilpotent-gradient formula are classical,
with sources given above. The oscillatory representation is a
free-transport calculation related to
[Thomine's work on Keplerian shear](https://www.numdam.org/articles/10.5802/ahl.42/).
The Wiener identity here concerns time averages of squares.
It works for continuous measures without a pointwise decay
assumption. Smooth Euler profiles carried by a locally constant
background have close precedents in
[Enciso, Peralta-Salas and Torres de Lizaur, Section 2](https://arxiv.org/pdf/2209.09812#page=5),
where the transported steady profiles may themselves involve
nonconstant pressure. The purpose here is the stationary-law
restriction, the explicit open-region formula (6) and the tests
(8)–(14). The classical material second derivative of vorticity
also exposes the pressure Hessian, as in
[Chae and Constantin, equation (2.6)](https://arxiv.org/pdf/2012.11948#page=5).
Equation (13) organizes the integrated identity around the square
of the velocity Jacobian and the pressure gradient. No priority
claim is made.

Run `python3 -B checks/verify_stationary_rigidity.py` from the
parent of the checks directory. The checker verifies exact
finite instances of the transport identities, a finite cyclic analogue of
plateau advection and signed-weight cancellation, the triangular averaging bounds,
the pressure error constants and the gradient formulas. The
general spectral and geometric statements follow from the
proofs in this note.

Stationarity of a fixed finite projection or equality of a short
list of measured moments is a weaker hypothesis than stationarity of the field.
Filtered Euler responses and convection of a filtered snapshot
can differ. The rigidity conclusions here do not apply to general
Euler solutions with spatially varying pressure, to forced or
viscous dynamics, or to a closed Galerkin evolution.
