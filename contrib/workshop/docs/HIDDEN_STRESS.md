# Exact control of the instantaneous filtered acceleration

A real velocity field on the three-torus can hide **any prescribed
change** to the initial acceleration in a finite Fourier cube. A band
between twice and just over four times the measured cutoff suffices.
With a larger, still fixed, bandwidth ratio one can pay within a
constant of the least possible stress cost, uniformly in the cutoff.

The mechanism is the low-frequency part of the stress of high waves.
Prescribing averaged stresses by fast oscillations is classical in
Euler convex integration. See, for example, [Daneri and Székelyhidi,
Lemma 2.3 and (2.21)–(2.22)](https://arxiv.org/pdf/1603.09714#page=9).
The problem here asks for finitely many **nonconstant** coefficients
exactly, with a strict spectral gap, at one instant. It requires no
iteration of a PDE, weak solutions or loss of regularity.

## Setting

Use normalized volume on the torus of period $2\pi$, Fourier basis
$e^{ik\cdot x}$, both signs in every norm, and real fields. Let $P_K$
retain $\|k\|_\infty\le K$ for an integer $K\ge1$, let $P'_K$ also
drop zero and let $\mathbb P$ be the Leray projector. Write
$$
 D S=P_K\mathbb P\operatorname{div} S,\quad
 \mathcal N(U)=\mathbb P\operatorname{div}(U\otimes U),\quad
 Z(L)=P_K\mathcal N(L).
$$
For a solenoidal measured $L=P_K L$ and arbitrary solenoidal $F=P'_K F$
we seek a solenoidal real polynomial $W$, supported in $\|k\|_\infty>2K$,
such that
$$
 P_K\mathcal N(L+W)=Z(L)+F. \tag{1}
$$
All low–high cross terms miss the measured cube. Thus (1) is precisely
$D(W\otimes W)=F$, independently of $L$. For unforced Euler or
Navier–Stokes at viscosity $\nu\ge0$, prescribe any mean-free solenoidal
measured **negative** derivative $Y$ by taking
$F=Y-Z(L)+\nu\Delta L$. Each polynomial initial condition has a
classical solution locally in time. Only its derivative at time zero
is prescribed. The mean cannot be changed by a periodic stress.

## A narrow band and a continuous construction

Put $A=\sum_{0<\|k\|_\infty\le K}|F_k|/|k|$, with $|\cdot|$ Euclidean.
For any integer $B\ge3K+1$ one can use only the six cubes of radius $K$
about $\pm B e_j$ and achieve
$$
 \|W\|_2^2\le25 A,\qquad \|W\|_\infty^2\le82 A. \tag{2}
$$
Take $B=3K+1$ for the band $2K+1$ through $4K+1$.
The choice is continuous in $F$. With $A=0$ use zero.

Use the real symmetric stress with zero mean and coefficients
$$
 S_k=-i(F_k k^T+k F_k^T)/|k|^2\qquad (0<\|k\|_\infty\le K)
$$
and zero elsewhere. Then $D S=F$. Its sum of coefficient Frobenius
norms is $\sqrt2 A$ by transversality. We solve the stronger equation
$P'_K(W\otimes W)=S$.

Write $a_j=e_{j+1}$ cyclically, $j=1,2,3$, and set
$W_0=\lambda\sum_j e_j\cos(Ba_j\cdot x)$. For each nonzero retained
$k$ choose three vectors $b_j(k)\perp a_j$, with conjugate symmetry.
Use $\|b\|=\sum_k(\sum_j |b_j(k)|^2)^{1/2}$. Form a transverse
sideband field $V(b)$ with coefficients
$$
 V_{\pm Ba_j+k}=v_{j,\pm}(k)=
 b_j(k)-a_j\frac{k\cdot b_j(k)}{\pm B+k\cdot a_j}. \tag{3}
$$
All other coefficients vanish. The real field $W=W_0+V(b)$ is
solenoidal. Below the cutoff only opposite carriers on the same
axis can pair. $W_0\otimes W_0$ contributes only a constant there.
Writing $x\odot y=xy^T+yx^T$, the nonconstant retained stress is
$$
 \lambda(T+E)b+Q(b,b),\qquad Q(b,d)=P'_K(V(b)\otimes V(d)),
$$
where, mode by mode,
$$
 T b=\sum_j e_j\odot b_j,\qquad
 E b=\sum_j(e_j\odot a_j)
 \frac{(k\cdot a_j)(k\cdot b_j)}{B^2-(k\cdot a_j)^2}.
$$
Indeed the two sidebands are averaged in the cross term. $T$ uses
each off-diagonal pair once and doubles the diagonal entries. It is
a bijection onto symmetric tensors with least singular value $\sqrt2$.
The three error directions are orthogonal in Frobenius norm with
length $\sqrt2$ each, and the scalar multipliers have modulus at
most $\sqrt2 |b_j|/8$. Hence $\|E\|\le1/4$ and
$\|(T+E)^{-1}\|\le1/(\sqrt2-1/4)<7/8$. The inverse respects reality.

Use the sum of coefficient Frobenius norms on stresses. Since
$|v_{j,\pm}|\le\sqrt{3/2}|b_j|$, summing over two opposite-sign
arrangements and applying Cauchy–Schwarz over $j$ gives
$\|Q(b,d)\|\le3\|b\|\|d\|$. This uses only retained products. For general $b,d$ use the full
matrix norm. Only the symmetric $Q(b,b)$ enters the inverse.
Take $\lambda=4\sqrt A$. The map
$$
 b\longmapsto \lambda^{-1}(T+E)^{-1}(S-Q(b,b))
$$
on the closed ball $\|b\|\le\sqrt A/2$ has image radius at most
$(7/32)(\sqrt2+3/4)\sqrt A<\sqrt A/2$ and Lipschitz constant at
most $21/32$. The fixed point gives the exact identity. Uniform
contraction after rescaling gives continuity away from zero.
Disjoint Fourier supports give
$\|W\|_2^2\le 3\lambda^2/2+3\|b\|^2\le99 A/4$.
Pointwise the bound is $\sqrt3\lambda+\sqrt{18}\|b\|$ by summing
the three pairs of sidebands. This proves (2) and continuity at zero.

## A uniform energy comparison

The sum $A$ can overcharge a stress with many correlated coefficients.
On the finite-dimensional real space of $F$ define
$$
 \rho(F)=\inf_{D S=F}\int\|S(x)\|_{\rm F}\,dx, \tag{4}
$$
over real symmetric integrable stresses, with normalized measure
throughout. This is a norm. The explicit stress above proves finiteness,
$|F_k|\le |k|\int\|S\|_{\rm F}$ gives definiteness, and the remaining
properties follow by linearity. In particular,
$$
 \rho(F)\le\|W\|_2^2
$$
for every solution with the spectral gap, since
$\|W\otimes W\|_{\rm F}=|W|^2$ pointwise.

**Proposition.** There is an absolute integer $C$ such that every
$F$ has a solution of (1) with
$$
 2K<\|k\|_\infty\le CK\quad\text{on the support},\qquad
 \rho(F)\le\|W\|_2^2\le1296\,\rho(F). \tag{5}
$$
The proof gives a very large $C$. Its value has no numerical
interpretation as an affordable simulation resolution.

### A continuous approximate right inverse

On the closed $\rho$ unit ball, choose a finite open $1/8$-net of
centers $z$ from the ball. At each center choose a solution stress
$S_z$ of cost at most 2. For data $x$ in the ball take the continuous
weighted mean $S(x)$ with weights proportional to
$(1/8-\rho(x-z))_+$. Then $\rho(D S(x)-x)\le1/8$ and the cost
is at most 2. In the rest of this proof the spatial argument is
suppressed so $x$ denotes the data.

Use the one-dimensional Fejér kernel
$H_j(t)=|\sum_{l=0}^{j-1}e^{ilt}|^2/j$. Its integral is 1, its
multiplier is $(1-|l|/j)_+$ and $\|H_j'\|_1\le2j$ by Cauchy–Schwarz.
Convolve $S(x)$ with $2H_{2K}-H_K$ in each coordinate. The resulting
$M$ has bandwidth $<2K$, $D M=D S(x)$, and
$$
 \int s\le54,\qquad \int\|\partial_i M\|_{\rm F}\le180K,
 \qquad s=\|M\|_{\rm F}.
$$
Here the one-dimensional kernel bounds are 3 and $10K$.
Use the nine unit directions $u=e_i,(e_i\pm e_j)/\sqrt2$ with $i<j$.
Set $r_i=s+M_{ii}$ and $r_{ij,\pm}=s\pm M_{ij}$. These are
nonnegative, and direct addition gives
$$
 M+3sI=\sum_u r_u uu^T,\qquad D(sI)=0. \tag{6}
$$
For $b_u=\sqrt{r_u}$, integration of the trace gives
$\sum_u\|b_u\|_2^2\le648$. The estimate
$|\sqrt a-\sqrt b|^2\le|a-b|$ and the derivative bound yield
$$
 \sum_u\|b_u(\cdot-y)-b_u\|_2^2\le3240K\sum_i|y_i|
$$
using shortest periodic representatives. The factor 3240 is
$9\cdot2\cdot180$.

Convolve each $b_u$ in each coordinate with
$J_m=H_m^2/\int H_m^2$, $m=NK$, $N=10^{12}$. Its first absolute
moment is at most $100/m$. Indeed $\int H_m^2\ge m/4$ by Parseval,
and $H_m(t)\le\min(m,\pi^2/(m t^2))$ for $|t|\le\pi$.
Split the first moment integral at $\pi/m$. The results $a_u$
have bandwidth $<2m$. Jensen's inequality gives
$$
 \sum_u\|a_u\|_2^2\le648,\qquad
 \sum_u\|a_u-b_u\|_2^2\le972000/N\le10^{-6}.
$$
The integrated Frobenius error in (6) on replacing $r_u$ by $a_u^2$
is at most $2\sqrt{648}\,10^{-3}<1/8$ by Cauchy–Schwarz.

Enumerate the directions $u_j$, $1\le j\le9$. For each choose a
coordinate axis $d_j$ perpendicular to $u_j$. Put $B=10^6 m$,
$p_j=j B d_j$ and
$$
 W'=\sqrt2\sum_j a_{u_j}u_j\cos(p_j\cdot x_{\rm space}),\qquad
 W=\mathbb P W'.
$$
The modulated packets are disjoint and only opposite partners of
the same index can reach the measured cube in a product. Thus
$\|W'\|_2^2\le648$ and
$P_K(W'\otimes W')=P_K\sum_u a_u^2 uu^T$. On each packet the
longitudinal fraction is at most
$2\sqrt3 m/(B-2\sqrt3 m)<1/200000$. By Parseval and Cauchy–Schwarz
the integrated projection error in the stress is bounded by
$1296/200000<1/8$. The Fourier support fits (5) for
$C=(9\cdot10^6+2)N$. Every step is continuous in the data, including
the square roots in $L^2$.

### Exactness

Write $T(x)=D(W(x)\otimes W(x))$. By (4), the three error estimates
give $\rho(T(x)-x)\le3/8$. For any $\rho(y)\le1/2$ the continuous map
$x\mapsto y+x-T(x)$ sends the closed unit ball into itself. Brouwer
gives $T(x)=y$. For $F\ne0$ use $y=F/(2\rho(F))$ and multiply the
field by $\sqrt{2\rho(F)}$. For zero use zero. This proves (5).

For random data a Borel choice suffices. The graph of the solutions
$T(x)=y$ over the compact half ball is compact. Cover the unit ball
with a fixed grid of closed cubes and successively subdivide,
choosing the first child intersecting the solution fibre. Each such
test on a fixed cube is closed by compact projection. The nested
choices give a Borel limit. This argument makes no continuity claim
for the exact selection in (5).

## What the cost means

For example to subtract $Z(P)$ for any solenoidal measured $P$ one
can use $S=-P\otimes P$, so the squared norm spent is at most
$1296\|P\|_2^2$. A single transverse cosine above $(C+1)K$ can pad
the norm to any larger common value. Its self-stress is constant at
low frequencies and its cross terms miss the cube. Such a correction
can have substantial gradients. A bound on hidden energy alone and
a joint bound on energy and bandwidth are different constraints.

[The positive stress calculation](POSITIVE_STRESS.md) obtains the
infimum over all upper cutoffs, and improves (5) to a bandwidth
$1500K$ at squared norm at most $2\sqrt6\,\rho(F)$. It also
gives a target requiring order $K/\delta$ bandwidth to get within
relative excess $\delta$ of the optimum.

The estimates control existence and size of hidden **initial data**.
They do not price their preparation, prescribe a second time,
prove an invariant measure or identify a physical ensemble. The
finite checks in `python3 -B checks/verify_hidden_stress.py`
test the algebra, separation and bounds. The fixed-point arguments
above are mathematical proofs independent of those finite checks.
