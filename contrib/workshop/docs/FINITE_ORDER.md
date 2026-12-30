# Finite-order matching with three measured markers

The [entire-history construction](INVARIANT_HISTORY.md) uses
a table of $D$ visible characters. Here we retain the **three
marked pairs** and exact **zero versus $m^3+1$ product cost**
of [the curvature example](PRESSURE_CURVATURE.md), at any
prescribed finite order of closed correlations. The price is
one nonlocal flux triad and a frequency spacing depending on
the chosen order. The laws have a fixed spatial reference.
Section 5 gives an obstruction for homogeneous laws.

Use the same normalized torus, real conjugate convention,
zero-mean pressure, positive convection $\mathcal N$,
cube projection $P_K$, energy norm and real circuit model as
in the curvature example. Set the initial viscosity to
$\nu=\|\nabla U\|_2^{-2}$ and hold it fixed in the unforced
Navier–Stokes evolution. Predict either $P_K\mathcal N(U)$
or $-P_K\partial_t U$ at the initial instant.

## 1. What the order counts

Fix an integer $d\ge4$. All closed products of initial Fourier velocity
coefficients of length at most $d$ are constant across
**all** samples. Signs, repetitions and conjugations are
allowed. The signed sum of the frequencies must be zero.
Consequently the same holds for any closed product of
velocity and pressure time derivatives at zero with
$$
 \sum_{\text{velocity factors}} (j+1)
 +\sum_{\text{pressure factors}} (j+2) \le d ,                 \tag{1}
$$
where $j$ is the derivative order for that factor. Apply
spatial derivatives or Fourier multipliers freely. In
particular this includes the $r$th time derivative of
a velocity–pressure cross spectrum for $r+3\le d$, of
pressure power for $r+4\le d$, and of each modal energy
for $r+2\le d$. The counts in (1) cover general higher
correlations, beyond two-point statistics.

Indeed viscosity is common by fixed modal powers. The
velocity derivative of order $j$ is a sum of monomials of
degree at most $j+1$ whose input frequencies add to its
output frequency. Induct using the linear viscous term,
the quadratic convolution, Leibniz's rule and Leray
projection. The analogous statement for pressure follows
from its quadratic Poisson formula. The sums are finite at
every fixed order on our trigonometric data, even for the
ordinary untruncated equations. Closed products of these
expressions expand into closed lists of the asserted length.
This includes all sweeping and pressure interactions. The
claim concerns jets of smooth local solutions at zero.

## 2. Explicit initial conditions

Take odd $m\ge5$. Let $b$ be the smallest odd integer
greater than $d$, and let $a$ be the smallest odd integer at
least $\sqrt b$. Put
$$
 Q_x=b^2 a,\quad Q=b^2(a+2),\quad K=64Qm,\quad
 h=Q_x\lceil m^{2/3}\rceil+1,\quad t=Qm+1.
$$
Use the following three fixed background coefficients and
their conjugates.
$$
 (0,0,t)\mapsto h^{-1/2}e_1,\qquad
 (h,0,0)\mapsto e_2,\qquad
 (h,0,t)\mapsto -\mathrm i(2\sqrt h)^{-1} e_2 .
$$
Call this $X$. Use a uniform site $s\in(\mathbb Z/m)^3$,
independent fair signs $\epsilon,\eta$ and
$\omega=\exp(2\pi\mathrm i/m)$. Add these three marked
pairs with polarization $e_2$ and amplitudes
$$
 (b,0,0)\mapsto \epsilon\omega^{s_1}/16,\qquad
 (0,0,b)\mapsto \eta\omega^{s_2}/16,\qquad
 (b^2,0,b^2)\mapsto \omega^{s_3}/16 .
$$
Write $L$ for their sum with $X$. The marker phases recover
the site and signs because $m$ is odd. Only the first wave
of $X$ can advect any part of $L$. Its axial shifts of
the markers hit no occupied mode. Its shifts of
the two passive background pairs give work, with conjugates,
$+2h/(2h)=1$ and $-1$. No other modes of $L$ exchange
energy. The pressure of $L$ vanishes, and projected
convection and the viscous term for $L$ are affine in the
measured coefficients. This gives a unit outward radial
flux plateau on $[h,\sqrt{h^2+t^2})$ and a cube plateau
on $[h,t)$. Both have log length $\frac13\log m+O(1)$.
This is direct nonlocal exchange, with no claim of a
cascade from octave to octave.

Use the following reflected version of the four hidden
banks, with $R=m^{-1/3}$, $B=K+23Qm$, $x_*=40Qm$,
$$
 x_i=Q_x(40m+2i+1),\qquad l_u=Q(20m+u),\qquad
 y_p=z_p=Q(40m+p),\qquad c_p=\min(p+1,2m-1-p).
$$
Here $0\le i,u<m$, $0\le p\le2m-2$. Let $H$ be the real
sum of the following waves and their conjugates.
$$
\begin{array}{c|c|c}
 A&(0,-y_p,B-l_u)&(R/m)(c_p/m)(x_*/y_p)e_1\\
 B'&(x_i,0,-B-l_u)&(R/m)e_2\\
 C&(0,B-l_u,-z_p)&-(R/m)(c_p/m)(x_*/z_p)e_1\\
 D'&(x_i,-B-l_u,0)&(R/m)e_3
\end{array}                                                    \tag{2}
$$
Use $U_+=L+H$ and $U_-=L+H(\cdot+\theta)$, where
$$
 \theta=\frac{2\pi}{m}(s_1/Q_x,-s_2/Q,-s_3/Q)
                +\frac{1-\epsilon\eta}{2}\pi e_1 .
$$
All modes of (2) have maximum norm between $K+2Qm$ and
$K+44Qm$, strictly. The larger endpoint is $27K/16$.
Since $t<2Qm$, even the low-high **raw** products miss
the measured cube. The initial measured velocity is $L$
in both laws.

## 3. Closed lists

Every hidden first coordinate is divisible by $Q_x$ and
every hidden third coordinate by $Q$. In a closed
list of length at most $d$, let $u,w$ denote the signed
counts of horizontal and vertical background contributions,
respectively. The diagonal background wave contributes to
both. Let $r_1,r_2,r_3$ be the signed marker counts. By
the two residues of the background,
$$
 u+b r_1+b^2 r_3\equiv0\pmod {Q_x},\qquad
 w+b r_2+b^2 r_3\equiv0\pmod Q .
$$
All five counts have absolute value below $b$. Reduction
modulo $b$, then division by $b$ and another reduction,
gives $u=w=r_1=r_2=0$. The remaining count $r_3$ is a
multiple of both $a$ and $a+2$. They are coprime and their
product is greater than $d$, so $r_3=0$. Thus each
marker cancels separately, the background sums to zero
exactly and the hidden frequencies sum to zero by
themselves. The marker phases and the common hidden
translation cancel in every product. This proves (1).

All waves have nonzero frequency, so no closed triple can use
different groups under this separation.
A hidden triple consisting of $A,C$ has zero advection.
Any other closed hidden triple would need two opposite
first coordinates and one zero. A within-bank difference
in $B'$ or $D'$ is too small to reach $A,C$. A cross
difference has two coordinates above $K$ in absolute
value, again impossible. Hence the initial unit flux
computed above is the full-field flux.

The maximum lattice spacing is $\Theta(d^{5/2})$. This is
order optimal for separating these five signed generators
by two residue coordinates. Indeed the nonnegative count
vectors with each entry at most $\lfloor d/10\rfloor$
must be distinct modulo the lattice. Any collision would
give a nonzero relation of length at most $d$. There are
order $d^5$ vectors, requiring $Q_xQ=\Omega(d^5)$.
This is a bound for the specific separation requirement.

## 4. Actual pressure, acceleration and cost

By (2), opposite-carrier sums $A+B'$ and $C+D'$ and
their conjugates are the only hidden cross terms that can
give nonzero raw advection in the measured cube. Within
a bank there is no self-advection. Between $A,C$ both
polarizations annihilate the other wave. The remaining
unwanted combinations keep a carrier component outside
the cube. As $l_u+l_v=y_{u+v}=z_{u+v}$, the output at
$(x_i,-y_p,-z_q)$ is
$$
 T^+_{ipq}=\mathrm i\,R^2 c_p c_q x_*x_i\,m^{-3}
             (0,1/y_p,-1/z_q),\qquad
 T^-_{ipq}=\epsilon\eta\,\omega^{(2i+1)s_1+p s_2+q s_3}
              T^+_{ipq}.
$$
Indeed the two raw vectors, after removing the common
factor $\mathrm i R^2 c_p c_q x_*m^{-3}$, are
$(-1,x_i/y_p,0)$ and $(1,0,-x_i/z_q)$.
Their sum is transverse. The odd $Q_x$ carries the first
half-period sign. Thus the entire initial measured pressure
is zero. The common baseline $Y_0$ from $L$ has second
wave coordinate zero and hence disjoint support from $T$.

The measured functions have exactly the same site and
sign structure as in
[the three-marker proof](PRESSURE_CURVATURE.md). The
orthonormal mixed functions are $\epsilon\eta$ times
the real character basis on $(\mathbb Z/m)^3$.
Every one occurs in $T^-$ and they are all orthogonal to
the affine input span including (1). Their coefficient
vectors are orthogonal after grouping characters up to
conjugation. In particular the hard residual has rank
$D=m^3$. If exactly $D$ gates sufficed, all gates would
lie in the span of the input and mixed functions, by
dimension. Their mixed parts would then lie by induction
in the products of the two respective first-harmonic
spaces of $s_1,s_2$ times arbitrary functions of $s_3$.
This space has dimension at most $4m<D$. The induction
uses that the mixed part of a product comes only from
multiplying an unsigned by a mixed part or one single
sign by the other.

For the sharp upper bound choose real linear readings
$\epsilon A(s_1),\eta B(s_2),C(s_3)$ of the three
markers. Generic real projections have nonzero readings
and $A^2,B^2,C$ individually injective since $m$ is odd.
Two products give $p=\epsilon\eta AB$ and the square
of $\epsilon A+\lambda\eta B$. Subtract $2\lambda p$
and add $\mu C$ to get an injective scalar
$Z=A^2+\lambda^2 B^2+\mu C$ for generic $\lambda,\mu$.
Finite polynomial interpolation on $Z$ shows
$p,pZ,\ldots,pZ^{D-1}$ span all mixed functions. This
uses $D+1$ products in total, with exact real arithmetic.
The easy law is affine. The lower bound applies also
with the additional closed observations supplied as free
affine coordinates, since they are fixed.

For completeness, set $\lambda_*=(40Q_x\cdot40/42)^2 R^4$.
The sum of squares of $c_p$ in each residue modulo $m$
lies between $m^2/2$ and $m^2$, and their total is
$(2m^3+m)/3$. Squaring $T$ and counting both signs,
then averaging paired opposite residues for the real
basis, gives each eigenvalue in
$[\lambda_*,4(42/40)^4\lambda_*]$ and total power
below $2.41D\lambda_*$. Here $x_i$ lies between
$40Q_xm$ and $42Q_xm$, and the $y,z$ ranges are the
same with $Q$ replacing $Q_x$.

The active axial shear has supremum at most $2/\sqrt h$.
Using $b^2\le h\le t$, one has
$\|\partial_1 L\|_2<2h$. The largest measured velocity
frequency length is at most $2t$, and
$\|\nabla L\|_2\ge h$. Thus
$$
 \|Y_0\|_2\le4\sqrt h+2t/h
 \le (4\sqrt{3Q_x}+4Q/Q_x)m^{1/3}
 < 10\sqrt{Q_x}\,m^{1/3} .
$$
Consequently $\|Y_0\|_2^2/(D\lambda_*)<0.07/(Q_xm)$.
At most $q$ covariance directions can be removed by $q$
products, giving $q>0.97D$ at 10% relative RMS, and
$q=\Omega(D)$ for every fixed relative RMS tolerance
below one as $m$ grows. At any fixed $d$, hidden energy
is $\Theta(m^{-2/3})$, and $\|\nabla U\|_2^2$ is
$\Theta_d(m^{4/3})$ by direct counting, including the
background. This gives unit initial dissipation and
$\mathrm{Re}=\Theta_d(K^{4/3})$ for unit large length.
The cost is $\Theta_d(K^3)$ with prefactor of order
$d^{-15/2}$ in this layout.

## 5. Why spatial homogeneity matters

There is a general obstruction. Suppose two spatially
homogeneous laws of the full initial velocity fields, with finite
Fourier support including every mode used in the target, have matching
expectations of every closed velocity monomial through
degree $d$, and finite moments of that order. Any nonclosed
monomial has zero expectation under each law by averaging
over translations. Hence all ordinary joint real moments
through degree $d$ agree. For a polynomial target of degree
at most two with the same coefficients in both experiments,
and affine input readings of velocity, every fixed real
circuit with $q$ products has identical squared risk under
the two laws provided
$$
                       2\max(2,2^q)\le d .
$$
Indeed the predictor has degree at most $2^q$ by induction
over gates. Taking infima also matches the optimal errors.
The argument covers common-viscosity convection or time
derivative targets. Including initial pressure as a free
input raises the predictor degree bound to $2^{q+1}$.

In particular matching closed moments through **four**
already rules out different affine optimal errors for
homogeneous laws, even with measured pressure. This is a
stronger barrier than agreement of power spectra alone.
Our fixed-origin examples intentionally lack homogeneity.
There is an even stronger obstruction for (2). Every
measured velocity wave has zero second coordinate, hence
the observed velocity is unchanged by arbitrary translations
along $e_2$. The measured pressure vanishes and the extra
closed observations through degree $d$ are constant. Every
hidden output has nonzero second coordinate. After an
independent Haar translation all these outputs therefore
have conditional mean zero given the observations. Even
an unrestricted predictor in either law has minimum
relative squared error
$$
 \frac{\|T\|_2^2}{\|T\|_2^2+\mathbb E\|Y_0\|_2^2}
 \longrightarrow1 .
$$
No conclusion on stationary turbulence follows.

Run `python3 -B checks/verify_finite_order.py` for exact
finite checks of the residue criterion, all ordered signed
pairs, initial work, pressure cancellation, hidden coefficient
formula and covariance bounds. The general derivative claim
follows from (1) and the proof of closed lists.

[The first detection threshold](MARKER_DEPTH.md) gives a sharp extension to order $b+2$ and a statistic of order $b+3$ that detects the law in an infinite family. The same supplement gives the exact degree and depth.
