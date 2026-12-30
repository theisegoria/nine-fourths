# Sharp hidden energy and the bandwidth needed to approach it

Use the conventions of [HIDDEN_STRESS.md](HIDDEN_STRESS.md). Work at
one instant on the normalized $2\pi$-periodic three-torus. Let $V_K$
be the real mean-free solenoidal fields in the cube of radius $K\ge1$,
and $D=P_K\mathbb P\operatorname{div}$ on symmetric tensor distributions.
Write $\mathcal E_N(F)$ for the minimum of $\|W\|_2^2$ over real
solenoidal polynomials satisfying
$$
 2K<\|k\|_\infty\le N\quad\text{on their support},\qquad
 D(W\otimes W)=F.
$$
Empty fibres have cost $+\infty$. The strict gap removes cross terms
with any measured input in the $K$ cube. Cost is twice kinetic energy.

## The result

For $F\in V_K$, put
$$
 p(F)=\min_{R\succeq0,\ DR=F}\operatorname{tr}R(\mathbb T^3),
$$
where $R$ is a finite positive semidefinite matrix-valued measure.
Then
$$
 p(F)=\max_{\phi\in V_K,\ -\operatorname{sym}\nabla\phi\preceq I}
          \int\phi\cdot F
     =\inf_N\mathcal E_N(F).
 \tag{1}
$$
The strain bound is pointwise and one-sided. For $0<\delta\le1$,
$$
 p(F)\le\mathcal E_{\lceil1500K/\delta\rceil}(F)
       \le(1+\delta)p(F).
 \tag{2}
$$
Conversely the single shear $F=-K\sin(Kx_1)e_2$ has $p(F)=1$ and
$$
            \mathcal E_N(F)\ge 1+\frac{K}{6N},\qquad N>2K .
 \tag{3}
$$
Thus the worst-case relative energy penalty at a large bandwidth
ratio is of order $K/N$, with absolute constants. This assertion
concerns the order of the rate, without an optimal uniform numerical prefactor. For the shear
alone §6 obtains the leading constant $1/(2\sqrt2)$.
Section 8 gives the sharp two-sided comparison with the signed
stress norm and a second example attaining the infimum smoothly.

In particular the same infimum holds among smooth hidden corrections
with the strict lower gap and no upper cutoff. Some data have no
minimizer in that class. The conclusion concerns exact finite
projections of initial accelerations. It does not prescribe a time
history, a stationary lift or a cost for constructing the hidden state.

## 1. The positive stress problem

Use Frobenius norm on matrices. For clarity put
$\rho(F)=\inf_{DS=F}\int\|S\|_{\rm F}$ over real symmetric $L^1$
densities. This is the norm in the companion note. The adjoint of
$D$ on $V_K$ is $H_\phi=-\operatorname{sym}\nabla\phi$ with
$\operatorname{sym} A=(A+A^T)/2$. It is injective, for each nonzero
mode is transverse. The range of the stress unit ball for the
positive problem is the compact convex hull of zero and
$$
          D(uu^T\delta_x),\qquad x\in\mathbb T^3,\quad |u|=1 .
$$
Indeed positive stresses split into a trace measure and a positive
trace-one density, a convex combination of rank-one projectors.
Integration takes barycentres, and conversely finite combinations
give measures. Finite dimensionality gives compactness and an atomic
minimizer by Carathéodory's theorem.

Adding $-\lambda_{\min}(S)I$ pointwise to a symmetric density keeps
$DS$ fixed and gives a positive stress of trace at most
$\sqrt6\|S\|_{\rm F}$ by the eigenvalue weights $(-2,1,1)$. An
explicit symmetric preimage at each nonzero mode is
$-i(F_k k^T+k F_k^T)/|k|^2$. Thus the convex hull contains a
neighbourhood of zero. Convex polarity proves the maximum in (1).
Likewise
$$
 \rho(F)=\max_{\phi\in V_K,\ \|H_\phi\|_{\infty,\rm F}\le1}
        \int\phi\cdot F,\qquad
 \rho(F)\le p(F)\le\sqrt6\,\rho(F).                         \tag{4}
$$
The norm dual follows by testing symmetric densities in $L^1$
against the continuous $H_\phi$ and applying finite-dimensional
norm duality. In particular (4) controls measure errors as well.
The gauge $p$ is subadditive and positively homogeneous. Symmetry
is unnecessary. Every feasible $W$ gives the admissible density
$W\otimes W$, proving the lower bound. Once (2) is proved, the
same infimum results if $R$ is restricted to smooth positive
semidefinite densities.

## 2. A local divergence-free packet

This is the ingredient that permits an explicit rate. Work first
on the Euclidean unit ball, and let $f$ be a positive multiple of
$(1-|z|^2)_+^3$ normalized to $\|f\|_2=1$ on $\mathbb R^3$. For
orthogonal real unit vectors $u,n$ and $P\ge40$, set $b=u\times n$,
$s=n\cdot z$ and
$$
       V=P^{-1}\nabla\times[b f(z)\sin(Ps)],\qquad W_* = V/\|V\|_2 .
$$
The zero extension of $f$ belongs to $H^3$. In the orthonormal
frame $u,n,b$, the only nonzero components of $V$ are
$$
 V_u=f\cos(Ps)+P^{-1}\partial_n f\sin(Ps),\qquad
 V_n=-P^{-1}\partial_u f\sin(Ps).
$$
The packet is even under $z\mapsto-z$. Reflection in the $u$
coordinate makes the mixed integrated stress vanish. Integration
by parts gives
$$
 \|V_u\|_2^2=\int f^2\sin^2(Ps)
            +P^{-2}\int|\partial_n f|^2\sin^2(Ps)
 \ge \tfrac12-\|\partial_n f\|_2/(2P).
$$
The last step integrates the double-frequency cosine once. By
radial integration,
$$
 \|\partial_n f\|_2^2=9/2,\quad
 \|\Delta f\|_2<18,\quad
 \|\nabla\partial_n f\|_2<10,\quad
 \|\nabla\Delta f\|_2<107.
$$
For example $\|\nabla\partial_n f\|_2^2=\|\Delta f\|_2^2/3$
by rotational invariance. All four estimates follow by integrating
polynomials against $r^2\,dr$ on $[0,1]$. It follows that
$\|V\|_2>.687$ and
$$
 \left\|\int W_*W_*^T-uu^T\right\|_{\rm F}
 =\sqrt2\,\|V_n\|_2^2/\|V\|_2^2 <15/P^2 .
 \tag{5}
$$
For spectral localization put $A_P=-\Delta-P^2$. The carrier
cancels the $P^2$ term. Applying $A_P$ to the displayed curl,
and bounding the gradient of the resulting scalar potential,
gives
$$
 \|A_P V\|_2\le
 2P\|\partial_n f\|_2+\|\Delta f\|_2+
 2\|\nabla\partial_n f\|_2+\|\nabla\Delta f\|_2/P.
$$
Consequently $\|A_P W_*\|_2<7.7P$. No integer carrier is needed
inside a compactly supported packet.

## 3. Encoding a unit stress continuously after discretization

Let $B=\{x\in V_K:p(x)\le1\}$ and take a finite open $\rho$-net
of radius $\delta/100$ in $B$, with centers $x_i\in B$. At each
center choose a positive measure $R_i$ of cost at most one
with $DR_i=x_i$. Use continuous barycentric weights proportional
to $(\delta/100-\rho(x-x_i))_+$ to form $R(x)$. Thus its cost
is at most one and $\rho(DR(x)-x)\le\delta/100$. The construction
below is continuous in these weights.

Set
$$
 J=\lceil8\pi K/\sqrt\delta\rceil,\quad h=2\pi/J,\quad
 r=h/6,\quad P=40/\sqrt\delta .
$$
Project the stress onto the periodic cubic grid of spacing $h$
by multilinear interpolation weights on each surrounding cell.
This gives a positive matrix $M_z$ at each node $z$, with total
trace at most one. For every test in the dual unit ball of
$\rho$, the matrix $H_\phi$ has second partial derivatives bounded
by $K^2$ in Frobenius norm, including the mixed derivatives.
Indeed apply the classical univariate Bernstein inequality for
trigonometric polynomials twice, pairing the tensor with a fixed
unit matrix. Linear interpolation on an interval of length $h$
costs at most $K^2h^2/8$ in sup norm by Taylor expansion, so
replacing the measure by its grid values costs at most
$3K^2h^2/8$ in $\rho$ after applying $D$.

At each node write $M_z=\sum_{j=1}^3 w_jw_j^T$ using the columns
of its positive square root. If $w_j\ne0$, set $u=w_j/|w_j|$.
Select the three possible $n$ by projecting each coordinate
vector $e_l$ perpendicular to $u$ and normalizing. Split the mass
$|w_j|^2$ among these options in the proportions $(1-u_l^2)/2$.
An undefined option has zero mass. For each pair $(j,l)$ split
its mass equally at opposite offsets from $z$. Use nine distinct
pairs from the thirteen nonzero antipodal pairs in
$\{-h/3,0,h/3\}^3$. Place copies of the same packet at the two
offsets, rescaling the ball to radius $r$ and normalizing each
packet to the assigned squared $L^2$ norm for normalized torus
volume. For a zero mass take zero. The supports have disjoint
interiors, also across periodic cell boundaries. Continuity in
$L^2$ follows from continuity at nondegenerate parameters and
vanishing norm as any mass tends to zero. The use of several
perpendicular options avoids a discontinuous choice of frame.

Call the summed field $U$. Its energy is the total trace. On
a constant test the integrated stress replacement costs at most
$15/P^2$ by (5). For a variable test, the first Taylor term
at the node vanishes by evenness and the paired offsets. The
remaining test variation is at most
$K^2(3h/2)^2/2$ in Frobenius norm, since the support lies within
coordinate distances $h/2$ of the node. Summing the grid and
packet errors gives
$$
 \rho(D(U\otimes U)-x)
 \le \delta/100+(3/2)K^2h^2+15/P^2 .                     \tag{6}
$$
The packets are compactly supported *before* frequency truncation.
Their sum is divergence-free in $H^2$, and disjointness also
applies to their weak derivatives of order at most two. Thus
$$
 \|(-r^2\Delta-P^2)U\|_2\le7.7P .
$$

## 4. Truncation and exact matching

Put $N=\lceil1500K/\delta\rceil$, $W=P_N U-P_{2K}U$ and
$\Lambda=P/r$. The integer rounding gives
$$
 960K/\delta\le\Lambda<1000K/\delta.
$$
Removing frequencies outside the band changes the stress by a
*quadratic* tail error on the measured coefficients. Indeed take
$A$ to be the part of $U$ with
$\|k\|_\infty\le3K$ or $\|k\|_\infty>N-K$. Every omitted frequency
can pair into the measured cube only with a frequency in $A$.
For these enlarged tails,
$$
 \left|r^2|k|^2-P^2\right|\ge .99P^2
$$
by the bounds on $\Lambda$, using $|k|\le3\sqrt3 K$ in the low
cube and $|k|>1499 K/\delta$ above. Parseval gives
$\|A\|_2<7.8/P$. If $A'$ retains exactly the frequencies of $A$
in the allowed band, the stress difference after applying $D$
is $D(A\otimes A-A'\otimes A')$. Hence
$$
 \rho(D(U\otimes U-W\otimes W))\le2(7.8/P)^2.
$$
In particular $W$ is solenoidal, has energy at most one and
depends continuously on $x$. Write $T(x)=D(W\otimes W)$. By
(4) and (6),
$$
 p(x-T(x))\le\sqrt6\left(.01+\frac{3}{32}
                   +\frac{15+2(7.8)^2}{1600}\right)\delta
 < \delta/2 .
$$
For $p(y)\le1/(1+\delta)$ the continuous map $x\mapsto y+x-T(x)$
sends the compact convex set $B$ into itself. Brouwer gives
$T(x)=y$. Take $y=F/((1+\delta)p(F))$ and scale $W$ by
$\sqrt{(1+\delta)p(F)}$ for $F\ne0$. For zero use zero. This
proves (2) with exact measured coefficients. The finite-dimensional
compact-fibre selection in the companion note gives a Borel
solution if needed.

For example $\delta=1$ gives a cutoff $1500K$ with energy at
most $2p(F)\le2\sqrt6\,\rho(F)$. This is separate from the much
narrower band available with the Fourier coefficient sum cost.

## 5. A matching obstruction

Let $F=-K\sin(Kx_1)e_2$. The test
$\phi=-2\sin(Kx_1)e_2/K$ has
$H_\phi=(e_1 e_2^T+e_2 e_1^T)\cos(Kx_1)$, so $p(F)\ge1$.
The probability measure uniform on the $K$ planes
$x_1=2\pi j/K$, with normalized area on each, times the projector
onto $(e_1+e_2)/\sqrt2$ gives $DR=F$. The only nonzero measured
stress frequencies apart from zero are $\pm K e_1$ and the Leray
projection drops the longitudinal part. Thus $p(F)=1$.
The dual test divided by $\sqrt2$ also gives
$\rho(F)\ge1/\sqrt2$. The same plane measure times
$(e_1e_2^T+e_2e_1^T)/2$ gives the reverse bound by (4), so
$\rho(F)=1/\sqrt2$.

For any lift put $C=\cos(Kx_1)$, $S=\sin(Kx_1)$, $a=W_1$ and
$R=(W_2-Ca,W_3)$. The excess energy obeys the exact identity
$$
 e=\|W\|_2^2-1=\|Sa\|_2^2+\|R\|_2^2 ,
$$
since $2\int Ca W_2=1$. Zero excess is impossible even for
$W\in L^2$, since it would force
$a=0$ almost everywhere.

Suppose now $W$ has bandwidth $N>2K$ and $e<1/12$ (otherwise
(3) follows directly). By Cauchy–Schwarz,
$1/4\le\|a\|_2^2(1+e-\|a\|_2^2)$, so $\|a\|_2^2>1/3$.
The solenoidal condition is
$$
 (\partial_1+C\partial_2)a
 =-\partial_2 R_1-\partial_3 R_2.
$$
The right side has $L^2$ norm at most $\sqrt2 N\|R\|_2$,
since $C$ does not enlarge the transverse bandwidth. Multiply
by $a\sin(2Kx_1)$, integrate by parts, and write
$s=\|Sa\|_2$, $b=\|R\|_2$. This gives
$$
 K\|a\|_2^2
 \le 2Ks^2+2\sqrt2 N s b
 \le (K+\sqrt{K^2+2N^2})(s^2+b^2)\le 2Ne .
$$
The middle inequality uses the larger eigenvalue of the real
two-by-two quadratic form. This proves (3). It shows the cost
of the divergence constraint when a sharp stress must concentrate
on planes transverse to its own direction.

The gradient cost is sharp in order too. For a smooth lift let
$\ell\in\mathbb Z^2$ index transverse Fourier frequencies and
$\alpha_\ell=\|a_\ell\|_2^2$,
$e_\ell=\|Sa_\ell\|_2^2+\|R_\ell\|_2^2$, using $x_1$ norms.
The same integration by parts at each $\ell$ (taking real parts
after conjugation) gives
$$
 K\alpha_\ell\le (K+\sqrt{K^2+|\ell|^2})e_\ell
                \le(2K+|\ell|)e_\ell .
$$
For $\alpha=\sum_\ell\alpha_\ell>1/3$, Jensen applied with weights
$\alpha_\ell/\alpha$ to $1/(2K+t)$ and Cauchy–Schwarz imply
$$
 e\ge \frac{K\alpha}{2K+\|\nabla W\|_2/\sqrt\alpha},\qquad
 \|\nabla W\|_2\ge\frac{K}{6\sqrt3\,e}\quad(0<e<1/12).
$$
The upper construction at $\delta=e$ gives lifts of excess at
most $e$ with gradient $O(K/e)$ by Parseval.

## 6. Exact leading coefficient for the shear

For this example one can go beyond the uniform rate and obtain
$$
 \lim_{N/K\to\infty}\frac{N}{K}\big(\mathcal E_N(F)-1\big)
                  =\frac1{2\sqrt2}.                              \tag{7}
$$
Indeed for optimal lifts $e\to0$ by (2), hence
$\|a\|_2^2\to1/2$ by the Cauchy–Schwarz inequality used above.
The estimate with $K+\sqrt{K^2+2N^2}$ gives the lower limit.

For the upper limit choose
$$
 m=\lfloor 2\sqrt2\,N/K\rfloor,\quad J=\lceil m^{3/4}\rceil,
 \quad q=(q_2,q_3)=(N-KJ,N),\quad
 \psi=q_2(x_2-x_1)+q_3x_3.
$$
Here $q_2>0$ eventually. Let $f=f(x_1)$ be a positive multiple of
$$
 \sum_{|j|\le J}{2m\choose m+j}e^{ijKx_1},
 \qquad \int f^2\cos(Kx_1)=1/2 .
$$
The coefficients ensure a real function with a positive normalizing
moment. Define
$$
 W=\sqrt2\left[f\cos\psi\,(e_1+e_2)
       -\frac{f'\sin\psi}{|q|^2}(q_2 e_2+q_3 e_3)\right].
$$
The two parts of the divergence cancel. The third frequency
coordinate has magnitude $N>2K$ and the first has magnitude
at most $q_2+KJ=N$. Only the transverse mean of the stress
can reach the measured cube. Its $12$ entry is $f^2$ and its
$13$ entry is zero. As $f^2$ uses multiples of $K$, the measured
output is exactly $-K\sin(Kx_1)e_2$ after projecting away the
first coordinate.

Put $c=\int f^2\cos(Kx_1)/\int f^2$ and
$v=\int(f')^2/(K^2\int f^2)$. Without truncation at $J$,
Vandermonde's identity and the variance of the hypergeometric
law with parameters $(4m,2m,2m)$ give
$$
 c=\frac{\binom{4m}{2m-1}}{\binom{4m}{2m}}
   =\frac{2m}{2m+1},\qquad v=\frac{m^2}{4m-1}.
$$
Equivalently the weights in $v$ are
$\binom{2m}{m+j}^2/\binom{4m}{2m}$, the distribution of the
number of marked items minus $m$ in a draw of $2m$ from $4m$
with $2m$ marked. Truncation changes both ratios by less than
any inverse power of $m$ asymptotically. Indeed for $0\le j\le m$
$$
 \frac{\binom{2m}{m+j}}{\binom{2m}{m}}
 =\prod_{i=1}^j\left(1-\frac{2i-1}{m+i}\right)
 \le e^{-j^2/(2m)} .
$$
Each dropped sum has only polynomially many terms and at most
quadratic weights, and the common denominator includes the square
of the central term. Finally
$$
 \|W\|_2^2=\frac1c\left(1+\frac{K^2 v}{2|q|^2}\right)
 =1+\frac1{2m}+\frac{K^2m}{8|q|^2}+o(K/N).
$$
Since $|q|\sim\sqrt2 N$ and $m\sim2\sqrt2 N/K$, this proves
(7). The leading coefficient here applies to this specific shear.

## 7. The sharp stress comparison and failure of symmetry

For an atom at the origin put $F_K=D(e_1e_1^T\delta_0)$. Then
$$
 p(F_K)\longrightarrow 1,\qquad
 p(-F_K)\longrightarrow 2,\qquad
 \rho(F_K)\longrightarrow\sqrt{2/3}.                        \tag{8}
$$
The upper bounds follow respectively from the atom, the positive
stress $(I-e_1e_1^T)\delta_0$ and the traceless stress
$(e_1e_1^T-I/3)\delta_0$ using (4). Thus $\sqrt6$ in (4) is
optimal uniformly in $K$, and calling $p$ a norm would be incorrect.
The asymmetry factor two is also best possible, since
$(\operatorname{tr}R)I-R$ is positive of double trace and maps
to $-DR$.

For the lower bounds, any fixed real traceless symmetric matrix
$B$ can be approached by strains $H_\phi(0)$ of solenoidal test
polynomials while $H_\phi$ stays uniformly within $o(1)$ of
the segment from zero to $B$. Indeed put
$Q(x)=((Bx)\times x)/3$, so $\nabla\times Q=Bx$. Choose a
smooth cutoff $\eta$ equal to one on $(-\infty,0]$, zero on
$[1,\infty)$, with values in $[0,1]$. On a small Euclidean ball
inside the torus put
$$
 \chi_j(x)=\eta((\log|x|+2j)/j),\qquad
 \phi_j=-\nabla\times(\chi_j Q).
$$
Extend the cutoff by one at zero and by zero outside its support.
It has $|x||\nabla\chi_j|+|x|^2|\nabla^2\chi_j|=O(1/j)$, hence
the strain is $\chi_j B+O_B(1/j)$ and equals $B$ at zero. Take
tensor Fejér means of $\phi_j$ with $K$ sufficiently large for
each fixed $j$. They preserve the mean-free divergence constraint
and approximate the strain uniformly. A factor tending to one
restores the exact upper strain or Frobenius bound. Apply this
with $B=\operatorname{diag}(1,-1/2,-1/2)$ for $p(F_K)$,
$B=\operatorname{diag}(-2,1,1)$ for $p(-F_K)$, and
$B=(e_1e_1^T-I/3)/\sqrt{2/3}$ for $\rho(F_K)$. The evaluations
at zero give (8) by taking $K\to\infty$ first.

## 8. Sharp two-sided comparison

For every symmetric positive matrix $R$,
$$
 \|R-(\operatorname{tr}R)I/3\|_{\rm F}^2
 =\operatorname{tr}(R^2)-(\operatorname{tr}R)^2/3
 \le (2/3)(\operatorname{tr}R)^2.
$$
The trace term is invisible under $D$. Apply this pointwise to
the positive trace-measure density and test against the dual of
$\rho$ to sharpen (4) to
$$
 \sqrt{3/2}\,\rho(F)\le p(F)\le\sqrt6\,\rho(F).
$$
The two atom limits in §7 show both constants are best possible.
In particular a positive trace *gauge* is needed. Symmetrizing
would lose the directional distinction in that example.

### A smooth minimizer without a polynomial minimizer

For a dual optimizing strain $H_\phi$, a lift $W$ minimizes cost
at $p(F)$ precisely if $(I-H_\phi)W=0$ almost everywhere. This
follows by integrating the nonnegative quadratic form. Hence for
nonzero $F$ an $L^2$ minimizer is impossible unless the
trigonometric polynomial $\det(I-H_\phi)$ vanishes identically.
Indeed a nonzero trigonometric polynomial has a zero set of measure
zero by induction on the variables and Fubini. The plane shear in §5 fails this necessary condition.

In contrast consider the helical field
$$
 s=Kx_1,\quad v=(1,\cos s,\sin s),\quad
 F=(K/2)(0,-\sin s,\cos s),\qquad
 \phi=(2/K)(0,-\sin s,\cos s).
$$
The test has
$H_\phi=e_1(v-e_1)^T+(v-e_1)e_1^T$, with eigenvalues $1,0,-1$
and top eigenspace $\mathbb R v$. Its pairing with $F$ equals
one. The smooth field
$$
             W=v\cos(3Kx_2-3\sin s)
$$
is divergence-free because $\operatorname{div}v=0$ and
$v\cdot\nabla(3Kx_2-3\sin s)=0$. All Fourier frequencies have
second component $\pm3K$. The transverse mean of its stress
is $vv^T/2$, and only this mean reaches the measured cube.
Its projected divergence is exactly $F$. Also $\|W\|_2^2=1$,
so $p(F)=1$ and the infimum is attained smoothly.

No admissible trigonometric polynomial achieves equality. Such a
field would have the form $v\,a$ with $a=W_1$ polynomial and
$v\cdot\nabla a=0$. For transverse frequency $(b,c)\ne(0,0)$
the corresponding polynomial $a_{bc}(x_1)$ must satisfy
$$
       a_{bc}'+i(b\cos s+c\sin s)a_{bc}=0 .
$$
If its largest nonzero Fourier index were $j$, the coefficient
at $j+K$ would give $(ib+c)\widehat a_{bc}(j)/2=0$, impossible.
The remaining transverse zero mode is constant, hence ruled out
by the hidden gap. Finite-dimensional compactness of bounded
sublevels gives $\mathcal E_N(F)>1$ for every finite $N$.

### Exact correction with faster than polynomial convergence

Let $M\ge9$ be an integer and $V=P_{MK} W$. This preserves
solenoidality and the $\pm3K$ second component. In the exponential
representation of the phase, the degree $M-1$ Taylor polynomial
in $\sin s$ gives a field within the cube after multiplication by
$v$. Taylor's integral remainder for an imaginary exponent is at
most $3^M/M!$. Thus
$$
 t=\|V-W\|_2\le\sqrt2\,3^M/M!.
$$
For $G=F-D(V\otimes V)$ only frequencies $\pm K e_1$ can
remain. The second coordinate cancels and all first coordinates
are multiples of $K$. For either sign, Cauchy–Schwarz gives
$|G_k|/|k|\le(\|V\|_2+\|W\|_2)t\le2t$.

Apply [the narrow-band construction](HIDDEN_STRESS.md) to $G$ with
$B=8K$. The correcting field $Z$ has energy at most $100t$ and
frequencies in the six radius-$K$ cubes about $\pm8Ke_j$.
The second coordinate of any such frequency has distance at
least $2K$ from both $\pm3K$. Hence $Z$ is orthogonal to $V$
and mixed stresses miss the measured cube. The finite lift
$V+Z$ is exact and proves
$$
 1<\mathcal E_{MK}(F)\le 1+100\sqrt2\,3^M/M!.
$$
This is consistent with the uniform worst-case rate. It exhibits
a different concentration mechanism for a different target.

## Verification

Run `python3 -B checks/verify_positive_stress.py` and
`python3 -B checks/verify_hidden_stress.py`. The checks reproduce
constant margins, packet moments, helical tests and exact finite
shear identities. The uniform approximation, exactness and asymptotic
statements use the preceding mathematical proofs.
