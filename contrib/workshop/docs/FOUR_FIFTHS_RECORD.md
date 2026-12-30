# Equal increment laws and the cost of an update within one octave

Can the distribution of the velocity increment at **every individual
separation** determine the cost of a quadratic update? Here are two
spatially homogeneous laws with identical such data and different
answers. Both laws can be taken ergodic under spatial translations.
All three frequencies of the measured quadratic interaction lie in
one radial octave, excluding advection by system-scale velocities.

**Theorem.** Fix $0<\epsilon<\delta<1$. For an unbounded sequence of
periodic Fourier cubes of radius $K$ there are two laws with uniformly
bounded $C^{1/3}$ norm and a common viscosity giving unit instantaneous
dissipation and $K\asymp\mathrm{Re}^{3/4}$. The following hold.

* For every displacement the laws agree on the joint vector increment of
  the full and octave-filtered velocities. They agree on individual modal
  powers and work, in both the full field and the isolated octave. No
  joint distribution across different displacements is specified.
* Physical outward transfer in the full field is exactly one from a fixed
  radius to order $K$. The signed longitudinal third moment averaged
  over space and direction, divided by separation, tends to $-4/5$
  whenever $r\to0$ and $Kr\to\infty$.
* The complete quadratic response returning to the octave from the
  octave has $L^2$ norm comparable to $K^{1/3}$ on each law. On the
  first, a linear map suffices at relative RMS error $\epsilon$.
  On the second, relative RMS error $\delta$ requires
  $\Theta_{\epsilon,\delta}(K^3)$ fixed nonlinear output directions
  even with a free affine map of the full input.

The first example changes the sense of rotation of one polarized
shear. Its Hermitian mode covariances can differ. Section 5 gives a
second example retaining even these covariances and identical target
norms. It uses a mixture of two translation orbits on one side and
gives an exact error curve for a smaller output band. The costs here
are for the specified filtered target.
The [cubic gap](CUBIC_GAP.md) addresses the full update under a
stronger observation rule and different statistical hypotheses.

## 1. What is measured

Use Haar probability on the $2\pi$ torus with Fourier waves $e^{ik\cdot x}$,
including both signs. Write $N(u)=\mathbb P_K\nabla\cdot(u\otimes u)$
for the positive convective term with Leray projection and cutoff to
$[-K,K]^3$. All velocities are real, solenoidal and of spatial mean zero.
Define

$$
 w_k(u)=\operatorname{Re}\overline{u_k}\cdot N(u)_k,\qquad
 W_b(u)=\sum_{|k|\le b}w_k(u).
$$

For $\partial_t u=-N(u)$, $W_b$ is physical outward transfer,
the negative of the energy gain below the cut. Thus $W_b=-\Pi_b$ in
[Self-update flux](SELF_UPDATE_FLUX.md).

Let $m=8^J$, $K=64m$, $J$ a sufficiently large integer, $\rho=m^{-1/3}$.
Let $H$ retain the closed radial octave $17m\le |k|\le34m$. The target
and recorder are

$$
 Y(u)=H N(Hu),\qquad
 \widehat Y(u)=Lu+y_0+\sum_{j=1}^d f_j(u)y_j .
$$

Here $L$ is any fixed real linear map, $y_j$ are fixed real output
fields and $f_j$ arbitrary measurable scalar functions. Relative RMS
error is $(\mathbb E\|Y-\widehat Y\|_2^2/\mathbb E\|Y\|_2^2)^{1/2}$.
We count directions $d$, with no charge for evaluating $L$ or the
scalars. The [increment budget](INCREMENT_BUDGET.md) gives the general
regression formula. Below we use the following elementary special case.

**Translation orbits.** Write $T_a u(x)=u(x+a)$ for uniform $a$.
For any translation-equivariant target, output frequency $k$ on this
orbit has coefficient $e^{ik\cdot a}Y(u)_k$. If $u_k\ne0$, a linear
Fourier multiplier recovers that output exactly, sending $z$ to
$Y(u)_k(u_k^*z)/|u_k|^2$. Conjugate modes give a real map. At an
absent nonzero frequency the output is orthogonal in the translation
variable to every affine function of the input. If $M$ is the output
restricted to any such set closed under negation, the squared error
of any recorder is at least

$$
 \|M\|_2^2-d\max_k |M_k|^2.                                  \tag{1}
$$

Indeed project the prediction onto those frequencies and then off
the span of the projected $y_j$. The affine term cannot improve this
remaining squared error by orthogonality. Each real unit direction
captures variance at most $\max_k|M_k|^2$ by Parseval in $a$. More
precisely the nonzero covariance eigenvalues for one translated
template are $|M_k|^2$ twice for each opposite pair, using real sine
and cosine coordinates. Keeping the leading directions attains the corresponding
spectral tail, since the target itself is a function of the input.
In particular, for the present mean-zero target, two single orbits
with identical input supports and target modal powers have identical
optimal error curves. More
generally every ergodic law for these translations is supported on
one orbit. The orbit average of each bounded continuous function is
invariant, so by ergodicity it equals the law average almost surely.
Intersecting these full-measure sets for a countable family determining
probability laws gives the assertion.

## 2. The common transfer profile

Both examples use the real field $X$. For
$\ell=1,8,\ldots,m$ take waves

$$
 p=(0,0,63\ell),\quad q=(0,8\ell,\ell),\quad r=(0,8\ell,64\ell)
$$

and coefficients $v e_2,v e_1,-i(v/16)e_1$ respectively, with
$v=\ell^{-1/3}$ and opposite conjugates. This version of the shear
calculation in [Self-update flux](SELF_UPDATE_FLUX.md) skips the
measured octave. At the top level $p,r$ have radii at least $63m$,
while all other modes have radius at most $\sqrt{65}\,m$. Thus $HX=0$.

Only $e_2$ advectors act. They preserve the second frequency, so the
last two waves can exchange work only with each other in the same
row, via $p$ or $-p$. The work on $q$ is $8\ell v^3/16=1/2$, on $r$
it is $-1/2$, and the same holds on their opposites. Work on $p$
vanishes. Because $|r|=8|q|$, the radial sums telescope to

$$
 W_b(X)=\mathbf 1_{\sqrt{65}\le b<8\sqrt{65}\,m}.
$$

The octave fields below have all coordinates in $5\mathbb Z$. No
wave of $X$ does. A triad with one $X$ and two such waves is therefore
impossible. Two $X$ waves cannot reach the octave either. Two low
waves sum to at most $2\sqrt{65}\,m<17m$, a top high and a low
have sum of length greater than $34m$, and two top high waves give
zero, a low difference, or a sum above the octave. Hence adding an
octave field with zero modal work leaves the entire profile unchanged.

The energy of each row of $X$ is comparable to $\ell^{-2/3}$.
It follows that $\|X\|_2\asymp1$ and $\|\nabla X\|_2^2\asymp m^{4/3}$.
Summing $O(\ell^{-1/3}\min(1,\ell |h|))$ gives the uniform
$C^{1/3}$ estimate. The additions below have bounded $C^{1/3}$
norm, bounded energy and gradient $L^2$ norm $O(m^{2/3})$ on disjoint
supports from $X$. Thus with unit length, speed $U=\|u\|_2$ and
$\nu^{-1}=\sum_k |k|^2|u_k|^2$, the instantaneous dissipation is
one, $\mathrm{Re}=U/\nu\asymp K^{4/3}$ and the same viscosity works
for every sample in each pair.


### Why the constant is four fifths

Write $S_3(r)$ for the average of
$(\theta\cdot\Delta_{r\theta}u(x))^3$ over space and uniform
$\theta\in S^2$. For any finite solenoidal polynomial in the cube,

$$
 S_3(r)/r=-12\sum_k w_k B(r|k|),\quad
 B(t)=\frac14\int_{-1}^1 (1-y^2)y^2\,
                  \frac{\sin(ty)}{ty}\,dy.                    \tag{2}
$$

To verify the constant, expand the cube. Translation and
$\theta\mapsto-\theta$ leave six times the average of
$(\theta\cdot u(x))^2(\theta\cdot u(x+r\theta))$. For $k\ne0$ take the
third axis along $k$ and set $t=r|k|$. Since $k\cdot u_k=0$, the
translated factor uses only horizontal components. In the other two
factors exactly one index must be vertical and the other equal to that
horizontal index, by azimuthal averaging. Each such angular average is

$$
 \mathbb E_\theta\,\theta_1^2\theta_3 e^{it\theta_3}
 =\tfrac14\int_{-1}^1(1-y^2)y e^{ity}\,dy=it B(t).
$$

Thus there are two identical contractions with
$i k_i (u_i u_j)_{-k}u_{k,j}$. Summed over the components this is
$-N(u)_{-k}\cdot u_k$, since pairing removes the pressure projection.
Opposite waves combine into real work. This proves (2) without
postulating isotropy. Compare the continuum spectral formula in
[McComb, Yoffe, Linkmann and Berera, Appendix A, eq. (A13)](https://strathprints.strath.ac.uk/50699/1/McComb_etal_PRE2014_spectral_analysis_structure_function_isotropic_turbulence.pdf#page=10).

Here $B(0)=1/15$ and $B(t)=O(1/|t|)$ at infinity directly from the
integral. The telescoping work gives exactly

$$
 S_3(r)/r=-12[B(\sqrt{65}\,r)-B(8\sqrt{65}\,mr)]\ \longrightarrow\ -4/5
$$

for every sequence $r\to0$ and $Kr\to\infty$. Together with the
uniform increment upper bound this implies that for each fixed $p>0$
the space and direction averaged **absolute** longitudinal moment is
comparable to $r^{p/3}$ there. Indeed the bounded normalized absolute
increment has third moment bounded below, so it exceeds a positive
constant with uniformly positive probability. These are exponents of
angle averages. There is no assertion of an isotropic field.

## 3. Two ergodic laws

Write $h=2^{-D}m$ for a dyadic block length, with $D\ge5$ fixed and
$J$ sufficiently large that $h$ is integral. To avoid overloading this
index, use $t$ for a displacement below. Choose amplitudes $A,B>0$.
All the new modes have coordinates divisible by five.

* The field $F$ has coefficients $\rho e_3,\rho e_1,\rho e_1$ at
  $m(0,30,0),m(0,-15,25),m(0,15,25)$, respectively.
* With $0\le a<h$ and $x=20m+5a$, take
  $$(G_+)_{(x,0,0)}=\frac{A\rho}{\sqrt h}s_a(e_2+i e_3).$$
  Put $G_-(x_1)=-G_+(-x_1)$. Its coefficients replace
  $e_2+i e_3$ by $-(e_2-i e_3)$.
* With $0\le b,c<h$ and $y=20m+5b,\ z=5c$, take
  $$P_{(0,y,z)}=\frac{B\rho}{h}s_b s_c
                \left(e_1+i\frac{z e_2-y e_3}{20m}\right).$$

Always add the conjugate negatives. Use Rudin–Shapiro signs $s_a$,
the coefficients of $f_h$ in the recursion
$f_1=g_1=1$, $f_{2l}=f_l+z^l g_l$, $g_{2l}=f_l-z^l g_l$.
On the unit circle $|f_h|^2+|g_h|^2=2h$. Thus after normalization the
shear sum and the two independent sums in the packet are uniformly
bounded. The coordinate weights $y/m,z/m$ preserve this estimate by
Bernstein's inequality for trigonometric polynomials, since all
frequencies are $O(m)$. Hence the added fields are $O_{A,B}(\rho)$ in
supremum and $O_{A,B}(m\rho)$ in gradient supremum. Interpolating the
two increment bounds proves the uniform $C^{1/3}$ estimate.

Take the two laws to be uniform translates of
$u_\pm=X+F+G_\pm+P$, respectively. Each law is translation ergodic,
as a factor of Haar measure under the full translation action.
Only $G_\pm$ depends on the first spatial coordinate. Its increment
satisfies $\Delta_tG_-(a_1)=\Delta_tG_+(-a_1-t_1)$. The change of
variable $a_1\mapsto-a_1-t_1$ fixes all other increments and preserves
Haar probability. This gives equality in distribution for the full
and octave increments taken together at any one displacement. The
transformation depends on the displacement. Every individual Fourier
input power agrees, though the imaginary off-diagonal covariances of the
shear change sign.

### All the interactions in the octave

Decompose $Y(u_\pm)=Y_F+E+M_\pm$, where $Y_F=HN(F)$, $E$ is the
cross term of $F,P$ and $M_\pm$ the cross term of $G_\pm,P$,
always projected and restricted to $H$. To check exhaustiveness and
orthogonality, the following frequencies are given in units of $m$.

* The shear has zero self-advection. Shear plus $F$ has length at
  least $\sqrt{20^2+15^2+25^2}>34$. The packet added to itself gives
  a small difference of length below one or an absolute second
  frequency at least 40.
* In $F$ only the $e_3$ wave acts as advector. It exchanges the two
  $e_1$ waves. The other shifts have absolute second frequency 45.
  Thus $Y_F$ is supported on those two waves and their negatives, with
  coefficient magnitude $25m\rho^2$ at each. It has norm
  $50m^{1/3}$ and all its modal work vanishes by the real input phases.
* The $F,P$ terms with the $e_3$ wave have absolute second frequency
  near 10 or 50, outside the octave in these sums. The other terms
  reaching $H$ have absolute second frequency near 5 and third near
  25, absent in the input. In particular $E$ is orthogonal to $Y_F$.
  Since $\|F\|_\infty\le6\rho$ and $\|P\|_2\le\sqrt5 B\rho$,
  $\|E\|_2\le 2(34m)\|F\|_\infty\|P\|_2<1000 B m^{1/3}$.
* Each signed shear wave plus each signed packet wave gives a distinct
  frequency $k=(x,y,z)$ of radius between $28m$ and $29m$. All
  $4h^3$ are absent from both full inputs, with nonzero first and
  second coordinates. They support $M_\pm$, disjoint from $E,Y_F$.

This also proves zero work on every octave mode. Section 2 now applies
to the full fields.

## 4. Cancellation and the number of directions

For a signed sum above put $\alpha=\operatorname{sgn}x$,
$\beta=\operatorname{sgn}y$, $d_0=5h$, and $\tau=+1,-1$ respectively.
Strip off the common factors of modulus $AB\rho^2/h^{3/2}$, including
the derivative's $i$ and the signs. The remaining coefficient is the
projection onto $k^\perp$ of

$$
 C=(y+i\alpha\tau z)\left(e_1+i\frac{z e_2-y e_3}{20m}\right)
      +x(e_2+i\alpha\tau e_3).
$$

At $k_0=20m(\alpha,\beta,0)$ this is
$\alpha\beta k_0+20mi(\tau-1)e_3$ before projection. Each coordinate
changes by at most $d_0$. In the first product the scalar changes by
at most $2d_0$, the vector has norm below $3/2$ and changes by at most
$2d_0/(20m)$. The second product changes by at most $3d_0/2$. Thus
$|C-C_0|\le7d_0$. Subtract $\alpha\beta k$ before projecting. This
costs at most $2d_0$ in the comparison with $C_0-\alpha\beta k_0$.
The projection changes the latter pure third component by at most
$40m|z|/|k|\le2d_0$. Consequently the projected magnitude is at most
$12d_0$ for $+$ and between $38m$ and $42m$ for $-$.

Put $L_*=AB$. Summing over the $4h^3$ signed modes gives

$$
 \|M_+\|_2\le120 L_* (h/m)m^{1/3},\qquad
 76 L_* m^{1/3}\le\|M_-\|_2\le84 L_* m^{1/3},\qquad
 \max_k |(M_-)_k|^2\le 42^2 L_*^2 m^{2/3}/h^3 .
$$

Choose $B=\epsilon/100$, $L_*=10/\sqrt{1-\delta^2}$, $A=L_*/B$,
and finally $D$ so $h/m\le\epsilon/(6L_*)$. These choices stay fixed
as $J$ increases. A linear Fourier multiplier recovers $Y_F$ exactly
on the first orbit. The omitted terms have combined norm at most
$30\epsilon m^{1/3}$, while $\|Y(u_+)\|_2\ge50m^{1/3}$.

On the second orbit, relative error at most $\delta$ implies by (1)

$$
 d \max_k |(M_-)_k|^2
 \ge (1-\delta^2)\|M_-\|_2^2
       -\delta^2(\|Y_F\|_2^2+\|E\|_2^2)
 \ge \tfrac12(1-\delta^2)\|M_-\|_2^2 .
$$

Here the subtracted term is at most $2600m^{2/3}$. Hence
$d\gtrsim (1-\delta^2) h^3$, which is cubic in $K$ for fixed
tolerances. The upper bound is the ambient real dimension. Both
target norms are comparable to $K^{1/3}$ with constants depending on
the tolerances. They need not coincide. In contrast, reflecting the
**whole** template on a single orbit leaves the error curve unchanged,
since it acts isometrically on both the input and target.

## 5. Exact profile on a mirror mixture

A second construction retains equality of the full Hermitian modal
covariances, the full and intraband response norms, and even the
individual response powers. It gives up ergodicity for the second
law. Keep $X,H$ from Section 2 and set $h=m/32$, $M=h^3$. Let $c$ be
the nearest multiple of five to $9m$, $A>0$, and put

$$
 G=A\rho\cos(2cx_1)e_2,\qquad u=X+G+P .
$$

For $\sigma=\pm1$ and $0\le a,b,d<h$ put

$$
 \begin{split}
 k&=(\sigma c+5a,\,2c+5b,\,2c+5d),\\
 P_k&=\frac{\rho}{2\sqrt M}s_a s_b s_d
             \frac{18m}{k_2}
             \frac{(0,-k_3,k_2)}{\sqrt{k_2^2+k_3^2}},
 \qquad P_{-k}=P_k .
 \end{split}
$$

The signs are as above. These four blocks are disjoint. To check
$\|P\|_\infty=O(\rho)$, every prefix of the length-$h$ sign polynomial
is $O(\sqrt h)$ on the circle. The recursion splits a prefix into
aligned blocks of distinct dyadic sizes $l$, each a shifted signed
$f_l$ or $g_l$, so the geometric sum gives this estimate. In the last
two indices the vector weight is a smooth function of $k_2/m,k_3/m$
on a fixed positive rectangle. Its boundary variations and the sum of
absolute mixed first differences are bounded by the first and mixed
derivative bounds times the side lengths and area. Summation by parts
in both variables therefore costs $O(h)$, by the product of the two
prefix estimates. The remaining first index costs $O(\sqrt h)$.
This proves the supremum bound and Bernstein gives the same uniform
regularity as before. All octave coefficients are real so octave
work vanishes. Section 2 still applies.

With $R v(x)=-v(-x)$, take uniform translates of $u$ for the first
law. For the second take uniform translates of either $u$ or $Ru$
with independent equal probabilities. Then
$\Delta_t Rv(x)=\Delta_t v(-x-t)$ and $NR=RN$. The filters commute
with $R$. Thus at each displacement the joint vector increment laws
agree for full and filtered velocities. Work and response powers
agree at every mode. The input modal covariance matrices also agree
because each coefficient is a scalar times a real vector.

Let $Q$ retain $26m\le |k|\le28m$. Exactly on $u$,

$$
 Z=QY(u)=\frac{A\rho}{2}\partial_2P,\qquad
 |Z_k|=\frac{9 A m^{1/3}}{2\sqrt M}\quad(k\in\operatorname{supp}P),
 \qquad \|Z\|_2=9A m^{1/3}.                                 \tag{3}
$$

Indeed $G\cdot\nabla P$ shifts each wave by $\pm2c e_1$. One shift
lands on the other copy with the same coefficient, and the other
has first component near $\pm27m$ with second and third near
$\pm18m$, above the octave in length. These vectors remain transverse
because the polarization has no first component. Both $P\cdot\nabla G$
and $G\cdot\nabla G$ vanish. For $P,P$ sums the absolute second
frequency is either above $34m$ or below $5h$. In the latter case
the third is also below $5h$ in absolute value and the first has
magnitude at most $2c+5h$. Hence none reaches $Q$. This proves (3).

Write $V=Y(u)-Z=HN(P)$. It is orthogonal to $Z$ and
$\|V\|_2\le C m^{1/3}$ independently of $A$, by the supremum and
gradient bounds. All coefficients of $Y(u)$ are purely imaginary,
so $RY(u)=Y(u)$. On the first law the linear map
$(A\rho/2)\partial_2 Q$ recovers the translate of $Z$ from the full
input. On the second law, $Z$ is orthogonal in expectation to every
affine predictor. The input averaged over the binary choice has no
octave component, and all remaining frequencies are orthogonal to
those of $Z$ in the translation variable. Each of the $4M$ real
nonzero covariance eigenvalues of the translated $Z$ is
$\|Z\|_2^2/(4M)$. Projecting off the nonlinear span as in (1) and
attaining the bound by projecting the exact target onto the leading
directions gives

$$
 \frac{\text{optimal mean squared error for }QY}{\|Z\|_2^2}
 =\begin{cases}
   0 & \text{first law},\\
   \max(0,1-d/(4M)) & \text{second law}.
  \end{cases}                                                \tag{4}
$$

The laws are genuinely different. The linear relation in (3) persists
under translation of $u$ and has opposite sign on translates of
$Ru$, so the second law mixes distinct orbits.

For all of $Y$ the squared loss is at least that on its $Q$
component. The full $Y$ also has an exact spectral prescription. The
residual powers on the first law are $|V_k|^2$. The support of $V$
misses $P$ by the $Q$ calculation and misses the shear since
$k\cdot P_p=0$ at either shear frequency $k$ for every $p$. There
is no $X$ in $H$. On the second law the entire target is orthogonal
to the affine predictors by the same binary average, so the residual
powers are $|V_k|^2+|Z_k|^2$. In each case sort the signed list and
sum the entries after the first $d$ to obtain the optimal squared
loss.

Take $A$ sufficiently large, fixed with $m$ varying, so
$\|V\|_2/\|Z\|_2\le\epsilon$ and
$\delta^2(1+\|V\|_2^2/\|Z\|_2^2)\le(1+\delta^2)/2$.
Then the first law has a linear solution at relative error $\epsilon$
while the second needs $d\ge2(1-\delta^2)M$ at relative error
$\delta$. This proves the cubic gap with identical response norms.

## 6. What these examples do and do not imply

The first pair is ergodic for translations. Neither pair is stationary
under ordinary Galerkin Euler or Navier–Stokes dynamics with forcing
confined to frequencies of radius less than $17m$. A missing mode
of every sample has nonzero instantaneous derivative.

* In Section 3 take $k=(20m,30m,0)$. The only pair reaching it is
  the central positive shear wave and the $e_3$ wave of $F$. The
  transverse $e_3$ response from shear advection is nonzero on
  both laws. No other wave with first coordinate zero has the
  required second coordinate.
* In Section 5 use $k=(3c,2c,2c)$. Only the shear and
  $(c,2c,2c)$ packet wave contribute. Packet sums have the wrong
  second coordinate and the third coordinate of any $X$ wave
  excludes it modulo five in a mixed sum. This response is again
  transverse and nonzero, including on the reflected orbit.

Both modes are retained by the cube. A diagonal viscosity contributes
zero at a missing mode. A stationary law supported on its vanishing
would force that coefficient to remain zero almost surely at all
rational times and hence, by continuity, at all times. This
contradicts the derivative. Spatial homogeneity alone cannot justify
time stationarity.

The transfer plateau and four-fifths limit come from $X$, outside the
tested octave. The tested interactions themselves have zero work
on every occupied mode. Thus the examples isolate the failure of
identification from the stated measurements. They do not show an
inertial-range cascade sustained by these interactions. The measured
quantity is $HN(Hu)$ and the full input is available to the recorder.
A cost gap for this filtered target need not hold for $N(u)$ at fixed
relative error. The count prices fixed output directions after a free
affine map. The identity $K^3\asymp\mathrm{Re}^{9/4}$ here alone says
nothing about the algorithmic exponent of matrix multiplication.

## 7. Reproduction

Run `python3 -B checks/verify_four_fifths_record.py` with Python 3.10+
and optionally add `--large`. Sparse integer convection and rational
projection reproduce the ergodic example for $m=4096,h=4$ and
optionally $m=32768,h=16$, at $\epsilon=1/4$ and $\delta^2=21/25$.
The mirror checks use $m=64,h=2$ and a smaller packet
$m=512,h=4$ with the same support argument. They strip the real packet
normalization in the convolution, then restore its square for the
spectrum in (3) and check every budget in (4). Both examples check
modal work, six angular Taylor coefficients by direct integration of
monomials, the missing-mode witnesses and joint increment histograms
on a $3^3$ grid. The finite module `lean/core/MirrorBudget.lean` gives reindexing,
contrast and energy implications with explicit assumptions. The
all-displacement statements, regularity estimates
and asymptotic bounds come from the proofs above.
