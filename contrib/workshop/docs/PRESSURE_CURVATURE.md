# Pressure, acceleration and modal curvature on a common flux plateau

This construction strengthens [the matched flux example](MATCHED_FLUX.md)
for instantaneous smooth unforced Navier–Stokes data on the ordinary
three-torus. The input is the full measured velocity at time zero.
One finite law allows **zero real products** to compute the actual
measured update exactly. The other costs **exactly $m^3+1$** for
exact prediction and needs more than $0.97m^3$ products
at 10% relative RMS error, where $K=448m$ is the measurement cutoff
and $m\ge3$ is any odd integer. In fact the orders separate at every
fixed relative RMS tolerance below one. The circuit uses real scalar products of two input or intermediate
values and free real affine operations. The result holds both for projected convection and the
negative measured derivative, given the law.

The two laws can be coupled to agree on

* the whole measured velocity and the whole measured pressure,
* every velocity Fourier mode's energy and its **first two time
  derivatives**, at **all** frequencies,
* every Fourier mode's acceleration outer product and pressure
  power, even outside the measured cube, and
* the entire instantaneous radial and cubic transfer curves.
  The physical outward radial flux equals one on an interval
  with logarithmic length growing like $\log K$.

In fact the additional modal statistics are fixed over **all**
samples. The lower bound still holds when they and the current
measured pressure are supplied as extra affine inputs. The proof
uses four shears with a coordinated pressure cancellation and a
finite residue test for closed quartets. It does not require a
fixed point or a bandwidth ratio growing with $K$. Initial
frequencies fit within $4K$ in maximum norm. There is no claim
about stationarity or a common time history. "Acceleration" here
means the Eulerian time derivative.

## 1. Background and three visible coefficients

Use period $2\pi$, normalized measure, both signs in norms, cube
filter $P_K$ and $\mathcal N(U)=\mathbb P[(U\cdot\nabla)U]$.
Kinetic energy is $\frac12\|U\|_2^2$. The pressure has zero mean.
Take orthogonal integer vectors
$$
 a=(-1,2,-2),\qquad b=(-2,1,2),\qquad c=(2,2,1)
$$
of length three, so $a\times b=3c$. Put
$$
 J=\lfloor\log_2 m\rfloor,\qquad
 \ell=1,2,\ldots,2^J\text{ in powers of two},\qquad
 w_\ell=(3\ell)^{-1/3}.
$$
Prescribe the background $X$ by
$$
 3\ell a\mapsto w_\ell b/3,\quad
 \ell(a+2b)\mapsto w_\ell c/3,\quad
 \ell(4a+2b)\mapsto -i w_\ell c/12
$$
with conjugates at all negative frequencies, here and throughout.
This is the usual three-wave [outward flux computation](SELF_UPDATE_FLUX.md)
rotated and dilated by three. Only the $b$ polarization advects.
The $b$-direction coordinate fixes the passive octave, and the
$a$-direction difference then fixes its advecting octave. The
two passive pairs have real convection work $+3\ell w_\ell^3=1$
and $-1$ respectively, with both signs counted. The axial modes
do zero work. The radii of the passive pairs are $3\sqrt5\ell$
and $6\sqrt5\ell$. Thus the outward convention
$\sum_{|k|\le r}\operatorname{Re}\bar U_k\cdot\mathcal N(U)_k$
gives unit flux on $[3\sqrt5,6\sqrt5\,2^J)$.

Choose a site $s=(s_1,s_2,s_3)$ uniformly on $(\mathbb Z/m)^3$,
independent fair signs $\epsilon,\eta$, and $\omega=\exp(2\pi i/m)$.
At the three representative frequencies $(a+b),4(a+b),19(a+b)$
add the measured coefficients
$$
       (c/48)\epsilon\omega^{s_1},\qquad
       (c/48)\eta\omega^{s_2},\qquad
       (c/48)\omega^{s_3}.
$$
Call this field $P$ and write $L=X+P$. The three coefficients
recover the site and both signs because $m$ is odd. All waves
are transverse, and $\|k\|_\infty\le\max(10m,57)\le19m$.
The markers have zero self-advection and the total measured
field has identically zero pressure because only the $b$-polarized
parallel shears advect, only the $c$-polarized waves respond,
and those outputs are perpendicular to all wavevectors involved.

## 2. Four explicit hidden shear packets

Use a hidden amplitude $R=m^{-1/3}$ and carrier $B=3K$.
Define the arithmetic progressions and triangular weights
$$
 x_i=7(40m+2i+1),\qquad l_t=7(20m+t),\qquad
 y_d=z_d=7(40m+d),\qquad c_d=\min(d+1,2m-1-d)
$$
for $0\le i,t<m$ and $0\le d\le2m-2$.
Thus $y_{t+u}=z_{t+u}=l_t+l_u$. Write $x_*=280m$.
Let $H$ have the following four half spectra, completed by
conjugation:
$$
\begin{array}{c|c|c}
 &\text{wave}&\text{coefficient}\\ \hline
 A&(0,y_d,B+l_t)& (R/m)(c_d/m)(x_*/y_d)e_1\\
 B'&(x_i,0,-B+l_u)&(R/m)e_2\\
 C&(0,B+l_t,z_d)&-(R/m)(c_d/m)(x_*/z_d)e_1\\
 D&(x_i,-B+l_u,0)&(R/m)e_3 .
\end{array}                                                     \tag{1}
$$
They are real shear fields with zero individual self-advection.
The packets are disjoint. Their frequencies are multiples of 7
in **each coordinate**, and have maximum norm strictly between
$2K$ and $4K$. Moreover $\|H\|_2^2=O(R^2)$ by counting, including
all conjugate modes. The lower bound of the same order follows
from the $B'$ packet alone.

In the easy law use $U=L+H$. In the hard law let
$$
 U=L+ H(x+\theta),\qquad
 \theta=\frac{2\pi}{7m}(s_1,s_2,s_3)
                  +\frac{1-\epsilon\eta}{2}\pi e_1 .
$$
The same translation is applied to **all four packets**.
The odd first coordinates of $B',D$ carry the sign product,
and $i\mapsto 2i+1\bmod m$ is a bijection. Each velocity
outer product is preserved.

## 3. Why even the full modal curvatures agree

Partition the support into the fixed background $X$, the three
marked pairs $P$, and the translated hidden field $H$. In any
closed list of at most **four** occupied wavevectors, counting
repetition and signs, the hidden wavevectors sum to zero by
themselves. The markers in each individual marked pair cancel by
themselves too. We prove this slightly stronger property because it
also controls extra observations supplied as free inputs.

* A single hidden wave cannot be balanced by three low ones,
  by size. Three hidden waves cannot be balanced by one low
  wave because all hidden coordinates are divisible by seven, while
  no low wave vanishes modulo seven.
* Suppose two hidden and two low waves close. The two low waves
  must sum to zero modulo seven. The four lines represented by
  $3a,a+2b,4a+2b,a+b$ are distinct over $\mathbb F_7$,
  since $a,b$ are independent modulo seven and the slopes
  in that basis are $0,2,4,1$. In the marker line the three
  multipliers $1,4,19$ are distinct up to sign modulo seven.
  Thus the markers, if present, are opposites. Otherwise the
  two low waves belong to one of the background lines. A
  nonzero sum on such a line has all three coordinates nonzero
  and has both signs, since the generators are
  $(-3,6,-6),(-5,4,2),(-8,10,-4)$. By contrast a hidden pair
  summing in the low range must have opposite **carrier**
  signs on the same axis, by (1). Same-bank differences have
  a zero coordinate. The only remaining pairs are $A+B'$ and
  $C+D$ or their conjugates, with all three coordinates strictly
  positive or all strictly negative. So the two low waves must
  sum to zero exactly. Two hidden and just one low are already
  impossible modulo seven.
* For lists of low waves alone use coordinates in the basis
  $(a,b)$. The sum of these two coordinates is divisible by
  three for every background wave, but not for any marker.
  Thus a single marker is impossible. Three markers cannot
  cancel a background wave, which lies off the marker line.
  A sum of two background waves lies on that line only when
  it is zero or $\pm 6\ell(1,1)$. Indeed the coordinate
  differences for the three types are $3\ell,-\ell,2\ell$,
  so the only nontrivial cancellation uses the second type
  at $2\ell$ and the third at $\ell$ with like signs.
  No two signed marker multipliers sum to $\pm6\ell$ for
  dyadic $\ell$. With markers alone, $19>3\cdot4$ and
  $4>3\cdot1$ force pairwise cancellation in any list of
  length at most four.

For a closed triple of hidden waves alone, their leading carrier
vectors would have to sum to zero since all offsets are below
$294m$ in maximum norm. Three signed coordinate vectors cannot
do that. Hence no added wave contributes real or imaginary
nonlinear work at any occupied mode. The velocity outer products,
including all hidden ones, are fixed. The entire nonlinear work
spectrum therefore agrees with $X$ alone and the outward radial
flux in Section 1 persists.

Choose the common viscosity
$\nu=\|\nabla U\|_2^{-2}$. This gives unit instantaneous
dissipation and $\nu\asymp m^{-4/3}$ by the background shell sum,
the fixed markers and $\|H\|_2^2\asymp m^{-2/3}$ at frequencies
of size comparable to $m$. Thus for unit large length
$\mathrm{Re}=\|U\|_2/\nu\asymp m^{4/3}$. These are initial
data for smooth local solutions. The entire comparison is at
the initial instant.

Every monomial of degree at most four in the Fourier coefficients
and their conjugates with total wavevector zero is now fixed
across samples and laws, since all translation phases cancel by
the proved property. For unforced viscous flow the coefficient
$\partial_t\widehat U_k$ is a sum of linear and quadratic terms
of total wavevector $k$. The pressure
is quadratic with symbol $-k^T\widehat{U\otimes U}_k k/|k|^2$
at $k\ne0$. The second velocity derivative has degree at most
three with the same total wavevector. Therefore the whole modal
outer product of the concatenated velocity, acceleration and
pressure coefficients is fixed for each mode, as is the
second derivative of the velocity outer product. In particular
$$
 \frac{d^2}{dt^2}\frac{|\widehat U_k|^2}{2}
   =|\partial_t\widehat U_k|^2+
         \operatorname{Re}\overline{\widehat U_k}
                            \cdot\partial_t^2\widehat U_k
$$
agrees even at occupied hidden modes. The same argument covers
the first derivative of every modal nonlinear work and of every
spectral flux. There is no assertion about cross-products
between **different** output frequencies.

## 4. The actual pressure and measured update

By separation, low-high products do not reach the measured cube.
Only the sums of $A+B'$ and $C+D$ and their conjugates can
contribute there from the hidden field. The individual packet
self-advections vanish, and the other carrier combinations lie
outside the cube. The positive outputs from the hidden interactions are exactly
$$
                       k=(x_i,y_d,z_e),\qquad 0\le d,e\le2m-2 .
$$
Define the two targets $Y=P_K(\mathcal N(U)-\nu\Delta U)$
and $Y=P_K\mathcal N(U)$, using either choice throughout.
Let $Y_0$ denote the corresponding expression applied to $L$.
Since $P$ is a passive shear with zero self-advection and $X$
is fixed, $Y_0$ is affine in the measured data. Its support is
in $\|k\|_\infty\le38m$, disjoint from the measured hidden
response $T=Y-Y_0$.

At a positive output the $e_1,e_2$ polarizations of $A,B'$
give the ordered-pair sum $(y_d,x_i,0)$ times a common
imaginary amplitude divided by $y_d$. The $e_1,e_3$ pair
$C,D$ similarly gives $-(z_e,0,x_i)$ divided by $z_e$.
There are $c_e$ representations of $z_e=l_t+l_u$ and
$c_d$ of $y_d=l_t+l_u$. Consequently in the easy law
$$
 T^0_{ide}=i\,\frac{R^2}{m^3}c_d c_e x_* x_i
                    (0,\,1/y_d,\,-1/z_e).                     \tag{2}
$$
The combined **raw** convection is already transverse.
This proves exact cancellation of pressure in the measured cube,
including all its phases. In the hard law, using the same wavevector
labels, translation gives
$$
           T_{ide}=\epsilon\eta\,
                 \omega^{(2i+1)s_1+d s_2+e s_3}\,T^0_{ide} .  \tag{3}
$$
A single signed measurement of the actual acceleration can see a
difference. For instance choose $2i+1=m$, $d=e=0$ to read
the factor $\epsilon\eta$ directly in the hard law.

## 5. Product lower and upper bounds

For each residue $r\in(\mathbb Z/m)^3$ group the positive
coefficients (2) with
$r=(2i+1,d,e)\pmod m$ and include the conjugate partner.
Write $w_r$ for the resulting sum of squared lengths, counting
both signs. The real coordinate functions on the input
probability space are $\epsilon\eta$ for zero residue and
$\sqrt2\epsilon\eta$ times cosine and sine for each nonzero
residue modulo sign. These $m^3$ functions are orthonormal
by finite Fourier orthogonality. They are orthogonal to every
affine function of the measured data by the two independent
signs. All additional measurements listed above besides velocity
are constant. Each Fourier residue group is nonempty since
$m$ is odd and both $d,e$ cover all residues.

The output coefficient vectors of the orthonormal expansion of
$T$ are mutually orthogonal. Distinct residue pairs have disjoint
support and sine and cosine contributions are in quadrature.
The squared lengths of these vectors are $w_0$ and, for each
nonzero unordered pair $\{r,-r\}$, $(w_r+w_{-r})/2$ twice.
These are the complete nonzero covariance eigenvalues of the
hard-law residual. A circuit with $q$ binary scalar products
and free affine operations has a fixed nonlinear output space
of dimension at most $q$, since the output is affine in its
inputs and gate values. Orthogonal projection off that space
and the affine orthogonality just proved lower bound the error
by the sum after the $q$ largest eigenvalues. This is sharp for
arbitrary measurable scalar features in a fixed output space.
No exact circuit-cost formula for all budgets is asserted.

For explicit bounds use $\lambda_*=(280\cdot40/42)^2 R^4$.
The sum of $c_d^2$ for one residue modulo $m$ lies between
$m^2/2$ and $m^2$. Indeed its two possible contributions
are $(d+1)^2+(m-1-d)^2$ for $0\le d<m$, interpreting a
missing endpoint as zero. The total over all indices is
$(2m^3+m)/3$. Since $280m\le x_i,y_d,z_e\le294m$, (2) gives
$$
 \lambda_*\le w_r\le4(42/40)^4\lambda_*,
 \qquad
 \frac{\|T\|_2^2}{m^3\lambda_*}
   \le 4(42/40)^4\left(\frac{2+1/m^2}{3}\right)^2<2.41 .       \tag{4}
$$
The lower bound includes the factor two for both signs.

To account for the baseline, only the axial part of $X$
advects any measured component. Its supremum norm is at most
$2\cdot3^{-1/3}/(1-2^{-1/3})<7$. Direct summation gives
$$
 \|\nabla L\|_2^2
 \le \frac{30.5\cdot3^{4/3} m^{4/3}}{1-2^{-4/3}}
       +\frac{36(1+16+361)}{256}<17^2 m^{4/3}.
$$
In the first term the coefficient $30.5=2(9+5+20/16)$
already counts the lengths of the *undilated* waves.
The exact dilation factor is $3^{4/3}$. The measured maximum
Euclidean frequency is at most $27m$. Also
$\nu\le 1/\|\nabla L\|_2^2$. Since the last background
octave has $\ell>m/2$, we have
$\|\nabla L\|_2\ge m^{2/3}$. It follows that
$$
 \|Y_0\|_2
 \le 7\|\nabla L\|_2 +27m/\|\nabla L\|_2
 <150m^{2/3}.
$$
This works also without viscosity. By the disjoint supports and
$R=m^{-1/3}$,
$$
 \frac{\|Y\|_2^2}{m^3\lambda_*}
 <2.41+\left(\frac{150}{280\cdot40/42}\right)^2m^{-1/3}
 <3 .
$$
Thus error at most one percent of expected target power implies
$q>0.97 m^3$. For any other fixed relative RMS $\delta<1$,
the baseline fraction tends to zero, and the upper bound for
individual eigenvalues in (4) gives $q=\Omega_\delta(m^3)$.

### Exact cost, including the extra product

The easy law computes $Y_0+T^0$ by an affine map. The hard
law has **exact cost $m^3+1$**. The extra product above the
output-dimension bound is necessary here. We give the proof since
it illustrates what arbitrary depth can achieve in the free affine
model.

Write $D=m^3$. Scalar functions on our finite sample space decompose
uniquely in the two signs as
$$
       f=f_0(s)+\epsilon f_1(s)+\eta f_2(s)+\epsilon\eta f_{12}(s).
$$
Write $V$ for the affine span of all available input functions,
including constants. Its $0$ part depends only on $s_3$. Its $1$
and $2$ parts are in the real two-dimensional first-harmonic
spaces $A(s_1)$ and $B(s_2)$ respectively, and its $12$ part is
zero. These facts still hold with the extra fixed observations. Let
$Z$ be all functions $\epsilon\eta f(s)$, of dimension $D$. Since
all $D$ output vectors in the covariance expansion are nonzero and
orthogonal, the measured target coordinates together with $V$ span
$V\oplus Z$.

If exactly $D$ products suffice, the gate functions together with
$V$ must span **precisely** $V\oplus Z$. Indeed they span a space
containing it of dimension at most $\dim V+D$. In particular every
individual gate belongs to this space. When multiplying two such
functions $f,g$ the mixed coefficient is
$$
 (fg)_{12}=f_0g_{12}+f_{12}g_0+f_1g_2+f_2g_1.
$$
Starting from $V$ and inducting over gates, every mixed coefficient
is therefore in the span of $a(s_1)b(s_2)h(s_3)$ with $a\in A$,
$b\in B$ and $h$ arbitrary. This span is closed under multiplication
by any function of $s_3$, and has dimension at most $4m<m^3$.
This contradicts spanning $Z$. The induction uses the hypothetical
lack of any extra gate. A general circuit can contain many intermediate
functions outside the target space.

For the converse choose real linear readings of the three markers
$a=\epsilon a_1(s_1)$, $b=\eta b_2(s_2)$ and $c=c_3(s_3)$. Choose
the first two readings nonzero at every site, with all their
squared values distinct within each marker. Such real projections
avoid finitely many lines in a plane since the $m$ roots are
distinct even modulo sign. Choose $c_3$ injective in the same way.
With two real multiplications obtain
$$
        p=ab,\qquad H=(a+t b)^2-2t p+u c
                 =a_1^2+t^2 b_2^2+u c_3 .
$$
There are real $t,u$ making $H$ injective on all $D$ sites. Avoid
finitely many forbidden choices of $t^2$ to separate the first two
coordinates, then finitely many choices of $u$ for the third.
With $D-1$ more multiplications form $pH,\ldots,pH^{D-1}$.
Together with $p$ they span $Z$ by polynomial interpolation at
the distinct values of $H$, since $a_1 b_2$ never vanishes. The
output is a fixed real affine readout. This proves the upper bound
with no access to the hidden input. The powers may be very poorly
conditioned. The construction assumes exact arithmetic and free
linear combinations.

The same dimension argument distinguishes the exact lower bound
from the best linear-subspace error. At $D$ arbitrary scalar
features the latter error is zero. A $D$-product circuit cannot
attain zero here. We make no claim that its infimum is positive.

## 6. Boundary of the comparison

Observation of the material acceleration, pressure at all
frequencies with phases, off-diagonal correlations between
different output frequencies, higher time derivatives or the
velocity at a second time is not asserted to preserve the
comparison. In particular one modal time derivative with
its phase can distinguish samples on which (3) differs from
the easy output. Because the measured target error counts
the whole cube, there is no normalization by a small
unobserved component. The superlinear coherent gain from a
common summation index was used to make that possible.

The closed-list statement has a concrete limit at degree five.
For $m\ge7$ the marker combination $19-4-1=14$ gives
$14(a+b)=(-42,42,0)$. The difference between $D$ at
$(i,u)=(3,0)$ and $D$ at $(0,6)$ gives $(42,-42,0)$.
Together these form a zero-sum quintuple. Its nonzero
coefficient product picks up the extra phase
$\omega^{6(s_1-s_2)}$ in the hard law. This shows why a
general degree-five matching inference fails. It does not
show by itself that a third time derivative separates the
laws.

The recorded $m^3$ count is an output-direction count in a
specially encoded prediction experiment. It supplies neither
an unrestricted matrix multiplication reduction nor a typical
turbulence law. The examples use fixed geometric scale ratios
and a disjoint background for the flux plateau.


Run `python3 -B checks/verify_pressure_cost.py` for finite checks of
the sign-space obstruction and interpolation formula.
Run `python3 -B checks/verify_pressure_curvature.py` to check
the closed signatures, the explicit kinetic-energy and covariance
bounds, the full pressure and convection sums, and the two
modal-energy derivative formulas. The finite PDE calculation
uses floating point, while signature closure and rational
bounds are exact. The proof is for all indicated sizes.
