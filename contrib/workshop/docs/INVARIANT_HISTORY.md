# Entire invariant histories and one instantaneous prediction

For this construction the strongest matching statement is
independent of the number of time derivatives being tested.
The paired smooth unforced Navier–Stokes initial states coincide
for even $v$ and differ by a spatial half-period for odd $v$. Their **entire measured velocity and
pressure** agree initially. Every translation-invariant
observable of their smooth solution histories agrees exactly,
even if it combines velocity and pressure at different times.
Indeed all samples in both laws lie in **one translation orbit**.
Yet the minimum real product costs to predict the true measured
update from their initial observations are **zero and $D$**.
The lower bound at 10% relative RMS is greater than $0.97D$.

The cost separation is a property of the two **labelled laws
before spatial averaging**. Haar-averaging them in space
makes them the same law, and produces an irreducible error.
This caveat is essential. The phase encoding uses a fixed
external choice of origin.

Choose odd integers $N\ge m\ge3$ with $5\nmid m$, and set
$$
 K=1000N,\qquad D=Nm^2 .
$$
Use the integer cube with maximum norm at most $K$ to measure
the velocity. Every initial frequency has maximum norm below
$K+550m$. The physical outward radial flux is one across a
band of logarithmic length comparable to $\log m$. For $N=m$
the cost is cubic in $K$. For any fixed $\delta>0$ one can
instead choose $m$ comparable to
$\min(1,\delta)N$ with all frequencies below $(1+\delta)K$.
The hard cost is then $\Theta(\min(1,\delta)^2 K^3)$.
No increase in cutoff is necessary to add further invariant
correlations or derivatives. Section 6 describes the limited
sense in which this bandwidth tradeoff is sharp.

Compared with [the curvature example](PRESSURE_CURVATURE.md),
we use a larger visible input, with a linear span of real dimension $D$
from the table plus one four-phase marker. In return the hard-law optimal
product count is exact including every approximation budget.
All affine operations on the supplied real coordinates are free.
The charged scalar operation is ordinary binary multiplication.
Arbitrary nonlinear postprocessing of observed data is not free.

## 1. Fourier data and phase symmetries

Use normalized measure on the torus of period $2\pi$, with
both Fourier signs included. Write $P_K$ for the cube filter,
$\mathbb P$ for Leray projection, and
$\mathcal N(U)=\mathbb P[(U\cdot\nabla)U]$ with positive sign.
The pressure coefficient is
$-k^T\widehat{U\otimes U}_k k/|k|^2$ for $k\ne0$ and zero
at the origin. In every list below include conjugate modes.

Use a rotated three-wave
[flux background](MATCHED_FLUX.md). Set $b=(0,3,-4)$
and $c=(0,4,3)/5$. For dyadic $1\le\ell\le 2^J$,
$J=\lfloor\log_2m\rfloor$, set $w_\ell=(20\ell)^{-1/3}$
and prescribe $X$ by
$$
 12\ell b\mapsto w_\ell e_1,\qquad
 40\ell e_1+4\ell b\mapsto w_\ell c,\qquad
 40\ell e_1+16\ell b\mapsto -\mathrm i w_\ell c/4 .
$$
Choose a uniform site
$s\in G=\mathbb Z/N\times\mathbb Z/m\times\mathbb Z/m$
and an independent uniform $v\in\mathbb Z/4$. Put
$$
 \chi_{ijl}(s)=\exp\!\left(2\pi \mathrm i
      \left[\frac{i s_1}{N}+\frac{j s_2+l s_3}{m}\right]\right)
$$
for integer indices $i,j,l$.

Encode the site in the measured table $P$ at the frequencies
$$
 g_{ijl}=(700N+10i,\ F-20j,\ F-20l),
 \qquad 0\le i<N,\quad 0\le j,l<m .
$$
Here $F=20m\lfloor K/(20m)\rfloor$. Use an arbitrary fixed
real unit polarization $u_{ijl}$
perpendicular to its own frequency, with coefficient
$K^{-6}\chi_{2i,j,l}(s) u_{ijl}$. The tiny magnitude is permitted
by the exact-observation model and does not reflect a robust
decoder. Since $N$ is odd, doubling the first index permutes its residues.
Fourier inversion on $G$ supplies all functions of
$s$ by free affine operations. Encoding the full list includes
the redundant conjugate characters at distinct frequencies.

Define $M$ by one measured marker pair
$$
 17m b\mapsto K^{-6}\mathrm i^v c .
$$
Write $L=X+P+M$ for now, with $X$ translated as specified
below. All first coordinates are even. Every second
coordinate except the marker's is divisible by four.
Every marker-table sum lies outside the measured cube,
since both table coordinates two and three exceed $K-40m$,
while the marker has $51m,-68m$ in those positions.
The marker has no interaction with $X$ in either direction.
Its wavevector is perpendicular to both polarizations of
$X$ and its own polarization is perpendicular to every
wavevector of $X$.

## 2. Four hidden shears

Set
$$
 B=K+340m,\quad R=16 K^{-1/3},\quad y_*=380m,\quad
 x_i=5(121N+2+2i),\quad a_t=10(19m+1+2t),
$$
$$
 y_d=z_d=20(19m+1+d),\qquad c_d=\min(d+1,2m-1-d).
$$
Indices satisfy $0\le i<N$, $0\le t,u<m$, $0\le d,e\le2m-2$.
In particular $a_t+a_u=y_{t+u}=z_{t+u}$.
Use the following half spectra, with real sum $H$.
$$
\begin{array}{c|c|c}
 &\text{wave}&\text{coefficient}\\ \hline
 A&(0,-y_d,B-a_t)&(R/m)(c_d/m)(y_*/y_d)e_1\\
 B'&(x_i,0,-B-a_u)&(R/\sqrt{Nm})e_2\\
 C&(0,B-a_t,-z_d)&-(R/m)(c_d/m)(y_*/z_d)e_1\\
 D'&(x_i,-B-a_u,0)&(R/\sqrt{Nm})e_3 .
\end{array}                                                        \tag{1}
$$
All modes are transverse and $H$ has second and third
coordinates divisible by four. Its first coordinates in $B',D'$ are odd. The
band of occupied maximum norms is contained in
$(K+130m,K+550m)$. All fields are mean-free.

For translations $\tau_\theta V(x)=V(x+\theta)$ set
$$
 \theta_s=2\pi\left(\frac{s_1}{5N},-\frac{a s_2}{m},
                                  -\frac{a s_3}{m}\right),
 \qquad 20a=1\pmod m .
$$
Use representatives starting at zero. Replace $X$ in $L$
by $\tau_{\theta_s}X$. At zero site and zero phase, let
$U_*$ be the sum of the original $X$, table, marker and $H$.
Choose $j_*$ so $51mj_*=1\bmod4$ and put
$$
 U_+=\tau_{\theta_s+v j_*\pi e_2/2}U_*,
 \qquad U_-=\tau_{v\pi e_1}U_+ .                              \tag{2}
$$
The site translation produces exactly the table above and
does not move the marker. The quarter-period translation
rotates the marker and fixes every other mode. The final
half-period fixes all measured modes, acting only on $B',D'$
within the hidden field. Thus $P_K U_\pm=L$.
Each law has $4D$ distinct samples.

## 3. Low interactions, pressure and flux

All low-high products miss the measured cube. For $X,M$
this follows from the excess bandwidth $130m$ in (1). For a
positive table wave the potentially dangerous subtraction of
$A$ or $C$ pushes respectively the second or third coordinate
above $K$. Adding either pushes its positive carrier coordinate
above $K$. Adding $B'$ or $D'$ pushes the first coordinate
above $K$, while subtracting it pushes a carrier coordinate
above $K$. The negative table waves follow by reflection.

Within $H$, individual banks have zero self-advection.
Any product between $A$ and $C$ is also annihilated by the two
polarizations $e_1$. Opposite-sign $A,B'$ or $C,D'$ sums
have a carrier outside the cube. The remaining unwanted
cross-bank products have at least one unmodified carrier
coordinate outside the cube. Thus the positive-first-coordinate
hidden outputs in the measured cube are precisely
$$
 k_{ide}=(x_i,-y_d,-z_e).
$$
On them the raw convection from $A,B'$ is a common imaginary
amplitude times $(-y_d,x_i,0)/y_d$. The contribution from
$C,D'$ uses $-(-z_e,0,x_i)/z_e$ with the same amplitude,
because $c_e$ counts representations of $z_e$ and $c_d$
counts those of $y_d$. Hence the vector sum is transverse and
the hidden contribution to the **actual measured pressure**
is zero. This pressure is the common pressure of $L$.
The hidden update is
$$
 T^+_{ide}=\mathrm i\frac{R^2c_d c_e y_* x_i}{m^2\sqrt{Nm}}
       (0,1/y_d,-1/z_e)\,\chi_{2i+2,d+1,e+1}(s),
 \qquad T^-_{ide}=(-1)^v\,T^+_{ide}.                     \tag{3}
$$
The character labels are taken modulo their group lengths.

Here are details ruling out extra modal energy transfers.
All triads of occupied modes involving a mode outside $X$ are absent or
have zero work.

* Among low modes, one table wave cannot be offset by two
  small waves. A table difference has all coordinates divisible
  by ten. This excludes $X$, whose third coordinates are
  nonzero modulo five, and excludes the marker by its odd second coordinate.
  Two like-signed table waves miss the cube, and three table
  waves cannot close by first coordinate. A single marker
  cannot meet $X,X$ by parity, and two marker waves cancel or double,
  giving $34m b$ up to sign, impossible for $X$ by the
  factor of four in its axial multiplier.
  The marker self-advection is zero.
* One hidden wave cannot meet two low ones by the low-high
  separation. Two hidden waves cannot meet a table wave since
  possible nonzero absolute first coordinates in their sum
  are below $10N$, between $600N$ and $620N$, or above $1200N$.
  Every hidden coordinate is divisible by five, excluding
  $X$ by the third residue. Even second coordinates
  exclude $M$.
* A hidden triple containing only $A,C$ does no work.
  By first coordinate any other closed triple needs two
  opposite $x_i$ and one zero. Differences within $B'$ or
  $D'$ cannot meet $A,C$ by size. For $B'-D'$ the absolute
  second and third coordinates are both above $K$ and
  neither $A$ nor $C$ has both so large.

Thus all modal real works are those of $X$ alone. In that
background the only nonzero transfers link the two passive
waves of each octave, because the axial advector preserves
their first coordinate. Their work summed over conjugate
pairs is respectively $+20\ell w_\ell^3=1$ and $-1$.
The physical outward radial flux, the sum of real convection
work at or below the cut, equals one throughout
$[20\sqrt5,40\sqrt5\,2^J)$. For cube cuts the corresponding intervals
$[40\ell,64\ell)$ have gaps. Every individual modal velocity power is fixed.

Take common viscosity $\nu=\|\nabla U\|_2^{-2}$. Then initial
dissipation is one, $\|H\|_2^2=\Theta(K^{-2/3})$ by (1), and
$\|\nabla U\|_2^2=\Theta(K^{4/3})$. The hidden packets already
give the lower bound and $m\le N$ gives the upper bound on
the background. For unit large length $\mathrm{Re}\asymp K^{4/3}$.

## 4. Which measurements agree

For either projected convection or the negative measured
Eulerian derivative at time zero, write
$$
 Y_\pm=Y_0+T^\pm,\qquad
 Y_0=P_K\mathcal N(L)-\nu\Delta L
$$
with the viscous term omitted in the convection case.
The two summands have disjoint supports by parity of the
first component. The convective baseline and the measured pressure
depend solely on $s$. Indeed the marker self-advection
and interactions with $X$ vanish, while marker-table
products are absent from the measured cube. Only the viscous
term for the marker depends on the marker phase, linearly
in its two real components. All these
functions are affine in $L$. Sweeping terms in the measured baseline have
therefore been included. Low-high sweeping is absent from
this projection at the initial instant only.

There is a common positive smooth existence interval for
the finitely many trigonometric data, by local strong
well-posedness. Spatial translations commute with the
unforced equations and preserve the pressure normalization.
By uniqueness, (2) propagates **exactly** through every
common smooth interval. All sample paths belong to a
single translation orbit.

In particular any closed product of velocity or pressure
Fourier components, with arbitrary times, time derivatives,
spatial derivatives and conjugations, agrees across the
coupling. Closed means the frequencies sum to zero with
a minus sign on conjugated factors. Each factor gains its
ordinary translation phase, so the product gains phase one.
This includes velocity–pressure cospectra, complex cross
spectra at a common wavevector, modal energy jets, and
all higher closed correlations. It also includes every
translation-invariant functional of the whole trajectory.
No truncation of the evolution or of the pressure is used.
Every such observation is constant across the entire
sample space of both laws. Thus even when supplied as extra affine
coordinates they enlarge neither the function span of the
input nor its predictive power.

The result leaves open Fourier products, future measured
phases and correlations pinned to an external point unconstrained. For example the component of
(3) at $i=N-1,d=e=m-1$ directly sees the factor $(-1)^v$ in the hard law, relative to the easy prediction.

## 5. Exact cost at every budget

For $r\in G$ let $w_r$ sum the following quantities for
$(2i+2,d+1,e+1)=r$ modulo the site periods, each already
counting its negative Fourier partner.
$$
 W_{ide}=\frac{2R^4c_d^2 c_e^2 y_*^2 x_i^2}{N m^5}
          (y_d^{-2}+z_e^{-2}).
$$
The hard residual has orthonormal scalar functions
$(-1)^v$ and $\sqrt2(-1)^v$ times the real
and imaginary parts of one character for each nonzero
pair $\{r,-r\}$. They are orthogonal to the full affine
input span since the second harmonic $(-1)^v$ is orthogonal to
both constants and first harmonics on $\mathbb Z/4$. Different
character pairs have disjoint output supports. Within a
pair the cosine and sine contribution vectors are orthogonal
by quadrature. The nonzero covariance eigenvalues are
$w_0$ and $(w_r+w_{-r})/2$ twice per nonzero pair. All
residues occur because $N$ is odd. Write the eigenvalues
in decreasing order as $\lambda_1,\ldots,\lambda_D$.

The zero character is maximal. In fact $x_i$ is greatest
at $i=N-1$, corresponding to zero. In each of the second
and third coordinates maximize the two residue sums
$\sum c_d^2$ and $\sum c_d^2/y_d^2$. For the first use
$a^2+(1-a)^2\le1$ with $a=(d+1)/m$, $0\le d<m$.
For the second use
$$
 \left(\frac{20a}{19+a}\right)^2+
 \left(\frac{20(1-a)}{20+a}\right)^2
 \le a+(1-a)=1 .
$$
Indeed $(19+a)^2-400a=(1-a)(361-a)$ and the second
denominator is at least 20. Both maxima occur at $a=1$,
the zero residue, treating a missing endpoint as zero.
The two terms of $W$ factor into these sums, so
$\lambda_1=w_0$.

With $q$ real products and free affine operations, the minimum
expected squared spatial error in the hard law before relative
normalization is exactly
$$
                        \sum_{j>q}\lambda_j .                 \tag{4}
$$
The output is affine in its inputs and $q$ gate values.
Project off the span of the output vectors multiplying
those values. What remains is an affine predictor, orthogonal
to the hidden residual. At most the leading $q$ eigenvalues
can be removed, by the trace variational principle. This
lower bound holds for arbitrary depth. Conversely the first
product computes $(-1)^v=2(\operatorname{Re}\mathrm i^v)^2-1$
with free affine readout. Each further desired
coordinate costs one multiplication of that seed by an
affine reading of a real site character. The $q=0$ predictor
is $Y_0$. This proves (4), including exact cost $D$ at zero
error. In the easy law (3) is itself affine in the site
table. The extra product proved necessary in the
[three-marker example](PRESSURE_CURVATURE.md) is absent
here because the site functions are available for free.

For scale estimates put
$$
 \lambda_*=\left(\frac{605\cdot380}{420}\right)^2 R^4 N/m .
$$
The bounds $605N<x_i\le615N$ and $380m<y_d,z_e<420m$,
together with $m^2/2\le\sum c_d^2\le m^2$ per residue,
give
$$
 \lambda_*\le w_r\le4(615/605)^2(420/380)^2\lambda_* .
$$
Summing with $\sum_d c_d^2=(2m^3+m)/3$ gives
$$
 \frac{\|T^\pm\|_2^2}{D\lambda_*}
 \le 4(615/605)^2(420/380)^2
       \left(\frac{2+1/m^2}{3}\right)^2<2.51 .
$$
For the measured baseline,
$\|X\|_\infty\le (9/2)20^{-1/3}/(1-2^{-1/3})<9$
and $\|\nabla X\|_2^2\le
30.5\cdot 20^{4/3}m^{4/3}/(1-2^{-4/3})<53^2m^{4/3}$.
The last octave gives $\|\nabla X\|_2\ge m^{2/3}$.
The sum of absolute Fourier coefficients for $P+M$ is
$2(D+1)K^{-6}$, so even its Laplacian norm is below
one. Hence
$$
 \|Y_0\|_2
 \le 10\cdot54m^{2/3}+90m/\|\nabla X\|_2
                  +1/\|\nabla X\|_2^2
 < 640m^{2/3} .
$$
Here $90m$ bounds the Euclidean support of $X$.
Since $D\lambda_*>1.9\cdot10^6 N^{2/3}m$, the baseline
power divided by $D\lambda_*$ is below
$0.22m^{1/3}N^{-2/3}$, uniformly vanishing with $N$.
The target power is below $3D\lambda_*$. Thus 10% relative
RMS error requires $q>0.97D$. Every fixed relative RMS
tolerance below one requires $\Omega(D)$ products as
$N$ grows. These claims use exact observations and exact
real arithmetic. The input table is especially sensitive
to absolute measurement errors.

## 6. Bandwidth and homogeneity limits

For an integer overshoot $h$ consider constructions where
all hidden contributions are made by pairs whose opposite
carrier components in one coordinate belong in absolute
value to $(K,K+h]$. Such a pair can contribute only on the
slab $|k_j|\le h$ in that coordinate. If the nonzero hidden
update requires two such pairs with distinct carrier axes
at the same frequency, the support is confined to the
union of three double slabs. For example this is necessary
with two banks whose separate pressure coefficients at an
active frequency are nonzero and cancel across the two
axes, as in (1). Their support admits at most
$$
             6(2K+1)(2h+1)^2
$$
real transverse degrees of freedom, counting conjugate
pairs correctly and using zero mean. Hence a dimension
lower bound of order $D$ in that layout requires
$h+1=\Omega(\sqrt{D/K})$. Our $h=550m$ gives
$D=\Theta(Kh^2)$, achieving this order with the same
instantaneous pressure and all invariant histories. The
argument bounds the dimension of attainable updates. It
does not upper bound arbitrary scalar product costs in
other models or limit general carrier geometries.

Now apply a common independent uniform spatial translation
to the entire solution in either law. By (2) the resulting
homogeneous laws are identical. More strongly, for either
law separately the measured initial velocity and pressure
are fixed by the half-period in the first direction, as
are all the supplied invariant observations. The hidden
initial update reverses sign under that translation.
Uniform-translation symmetry therefore implies conditional
mean zero for the hidden contribution. The best unrestricted
predictor is the translated baseline, a deterministic
function of the measured velocity. Its relative squared
error is
$$
       \frac{\|T\|_2^2}{\|T\|_2^2+
                      \mathbb E\|Y_0\|_2^2}\longrightarrow1 .
$$
This obstruction persists even with unlimited computation.
In general two spatially homogeneous laws agreeing in
distribution on all translation-invariant functionals
cannot differ in law. Average each bounded continuous
test function over translations to obtain an invariant
test with the same expectation. Thus one cannot impose
homogeneity on the entire invariant-history matching
statement and still obtain distinct laws. Agreement on
a restricted list of diagnostics is a different question.

The constant flux is instantaneous and supplied by $X$.
The cost-carrying modes give zero initial energy work.
This is an observability and computation example for
smooth transient solutions. It does not establish local
energy transfer by the hidden modes, a stationary cascade,
or an exponent identity for turbulence.

Run `python3 -B checks/verify_invariant_history.py` for exact
finite checks of the signed pair sums, work, pressure,
phase symmetries, covariance weights and leading character.
The interval and all-order claims follow from translation
equivariance and the proof above.

[Degree and depth](MARKER_DEPTH.md) gives a complementary bound and an independent check of the Fourier phases.
