# Can identical turbulence measurements hide different computational costs?

**Yes, for prediction from one filtered snapshot.** On the ordinary
three-torus there are two finite ensembles of smooth unforced
Navier–Stokes initial data. Couple them so that the following agree
sample by sample at time zero.

* The full measured velocity $L=P_K U$, including phases.
* Every Fourier mode's energy, even above the filter, and its first
  time derivative. In particular the entire instantaneous radial
  and cubic flux curves agree. The physical outward radial flux
  equals one on an interval of growing logarithmic length.
* The length of each Fourier coefficient of the measured acceleration.
  Even its per-mode outer product with its complex conjugate agrees.

The velocity powers and transfers are fixed across samples.
The acceleration powers can depend on a common phase. The
same viscosity gives unit instantaneous dissipation for every state,
$K\asymp\mathrm{Re}^{3/4}$, and the energy hidden from the instrument
is $O(K^{-2/3})$. No frequencies beyond $4K$ in maximum norm are needed.

Given the ensemble, predict the **actual** $Y=-P_K\partial_t U$
from the snapshot with free real affine operations. In one case
zero products suffice exactly. In the other, every fixed relative
RMS tolerance $\delta<1$ costs $\Theta_\delta(K^3)$ binary real
products, even with arbitrary depth and reuse. This includes 10%.
For the lower bound each charged scalar could even be an arbitrary
function of the data if the final readout is affine. The same
comparison holds for projected convection.

The loss averages squared spatial error over the law and divides
by the corresponding mean squared norm of the full target before
taking a square root. This comparison concerns the minimum for a
specified input law and target. If we asked for the usual Galerkin
term evaluated on $L$ alone, both tasks would be identical.

## 1. A velocity with a unit outward flux

Use normalized volume on $(\mathbb R/2\pi\mathbb Z)^3$, Euclidean
coefficient norms and both signs, with Fourier basis $e^{ik\cdot x}$.
Use the cube filter $\|k\|_\infty\le K$, Leray projection $\mathbb P$
and $\mathcal N(U)=\mathbb P\operatorname{div}(U\otimes U)$.
Thus $Y=P_K(\mathcal N(U)-\nu\Delta U)$. The outward flux across
radius $b$ is $\sum_{|k|\le b}\operatorname{Re}\overline U_k\cdot
\mathcal N(U)_k$. Each term is the nonlinear contribution to
**loss** of kinetic energy from that mode. Sign conventions and the
basic octave construction are detailed in [the product and flux
calculation](SELF_UPDATE_FLUX.md).

Take $K=6\cdot2^J$. For each $\ell=1,2,\ldots,2^J$ running over
powers of two only, give $X$ the coefficients
$$
 (0,0,3\ell)\mapsto \ell^{-1/3}e_1,\quad
 (2\ell,0,\ell)\mapsto \ell^{-1/3}e_2,\quad
 (2\ell,0,4\ell)\mapsto -i\ell^{-1/3}e_2/4.
$$
Complete every field by conjugation at the opposite frequencies.
The first wave is the only type which can advect on this plane.
Preserving the first coordinate forces the second and third waves
to lie at the same octave. Moving between them uses the first wave
of exactly that octave. The two signed second modes together lose
one unit and the two signed third modes gain one unit. The intervals
$[\sqrt5\ell,2\sqrt5\ell)$ meet without overlap. In particular every
radial cut in $[\sqrt5,2\sqrt5\,2^J)$ has outward flux one. The same
calculation gives unit flux at cubic cuts $[2,4\cdot2^J)$.
The inertial dyadic shell energies scale as $\ell^{-2/3}$,
$\sum_k|X_k|=O(1)$ and $\|\nabla X\|_2^2\asymp K^{4/3}$.

## 2. Two invisible shears and a visible message

For sufficiently large $K$ put $m=\lfloor K/100\rfloor$,
$n=2m-1$, $\zeta=\exp(2\pi i/n)$ and $\rho=K^{-1/3}$.
Use independent fair signs $\epsilon_i,\eta_j$ for $0\le i,j<m$
and an independent uniform $r\in\mathbb Z/n$. All sums below use
ordinary integer frequencies. Write
$$
 x_j=5(10m+j),\qquad y_i=5(3m+i),\qquad z_t=5(m+t)
 \quad(0\le t<m).
$$
Define two hidden fields by their indicated half spectra
$$
 \begin{array}{ll}
 A:\ (0,y_i,3K+z_t) &\mapsto (\rho/m)\epsilon_i\zeta^{tr}e_1,\\
 B:\ (x_j,0,-3K+z_u) &\mapsto (\rho/m)\beta_j\zeta^{ur}e_2.
 \end{array} \tag{1}
$$
The easy law sets every $\beta_j=1$. The hard law sets
$\beta_j=\eta_j$. Each packet is a shear with zero self-advection.
Their measured sum is zero.

The measured field is $L=X+P$ in both laws. Use an $e_2$ shear
$P$ on the plane $k_2=0$ with one distinct positive mode per entry
of the following two arrays
$$
 (\epsilon_i\zeta^{dr})_{0\le i<m,\ 0\le d<n},
 \qquad(\eta_j)_{0\le j<m}. \tag{2}
$$
Multiply each entry by $\rho/\sqrt{mn+m}$. Explicitly use
$(5(8m+i)+1,0,5(3m+d))$ in the first array and
$(5(9m+j)+1,0,25m)$ in the second. Each is retained,
has nonzero first coordinate, has third coordinate divisible by 5
and first coordinate 1 modulo 5. These two blocks are disjoint.
This deliberately informative observation gives an easy predictor
access to all needed phases by linear readout. It gives the same
access to the hard predictor.

The full initial data are $U=L+A+B$. All waves are solenoidal and
mean free. Each field is a finite trigonometric polynomial,
so local classical solutions exist. The measured snapshots are
literally equal under the coupling. Every coefficient has the same
outer product $U_k U_k^*$ in every sample, including the hidden
frequencies. The hidden squared norm is $4\rho^2$. The upper
frequency bound in (1) is $3K+10m<4K$. Consequently the dyadic
scalings above survive and $\|\nabla U\|_2^2\asymp K^{4/3}$.
Set $\nu=\|\nabla U\|_2^{-2}$ and $\mathrm{Re}=\|U\|_2/\nu$
in unit length conventions. These are fixed across the ensembles.
The data prescribe dissipation at the initial instant.

## 3. Matching transfer and acceleration powers

At an occupied output only triads of occupied modes can contribute
to nonlinear work. A triad with precisely one hidden wave misses by
vertical separation, and three hidden waves cannot sum to zero since
their vertical coordinates are within $10m$ of $\pm3K$.
One $A$ and one $B$ cannot meet a low occupation since their sum
has nonzero second coordinate. Two same-bank waves reaching a
low occupation must have opposite carrier signs. Their sum has
first and third coordinates divisible by 5. This excludes $P$ and
every wave of $X$, whose third coordinate is nonzero modulo 5.
A triple with two $P$ modes and one $X$ is excluded by the same
third-coordinate test. A pure $P$ triple does no work. For one $P$ any nonlinear work would require
one axial advector of $X$ and an $e_2$ wave of $X$ at the same
absolute first coordinate as $P$. Those absolute first coordinates
are $2\ell$ and at least $40m+1$, respectively.
For $m\ge6$, $2\ell\le K/3<40m+1$. Thus no such work is possible.
This rules out contributions at **all** occupied frequencies, including
hidden ones, apart from the original octave work. Viscosity acts
diagonally. This proves the energy derivative and flux claims.

In the measured cube the low–high interactions vanish. Only
carrier cancellations between the two different hidden
shears can change the update. Put
$$
 Y_0=P_K(\mathcal N(X+P)-\nu\Delta(X+P)).
$$
It is affine in the measured data since $P$ has zero self-advection.
Its support is on the plane $k_2=0$. The remainder $T=Y-Y_0$ lies
entirely off that plane. With $d=t+u$, $0\le d<n$, write
$$
 k_{ijd}=(x_j,y_i,10m+5d),\quad
 c_d=\min(d+1,n-d),\qquad
 v_{ijd}=\mathbb P_{k_{ijd}}(y_i,x_j,0).
$$
Here $\mathbb P_k$ projects perpendicular to $k$. These are distinct
positive frequencies in the cube, including the two end slices.
Only the sums of the two displayed half spectra in (1), and their
conjugates, reach it. The two ordered terms in the convection give
$$
 T_{k_{ijd}}=i\frac{\rho^2}{m^2}c_d v_{ijd}
                   \epsilon_i\beta_j \zeta^{dr}. \tag{3}
$$
Taking a horizontal curl yields $x_j^2-y_i^2$. Thus
$|v_{ijd}|\asymp m$ uniformly since $x_j\ge50m$ and $y_i<20m$.
The law affects only the sign of each vector. All acceleration
outer products agree under the coupling. In particular the modal
lengths off the plane are deterministic. On the plane $Y_0$ is the
same function of the measurement in both laws.

## 4. A sharp count, including approximation

The easy output (3) is real linear in (2). For the hard output,
the real random functions
$$
 \epsilon_i\eta_j,\qquad
 \sqrt2\epsilon_i\eta_j\cos(2\pi dr/n),\quad
 \sqrt2\epsilon_i\eta_j\sin(2\pi dr/n),\qquad 1\le d\le (n-1)/2
 \tag{4}
$$
with the constant-phase term taken once per $(i,j)$ are orthonormal.
This follows from sign independence and finite Fourier orthogonality.
Each is orthogonal to every affine function of the snapshot, since
each nonconstant observed coordinate contains signs from only one
bank. All the supplementary velocity powers, scalar transfers and
mode energy derivatives are constant. The acceleration powers on the
plane depend only on $\epsilon,r,\eta$ through $Y_0$. If supplied
as additional input they must also be checked for such orthogonality,
as addressed below.

Expand $T$ in (4) using the real Hilbert structure on Fourier
coefficients. Put
$$
 w_{ijd}=2(\rho^2 c_d/m^2)^2 |v_{ijd}|^2 .
$$
For each $(i,j)$ the squared lengths of the output vectors are
$$
 w_{ij0},\qquad
 (w_{ijd}+w_{ij,n-d})/2\quad\text{twice for each }
                      1\le d\le(n-1)/2. \tag{5}
$$
These vectors are pairwise orthogonal. Distinct pairs or distinct
unordered phase frequencies have disjoint support. The sine and
cosine coefficients on a common frequency are in quadrature.
The factor two in $w$ counts the conjugate partner. Thus (5)
is a list of $D=m^2n$ positive weights. Call them
$\lambda_1\ge\cdots\ge\lambda_D$ in sorted order.

A circuit with $q$ real multiplication gates and all affine operations
free has output in an affine function of its inputs plus a sum of
$q$ fixed vector directions times scalar functions, one per gate.
This holds even with unlimited depth and reuse, by retaining each
product as a new wire. Project the output perpendicular to the span
of these directions. Orthogonality to affine functions in the sample
variable then gives squared error at least
$\sum_{l>q}\lambda_l$. Indeed projection on any $q$ directions captures
at most the first $q$ weights, since the squared projections of the
unit output vectors belong to $[0,1]$ and sum to at most $q$.
Conversely each selected member of (4) costs **one** product between
a linear readout of (2) and a sign $\eta_j$. Keep the largest weights
and add $Y_0$ for free. This proves
$$
 \min_{\text{at most }q\text{ products}}\mathbb E\|\widehat Y-Y\|_2^2
      =\sum_{l>q}\lambda_l. \tag{6}
$$
In particular the exact costs are zero and $m^2(2m-1)$.

The full comparison does not discard the affine part of the target.
By the geometric series and the Fourier support bounds,
$$
 \|Y_0\|_2=O(K^{2/3}),\qquad
 \mathbb E\|T\|_2^2\asymp \rho^4 m^3\asymp K^{5/3},
 \qquad \max_l\lambda_l=O(\rho^4).
$$
For the first estimate, $X$ is bounded in sup norm and
$\|\nabla X\|_2=O(K^{2/3})$. Only the axial velocity advects $P$,
so use $\|\nabla P\|_2=O(K\rho)$. Viscosity costs at most
$3\nu K^2\|L\|_2$. For the second and third estimates use
$\sum_d c_d^2=(2m^3+m)/3$ and $|v_{ijd}|\asymp m$.
Since the two output parts have disjoint support, (6) requires
$\Omega_\delta(m^3)$ products for any fixed relative RMS tolerance
$\delta<1$ as $J\to\infty$. The explicit upper bound has this order
even at zero tolerance. At small $K$ the constants in the comparison
matter. Formula (6) applies without a large-$K$ approximation.

### If acceleration powers are supplied as observations

The two blocks of $P$ occupy disjoint first-coordinate columns.
Advection by $X$ can change only the third coordinate of a $P$ mode.
Thus at every output column the affine part is either deterministic,
linear in a single $\epsilon_i$ with coefficients depending on $r$,
or linear in a single $\eta_j$. There is no overlap with the first
coordinates of $X$ or $\mathcal N(X)$. Every on-plane outer product
therefore depends at most on $r$. Each function in (4) has zero
conditional expectation given $r$. Hence **even if** all these
matched acceleration powers and $r$ are given as extra free inputs,
(6) holds as stated. Access to a nonlinear combination
of measured coordinates without counting its cost is a different
model.

### If the ensemble is unknown

For a predictor that must serve both laws on the common measurement,
the optimal equal-weight mean squared loss is one quarter of the
mean squared difference of the two targets. This is the midpoint
identity. The laws have equal target powers, and
$\mathbb E\langle T_{\rm easy},T_{\rm hard}\rangle=0$ by the free
$\eta$ signs. The midpoint also equalizes the two risks, so the
minimax squared relative loss is
$$
 \frac{\mathbb E\|T\|_2^2}{2(\mathbb E\|Y_0\|_2^2+\mathbb E\|T\|_2^2)}
 \ \longrightarrow\ \frac12 .
$$
This limit holds even with unlimited computation on the specified
common observations. A signed off-plane acceleration measurement
is different. For example the coefficient at $d=0$ reveals $\beta_j$
given $\epsilon_i$. The full pressure and time histories have not
been included in the common observations.

## 5. Matrix interpretation and limits

The hard map recovers $D$ linearly independent scalar products.
Its factors need not vary independently. For fixed $j$ many products
share the same sign. Thus the arithmetic lower bound in (6) is a
statement about prediction, without a reduction of general matrix
multiplication to these signs. Independent input slots and an
all-input reduction are supplied separately in
[the product and flux calculation](SELF_UPDATE_FLUX.md).

The energy, flux and dissipation scalings are imposed instantaneously.
These finite measures are neither assumed invariant in time nor
claimed to be statistically isotropic. The torus, Fourier basis,
viscosity choice and filter are part of the construction. The exponent
$9/4$ here counts $K^3$ scalar output directions at the imposed
cutoff. It gives no real-time hardware bound, spacetime dimension or
time-stepping exponent. An easy affine map can be dense and expensive
if linear operations are charged.

Run `python3 -B checks/verify_matched_flux.py` for the independent
Fourier and finite covariance checks. These test explicit examples
and identities. The asymptotics and the all-$m$ proof are above.
