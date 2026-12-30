# When two times reveal the missing update covariance

Can a time observation break the [two-increment ambiguity](CUBIC_GAP.md)?
Here a paired observation follows the **same realization**. Snapshots
from independent trials at successive dates answer a different question.

## 1. A measurement rule

Use the cube, real velocity and normalized Fourier convention of
[the increment argument](INCREMENT_BUDGET.md). Let $X=U(0)$ and
$Y=N_K(X)$, the projected positive convective term. Write
$C_{AB}(k)=\mathbb E[A_k B_k^*]$ at $0<|k|_\infty\le K$. Assume
spatial homogeneity jointly in time and zero spatial mean for every
realization. Temporal stationarity is unnecessary. Suppose $U(t)$
is right differentiable in mean square and

$$
 D=U'(0)=L X-Y
$$

for a known translation-equivariant linear operator $L$, for example
viscosity. A known additive forcing can be subtracted from the
derivative if the corrected observations have these symmetries.
The derivative need only be known on the retained modes. In
particular, $U$ may be a spectrally filtered trajectory of the full
Euler equations started from an exactly band-limited state $X$.
No autonomous evolution of its later retained modes is required.

**Data at time zero.** For every $h,g$ take the joint second and
third moments of two spatial vector increments from a common point.
These give $C_{XX}$ and $C_{YX}$ by the identities in
[the transfer proof](TRANSFER_COUPLING.md). For clarity, multiplying
$u_a(x)-u_a(y)$ and $u_b(x)-u_b(y)$ by $u_c(z)-u_c(x)$, then centering
in $z$ and averaging over $y$, yields

$$
 (I+\operatorname{avg}_x)
   \mathbb E[u_a(x)u_b(x)u_c(z)].
$$

Invert by $I-\tfrac12\operatorname{avg}_x$, using samplewise
zero mean. Homogeneity allows the reference point to be placed
at any $x$. Taking the divergence and solenoidal projection on
the first pair gives the mixed covariance.

**Paired time data.** For $\tau$ tending to zero through positive
values observe the matrix

$$
 T_\tau(h)=\mathbb E[
  (U(x+h,\tau)-U(x+h,0))(U(x,\tau)-U(x,0))^T].
$$

Use ordered vector components and retain the full separation $h$.
Its Fourier coefficient divided by $\tau^2$ is
$C_{D_\tau D_\tau}(k)$ for $D_\tau=(U(\tau)-X)/\tau$. The limit is
$C_{DD}(k)$ by Cauchy–Schwarz. Now

$$
 C_{DX}=L_k C_{XX}-C_{YX}, \qquad
 H_k=C_{DD}-C_{DX} C_{XX}^\dagger C_{XD}.                 \tag{A1}
$$

This is precisely the nonlinear residual in the increment argument,
since adding a linear function and changing sign preserves the
residual covariance. Thus these observations identify the **entire**
optimal squared-loss curve for affine maps supplemented by a fixed
number of arbitrary nonlinear output directions. The target energy
for a relative tolerance follows from
$C_{YY}=C_{DD}-L_k C_{XD}-C_{DX}L_k^*+L_k C_{XX}L_k^*$.
The full mixed covariance in (A1) is used, including components
that a signed shell flux might discard.

For a finite difference at a single $\tau$ one can instead observe
the full block covariance of $X,D_\tau$. It requires only two
simultaneous **space-time** increments from one common event
$(x,0)$, with separately chosen offsets $(h,s),(g,t)$ for
$s,t\in\{0,\tau\}$. Indeed at $k\ne0$,

$$
 \int e^{-ik\cdot h}[U(x+h,s)-U(x,0)]\,dh=e^{ik\cdot x}U_k(s).
$$

Multiply by the corresponding conjugate for $g,t$ and average.
It is enough to use discrete Fourier sums on $(2K+1)^3$ sites for
each position if the measured trajectories are band limited to $K$.

### An error statement without inversion stability

The exact paired finite-lag block matrices allow a prediction of
the loss even if the input covariance is singular. Let $e(d)$ denote
the optimal squared loss for $Y$. Compute $e_\tau(d)$ by the same
Schur complement and ordered eigenvalue tail with $D_\tau$ in the
output slot. If $\|U''(s)\|_{L^2(\Omega;L^2)}\le B$ on $[0,\tau]$
with an absolutely continuous first derivative in that Hilbert space,
then

$$
 \sup_d\left|\sqrt{e_\tau(d)}-\sqrt{e(d)}\right|
 \le\|D_\tau-D\|_{L^2(\Omega;L^2)}\le \tfrac12 B\tau.       \tag{A2}
$$

Regress both responses onto the same space of affine functions of
$X$, then project orthogonally away from a common $d$-dimensional
output space. Both operations are contractions on the difference.
The reverse triangle inequality and infimum over the spaces give
the first bound. The integral remainder gives the second. This
argument compares exact population covariances. It does not
give a uniform estimation guarantee from finitely many draws.
For a random future given $X$, the finite-lag expression is the
projected residual tail. Interpreting it as the optimum over
coefficients depending only on $X$ additionally requires that the
future response be determined by $X$. The limit $Y$ has this property.

### A two-event version with reflection symmetry

If the joint law is invariant under $U(x,t)\mapsto-U(-x,t)$,
every cross-covariance of Fourier coefficients at two times is
real. Then the time data for (A1) need only second moments of a
**single** vector difference at a time. Put

$$
 S_{st}(h)=\mathbb E[(U(x+h,s)-U(x,t))(U(x+h,s)-U(x,t))^T].
$$

At nonzero $k$ the Fourier coefficient is
$-C_{U(s)U(t)}(k)-C_{U(s)U(t)}(k)^T$. Therefore

$$
 \widehat T_\tau =
 \widehat S_{\tau 0}-\tfrac12(\widehat S_{\tau\tau}+\widehat S_{00}).
                                                              \tag{A3}
$$

Without reflection, taking real parts on the right gives the real
part of the target and can miss the imaginary skew component.
For example a single transverse complex mode with amplitudes
$(Z,iZ)$, $Z$ circular complex Gaussian of unit variance, and
one with two independent such amplitudes have identical real
covariance parts. Adding their conjugate waves gives real fields.
Every one-displacement spatial velocity difference has the same
Gaussian law in the two cases. The complex covariance eigenvalues
are $(2,0)$ and $(1,1)$. This is an obstruction to reconstructing
a general covariance by that procedure. It does not by itself give
an example with different Euler update costs.

### One fixed separation and a logarithmic alternative

At nonzero frequencies one can replace the independently varied
two displacements in the finite-lag block rule by two copies of
the **same** spatial increment measured at two origins, if their
relative position is retained. Choose
$h=2\pi(1,b,b^2)/b^3$, $b=2K+1$. For $0<|k|_\infty\le K$ the
balanced integer $k_1+b k_2+b^2 k_3$ is nonzero and has modulus
at most $(b^3-1)/2$. The cross-spectrum of the increments at
times $s,t$ equals $4\sin^2(k\cdot h/2)C_{U(s)U(t)}(k)$.
This recovers the full block from one displacement. The smallest
multiplier is $4\sin^2(\pi/b^3)$, so there is a conditioning cost.

There is a simple way to avoid the sixth-power noise amplification.
Use $h=\pi 2^{-j}e_i$ for each coordinate axis $i$ and
$0\le j\le\lfloor\log_2 K\rfloor$. For each nonzero wave select
a nonzero component and choose $j$ equal to the exponent of two
in its absolute value. The multiplier is then exactly four.
This uses only $3(1+\lfloor\log_2 K\rfloor)$ offsets. The relative
origin vector still ranges over the full Fourier grid.

The logarithmic order is necessary for a fixed positive lower bound
on the **largest individual multiplier** available at each wave.
For $m$ chosen offsets map each $k\in\{0,\ldots,K\}^3$ to the
$m$ fractional parts $(k\cdot h_j/(2\pi))\bmod1$. Partition the
unit cube into $Q^m$ boxes. If $Q^m<(K+1)^3$, two points are in
the same box. Their difference is a nonzero retained wave with
all multipliers smaller than $4\pi^2/Q^2$. Choosing any fixed
$Q$ with this quantity below the required constant proves the
claim. The estimate is sharp at a family of thresholds, including four.

**Optimal designs.** Let $N=(K+1)^3$, $b=K+1$, $v=(1,b,b^2)$.
For nonzero retained $k$ the integer $a=k\cdot v$ obeys
$0<|a|<N$. For the lower inequality reduce successively modulo $b$.
At each step the coordinate is strictly smaller than $b$ in absolute
value. For one offset the optimal worst multiplier is exactly
$4\sin^2(\pi/N)$. Indeed among the $N$ phases for indices in
$\{0,\ldots,K\}^3$ two have circular distance at most $1/N$ of a
turn. Their nonzero difference is a retained wave. Conversely
$h=2\pi v/N$ attains the bound by the integer estimate.

For an integer $Q\ge2$ the minimum number of offsets attaining
multiplier at least $4\sin^2(\pi/Q)$ on each retained nonzero wave
is exactly $m=\lceil\log_Q N\rceil$. With fewer, the same box
argument gives a pair with each phase difference strictly below
$1/Q$ of a turn, using half-open bins. For attainment take
$h_j=2\pi v/Q^j$ for $1\le j\le m$. Choose the first $j$ for
which $Q^j$ does not divide $a$. The phase at that offset is a
nonzero multiple of $1/Q$ modulo one turn. In particular $Q=2$
gives multiplier four for **every** cutoff. The bound does
not price the number of distinct origin pairs or measurement noise
in the time direction.

## 2. Equal-time and time-lag measurements of two evolving shear ensembles

We now switch to the dimensions and scaled time of the example.
Equation numbers without A refer to this part of the note.

This companion to [the cubic gap](CUBIC_GAP.md) uses the same
two initial data laws and the same branch probabilities, with
n a positive power of two, K=256n−1 and normalized spatial measure.
The signs + and − refer to the perturbed densities μ₊ and μ₋ in
(1) of that note. Write ΔE for expectation under the μ₊ ensemble minus expectation
under the μ₋ ensemble. The equations have no external force,

    ∂_t u = −P (u·∇u) + ν Δu ,

where P is Leray projection, followed also by rectangular Fourier
truncation for Galerkin evolution. Specify the scaled time and
dimensionless viscosity by

    τ=n^(2/3)t,                   λ=n^(4/3)ν .

We give an exact all-times statement for untruncated inviscid Euler,
then explicit small-time bounds for Galerkin Euler and for a range
of common viscosities. The laws are ensembles of initial conditions.
They are not asserted to be stationary.

## Results

Write E_S(t)=½Σ_{k∈S}|u_k(t)|² for energy in a reflection-symmetric
set of modes. Use the same normalization for the real two-time
covariance

    C_S(t,0) = ½ Σ_{k∈S} Re [u_k(t)·conjugate(u_k(0))] .

Let L denote the Euclidean sphere |k|=n, and H the Euclidean
annulus 48n≤|k|≤55n.

* Under **untruncated Euler**, the entire joint law of two common-base
  vector increments remains identical at every individual time, for
  all displacement choices. In particular the **expected** energy curves agree
  for every shell and all time. Yet the lagged covariance separates
  immediately. Its exact difference is

      4 n^(2/3) ΔE C_L(t,0)
       = 2ε τ² [ q exp(−2 q² τ²/ρ) − exp(−2τ²/ρ) ] ,       (1)

  with ε=1/256, q=9/8 and ρ=3/2. This is strictly positive for
  0<τ≤1/10.
* Under **Galerkin** evolution with 0≤λ≤1/1310720, for 0<τ≤1/10,

      4 n^(2/3) ΔE C_L(t,0) ≥ 8·10^(−4) τ² ,
      4 n^(2/3) ΔE E_H(t)   ≥ 37·10^(−6) τ⁶ ,
      4 n^(2/3) ΔE E_L(t)   ≤ −16·10^(−6) τ⁶      (n≥2) . (2)

  This includes ν=0 and the choice of a common viscosity giving
  unit **initial mean** dissipation. These signals scale with
  the shell energy n^(−2/3) at a fixed scaled time. The bounds
  quantify very small signals. No statistical detectability at
  fixed sample size or noise floor is implied.
* The equal-time axial energy curvature at zero cancels exactly,
  including the acceleration term. In the inviscid Galerkin model
  the first nonzero difference of the expected L energy for n≥2
  is at order six. For any positive viscosity the corresponding order is four.
  The inviscid untruncated lag signal is quadratic in time.
* Even one unfiltered two-event mean squared difference separates
  the laws. See (5). In untruncated Euler, a complete time series
  from one fixed site misses the difference.

For homogeneous fields, the real part of the modal lag covariance
is already available from a single fixed-time-lag increment
correlation as a function of the displacement h,

    E[δ_hu(t)·δ_hu(0)]
      = Σ_k (2−2 cos(k·h)) Re E[u_k(t)·conjugate(u_k(0))] .

Its nonzero Fourier coefficients recover the right-hand
covariances. Thus the comparisons use realizable measurements of
increments, without access to the random block parameters. One
must follow the same sample at both times for the lag measurement.

## Shear dynamics

Only the distinguishing branch, of probability 1/4, contributes
to ΔE. All other branches have the same initial law. They also
admit global smooth untruncated Euler evolution. The single-wave
and multiscale parallel shears have zero advection. Each of the
other common branches consists of a steady one-directional shear
and a passive transverse component, advected by that shear.

On the distinguishing branch omit the signed coordinate permutation
until the end. Use the companion notation p, c=e₁, a, b, q₀=p+nc.
Put ξ=p·x, υ=q₀·x. The field can be written

    u=n^(−1/3)[a X(ξ) + b (e^{iυ} Z(ξ)+complex conjugate)] ,
    X=Σ_{s=±1,±2} x_s exp(isξ),        x_{−s}=conjugate(x_s),
    Z=Σ_{r=−1}² y_r exp(irξ) .

Here b is a real unit vector, b·p=b·q₀=a·p=0 and a·q₀=n.
The active coefficients x are constant under Euler. Only the
a component advects, and the passive component stays in direction
b. Its nonzero candidate modes lie at k_r=(r+1)p+nc and opposites,
all already solenoidal. No aliasing or pressure correction is used.
The entire active family, the positive passive family and its
opposite are disjoint because p,c are linearly independent.
The uncut inviscid solution is

    X(τ,ξ)=X(0,ξ),      Z(τ,ξ)=exp(−iτ X(0,ξ)) Z(0,ξ) .    (3)

This is smooth for every sample at every finite time.

## Why two simultaneous increments remain matched

The determinant perturbation of
[Three increments](TRANSFER_COUPLING.md) gives a stronger
initial identity than equality of velocity increments. At any
three positions ξ₀,ξ₁,ξ₂ the two laws agree jointly on

    X₁−X₀, X₂−X₀, Z₀, Z₁, Z₂ ,

with unrestricted complex values for Z. Indeed choose Fourier
test coefficients d_l on X summing to zero, and arbitrary complex
test coefficients on Z and their conjugates on conjugate Z.
The first two rows of the determinant symbol use the d_l. The
last two use these arbitrary complex weights. All entries are
still sums of three outer products by the same wave factorization.
The two missing zero entries are exactly zero by Σ_l d_l=0.
Integration by parts therefore gives the asserted equality, also
after pushing the perturbation through S(x,y)=(qx,y/√q).

Each law is invariant under a common phase multiplying every y.
In fact every term of the perturbation differentiates once in y
and once in conjugate y, and the odd bias tanh G has this same
invariance. Consequently the joint law of the passive values
conditional on the entire active field is circular under common
phase. In (3), remove the common phase exp(−iτ X₀) using that
invariance. What remains is a function only of the matched tuple,

    Z_l ↦ exp(−iτ(X_l−X₀)) Z_l .

This proves equality of that tuple in law at every fixed time.
It proves equality of both common-base vector increments, including
their complete joint distribution, since the factors exp(iυ_l)
are fixed for each specified observation. Average over the common
blocks and rotations to finish. A simultaneous comparison to the
initial passive phase is a different test.

## Exact lag formula for uncut Euler

The low sphere L contains only the ±k_{−1} passive pair on this
branch. To compute E[y_r(τ) conjugate(y_r(0))] against the signed
measure Pφ_ρ, where P is the fourth derivative determinant, use
(3) and integrate by parts. Each surviving permutation contributes
a derivative

    sign · ∂_{x_a} ∂_{x_d} ∂_{y_v} ∂_{conjugate(y_w)} ,

where a+d+v=w. The conjugate derivative requires w=r. The
other three contribute (−iτ)² exp(i(a+d+v)ξ), canceling the
exp(−irξ) Fourier factor. At each ξ the Gaussian X(ξ) under φ_ρ
has variance 4/ρ, so the remaining characteristic function is
exp(−2τ²/ρ). The signed permutation sums at w=−1,0,1,2 are
−1,0,0,+1 respectively. The operator is real, as direct expansion
also verifies.

For r=−1 this gives τ² exp(−2τ²/ρ). Under S the two y factors
contribute q^(−1) and the lag is multiplied by q. Since
μ₊−μ₋=2ε(S_* Pφ_ρ−Pφ_ρ), inclusion of the terminal branch
probability gives (1). Positivity on the stated window follows
from log q > 2(q²−1)/(100ρ). In particular the leading
coefficient in (1) is 2ε(q−1)=1/1024.

## Exact Galerkin windows

Let A=|p/n|², P₁=p₁/n. These satisfy 2421≤A≤2900,
42≤P₁≤45. On the retained passive interval I one has

    x_s′ = −λ A s² x_s ,
    y_r′ = −i Σ_s x_s y_{r−s}
           −λ [1+A(r+1)²+2P₁(r+1)] y_r ,                    (4)

where prime is differentiation in τ and y is zero outside I.
This is a finite skew-Hermitian convolution plus nonpositive
diagonal heat. It is a contraction on the passive coefficient
space. Lattice convolution in (4) has no wraparound.

The first coordinate determines the largest wave component for
r≠−1 because p₁−n exceeds p₂ and p₃. Thus

    I=[−1−floor((K+n)/p₁), −1+floor((K−n)/p₁)] .

The only possibilities are [−7,5], [−7,4], [−6,4].
The right endpoint is 5 iff 18i≤3n−1 for p₁=42n+3i, giving
exactly ⌈n/6⌉ of the n choices. Hence at least half of the blocks
have right endpoint 4 for n≥2. Among passive modes the annulus H contains precisely
the positive-family indices r=−2 and 0, with their conjugates.
Indeed 41²+24²+9²>48² and 46²+27²+12²<55². The active waves
within H have identical laws and cancel between expectations.
The L sphere and H annulus are unchanged by the final rotations.

Lastly the dyadic shell beginning at 128n has expected kinetic
energy 1024(128n)^(−2/3). Hence the initial mean enstrophy
Σ_k |k|² E|u_k|² is at least 2048 (128n)^(4/3). Choosing ν
as its reciprocal gives λ≤1/(2048 · 128^(4/3))≤1/1310720,
and the input covariance makes this viscosity identical for
both data laws.

## Leading terms after truncation

The next computations are conditional on a fixed terminal block.
Remove the scalar heat e^(−λτ) by setting z_r=e^(λτ)y_r.
For lagged covariance use z_{−1}(τ) conjugate(y_{−1}(0)).
For energy use |z_{−1}|² on L and |z_{−2}|²+|z₀|² on H.
Write C, E and H₀ for the resulting expectation differences,
without the factors 1/4 and n^(−2/3).

The first terms in their Taylor expansions are as follows.

    C  = τ²/1024 + O(τ³) ,
    E  = −λ² τ⁴ [(49/3) A² + 18 A P₁ + 5 P₁²]/1024 + O(τ⁵) ,
    H₀ =  λ² τ⁴ [30 A² + 36 A P₁ + 11 P₁²]/1024 + O(τ⁵) .

In the inviscid case write h=26281/566231040. Then

    H₀ = h τ⁶ + O(τ⁸) ,
    E  = −h τ⁶ + O(τ⁸)                if max I=4 ,
    E  = (2685817/76101451776) τ⁸ + O(τ¹⁰)  if max I=5 .

Here the truncation threshold is essential. At order two the
signed response of |(X Z)_r|² under Pφ_ρ is −2 at r=−1 and
+2 at r=2 and zero elsewhere. The response of
Re[(X² Z)_r conjugate(y_r)] is exactly the same, by the
permutation sums used in (1). All intermediate paths at this
order are retained. Thus acceleration cancels velocity variance
in the curvature of the equal-time energy. The two-time
observable lacks the |(X Z)_r|² term.

## One scalar difference detects the gap

There is no need to Fourier-filter a time record for this particular
pair of ensembles. Put $h=\pi e_1/(128n)$ and measure just

$$
 B(t)=\mathbb E|u(x+h,t)-u(x,0)|^2.
$$

For both untruncated Euler and the finite Galerkin equations in the
range of (2),

$$
 4 n^{2/3}\left(B_+(t)-B_-(t)\right)
      \le -\tau^2/500,\qquad 0<\tau\le1/10 .                 \tag{5}
$$

Only two events are needed. This is a test between specified laws
with known scale. A measured difference of this size would not
by itself identify the target cost for arbitrary ensembles.

For untruncated Euler, even observing the **whole time series at one
fixed site** cannot tell the two ensembles apart. The initial law of
$(X(\xi),Z(\xi))$ agrees there, including the absolute active value.
In the determinant argument allow the active weight to have arbitrary
sum. At one site the matrix then has rank at most one before setting
the two missing zero-wave entries to zero. Each of these two changes
has rank at most one. The determinant still vanishes. Formula (3)
gives the entire time series from this one-site data. The same
argument applies to a single material particle. In fact material
velocities on these flows are exactly constant. The advective
derivative of the velocity vanishes by (3), since the pressure
gradient vanishes. The common branches have the same property.
Thus even the entire two-increment time series following three
particles with specified initial locations agrees, as do their
relative displacements. This last assertion is for material
particles in untruncated Euler only.

To prove (5), let $D_*$ denote the expectation difference multiplied
by $4 n^{2/3}$. Let $E(t)$ be total energy with its factor $1/2$ and
$C_h(t,0)=u(x+h,t)\cdot u(x,0)/2$. Then

$$
 4n^{2/3}(B_+-B_-)= 2D_*E(t)-4D_*C_h(t,0).
$$

The initial total energy matches. The four passive lag coefficients
with $r=-1,0,1,2$ have leading terms
$(1,0,0,-1)\tau^2/1024$ in these units. All other terms in the lag
sum vanish since their initial coefficients are zero or the active
marginal law agrees. After averaging signed permutations the weights
are the mean of the three coordinate cosines at displacement $h$.
For $r=-1$ this mean is above $11/12$. For $r=2$ the first argument
lies between $127\pi/128$ and $136\pi/128$, the second between
$72\pi/128$ and $81\pi/128$. Their cosines are at most $-1/2$ and
zero, respectively. The third is at most one. The mean is at most
$1/6$, so the separation of the means is at least $3/4$.

Under untruncated Euler energy is conserved and the four coefficients
are exactly $(1,0,0,-1)$ times the right side of (1). Its scalar
factor is at least
$2\epsilon(q-1-2q^3/(100\rho))\tau^2$ by $\exp(-z)\ge1-z$.
This proves (5). A translated lag at zero separation misses the
difference by exact cancellation.

In the Galerkin case the coefficient checker below also sums all
four lag remainders in absolute value after removal of the common
heat factor, getting at most $\tau^2/10000$. For total energy it
sums the coefficients of all retained passive modes **before**
bounding the remainder per mode. This gives $|D_*E(t)|\le
10^{-8}\tau^2$. The estimates are uniform over the three possible
windows. The common scalar heat factor on lag is above $99/100$.
Consequently

$$
 D_* C_h(t,0)\ge \tfrac{99}{100}
 \left(\tfrac{3}{4\cdot1024}-\tfrac{1}{10000}\right)\tau^2,
$$

which suffices for (5). No part of the proof replaces paired
trajectories by differences of independent draws.

## Reproducible coefficient and remainder certificate

The finite arithmetic underlying the stated expansions and (2)
is in `checks/verify_time_increment.py`. Here are the precise recurrence and
uniform bounds used by the checker.

Represent a product z_y conjugate(z_w) times a monomial in x
by its two endpoint indices y,w and the sorted list X of signed
x frequencies. In the lag case conjugate(z_w) is frozen at
its initial value. Let j be the length of X. Start with one
term of weight 1 at y=w=r, X empty. For a derivative step use
the product rule on (4) after removal of scalar heat.

1. A left advection appends s to X and replaces y by y−s if
   retained. A right advection appends s to X and replaces w
   by w+s if retained, and negates the weight. Both have a
   common factor −i. In the lag case omit the right advection.
2. A heat step multiplies by

       −λ [A((y+1)²+(w+1)²+Σ_{s∈X} s²)+2P₁(y+w+2)] .

   In the lag case set w+1 to zero in this expression only.
   The checker stores the power m of P₁ explicitly, leaving the
   factor λ^(k−j) A^(k−j−m) P₁^m implicit after k steps.

Discard terms with either y or w outside the original passive
support. For each determinant permutation with (v,w′)=(y,w)
differentiate X at a and d, counting labelled choices. If the
remaining signed counts are not balanced separately at ±1
and ±2 the term averages to zero. Otherwise with l₁,l₂ remaining
positive counts multiply by

    l₁! l₂! ρ^(−l₁−l₂).

Include permutation signs and the factor
2ε(q^(j−1)−1)(−1)^(j/2)/k!. Only even j≥2 survive. This
determines every coefficient without approximation. In particular
the recurrence includes all acceleration and heat terms. It
treats the projection at every step, not only at the final output.

### Tail after total degree 13

For one observable at one r, expand the propagators by Duhamel
in advection, retaining the heat factors. In each path of j
advections the two passive factors have fixed current frequencies
between events, and active heat is scalar on the previously
introduced x factors. The heat exponential is exp(−λ U) for some

    0≤U≤(210000+11600 j)τ .

Indeed |r+1|≤6, so 0≤A(r+1)²+2P₁(r+1)≤105000, and
4A≤11600. The ordered time simplex contributes τ^j/j!.
For lag use only one passive heat factor. These expansions can
be integrated term by term against the Gaussian derivatives,
since the absolute path series is bounded by a polynomial in
the inputs times exp(C τ Σ_s|x_s|), Gaussian-integrable.

For even j=2l+2 the total absolute bound for all signed paths
with j advections is

    R_j = 2ε(q^(j−1)−1) · 56 (8/ρ)^l τ^j / l! .

To see this fix one of 14 determinant permutations and assign
its two labelled x derivatives to j(j−1) ordered positions, with
two choices of passive side for each. Their signed frequencies
are then fixed. Pair the remaining 2l positions in
(2l)!/(2^l l!) ways by Gaussian covariance. For each pair there
are four choices of the first signed frequency, the opposite
frequency then fixed, and four side assignments. Each pairing
has weight ρ^(−l). Dropping all endpoint restrictions gives
exactly the bound above. The domination counts all terms
including repeated-index multiplicities.

For 0≤τ≤τ₀=1/10 the ratios R_{j+2}/R_j are below 1/2 for j≥14.
For 2≤j≤12 truncate the heat exponential after degree 13−j,
using the Taylor remainder at nonnegative λU. The total error
after total degree 13 is bounded by

    2 R_14 + Σ_{j=2,4,…,12} R_j
      [λ (210000+11600 j) τ]^(14−j) / (14−j)! .

At the maximal λ and τ₀ this is below 1.1·10^(−12), and at
smaller τ it shrinks at least as (τ/τ₀)^14. Double it for H₀.

### Uniform signs

For each of the three windows, the exact checker evaluates
coefficients through degree 13. An adverse monomial of coefficient
c indexed by k,j,m has absolute bound

    |c| τ₀^k λ_max^(k−j) 2900^(k−j−m) 45^m .

For E and H₀ the fourth-order A² term alone dominates every
adverse fifth-order term using A≥2421. All fifth-order terms
carry λ³. The adverse terms from degree six onward, plus the
remainder, are below 6·10^(−6) τ⁶ for E. Since a fraction at
least 1/2 of the p choices have max I=4 when n≥2, the averaged
E is at most (−h/2+6·10^(−6)) τ⁶. The H₀ estimate after
subtracting adverse terms retains at least 39·10^(−6) τ⁶.
The same calculation from degree three onward bounds C below
by 9·10^(−4) τ². Reinstating e^(−λτ) or e^(−2λτ), both above
99/100, and the branch and spatial normalization factors gives
(2).

### Interpretation

The invariant equal-time measurement under the uncut shear is a
phase cancellation. It does not extend to time-lag measurements.
Spectral truncation breaks the phase formula, and heat also breaks
it independently. The equal-time finite-cut signal is much weaker
than the lagged signal near the initial time. The result does not
compare invariant distributions or show statistical separation on
a stationary process.

Run `python3 -B checks/verify_time_increment.py`. All coefficient and bound
assertions use integer or rational arithmetic. The extra tests cover the design through K=16 and the reflection
formula on small Gaussian integers. Floating-point arithmetic in
the latter represents these small integers and halves exactly.
Printed decimal bounds are for orientation.
