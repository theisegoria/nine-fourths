# One radial flux, a matrix trace and sharp calibration cost

An explicit real velocity field has signed energy transfer exactly
$\operatorname{tr}(XYZ)$ across a spherical cut. A sparse grid
of $n^3$ point samples of its stress against the high-frequency strain
returns that answer. For independent standard Gaussian matrix entries
and independent multiplicative readout errors, the samples attain the
minimum mean squared error for an additive reader with $n^3$ sensors,
each using one linear probe per matrix. The same grid returns **zero at every node** for the
equivalent high-frequency work density.

The field and the quadrature are designed together. No turbulence
statistics, equilibration or matrix exponent enter the proof. The
last sections quantify the signal compared with the dimensional
flux scale.

## 1. Field and cut

Integrals use Haar probability on the $2\pi$-periodic three-torus.
Retain the integer cube of radius $K$. For a real solenoidal velocity
$U$, let $N(U)$ be the truncated Leray projection of $(U\cdot\nabla)U$.
This is half the diagonal evaluation of the symmetric
[Workshop vertex](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/lean/mathlib/Whole/RecordFourier.lean#L48-L63).
For a radial cut $b$ let $L$ and $R$ be the portions of $U$ at
$|k|\le b$ and $|k|> b$. Use the [signed convention](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/lean/mathlib/Unification/PhaseCascade.lean#L66-L89)

$$
 \Pi_b(U)=-\int L\cdot N(U)=\int R\cdot N(U)
  =-\int\sum_{\alpha,\beta}(\partial_\beta R_\alpha)U_\alpha U_\beta .
$$

Testing against $L$ or $R$ removes both projections, and integration
by parts uses $\operatorname{div}U=0$. With the usual negative
nonlinearity in the velocity equation this sign gives the instantaneous
nonlinear energy **gain of the low modes**. Flip the sign to measure
forward transfer. The two densities used below are
$J=R\cdot (U\cdot\nabla)U$ and
$F=-\sum_{\alpha,\beta}(\partial_\beta R_\alpha)U_\alpha U_\beta$.
Their difference is a divergence. Pointwise statements specify
which density is sampled.

Take $n,g$ positive integers, $d=gn$, $K\ge 26d$, $b=23d$.
Indices run from $0$ to $n-1$. Write

$$
 A_i=12d+g(2i+1),\quad B_j=g(2j+1),\quad C_k=20d+g(2k+1),
 \qquad e_a(x)=\sqrt{2}\cos(ax).
$$

For arbitrary real matrices put

$$
 P(x,y)=\sum_{ij} X_{ij}e_{A_i}(x)e_{B_j}(y),\qquad
 Q(y,z)=\sum_{jk} Y_{jk}e_{B_j}(y)e_{C_k}(z).
$$

Write $s=4d$, $h=(A_i^2-C_k^2)^{-1}$ and $t=(2s^2)^{-1}$, with the
dependence on $i,k$ implicit. Choose the four coefficients

$$
 (h_0,h_1,h_2,h_3)=(h,\ 3h-t,\ 3h-2t,\ h-t).
$$

Define a stream function and then the velocity

$$
 \Psi(x,z)=\sum_{ki}Z_{ki}\sum_{\ell=0}^3 h_\ell
                  e_{A_i+s\ell}(x)e_{C_k}(z),\qquad
 L=(Q,0,P),\quad R=(-\Psi_z,0,\Psi_x),\quad U=L+R .
$$

Both fields are solenoidal and have zero mean. The largest low
radius is below $\sqrt{22^2+2^2}\,d<23d$. The smallest high radius
exceeds $\sqrt{12^2+20^2}\,d>23d$, and every frequency coordinate is
below $26d$ in magnitude. All velocity coefficients are linear in the inputs.

## 2. The integrated trace identity

Put $H=\Psi_{zz}-\Psi_{xx}$. Substitution gives

$$
 F=\big((Q-\Psi_z)^2-(P+\Psi_x)^2\big)\Psi_{xz}
         +(Q-\Psi_z)(P+\Psi_x)H .
$$

Both $P$ and $Q$ are even separately in $x$ and $z$, as are $\Psi$
and $H$. The mixed derivative is odd in both. In the first term,
even after expanding the squares there is always an odd variable.
In the second term only $PQH$ survives integration. Orthogonality in
$x$ retains just the unshifted frequency of $H$, with multiplier
$h_0(A_i^2-C_k^2)=1$. Orthogonality in $y,z$ then gives

$$
 \boxed{\Pi_{23d}(U)=\int PQH
      =\sum_{i,j,k}X_{ij}Y_{jk}Z_{ki}=\operatorname{tr}(XYZ).}
$$

The sign applies to all real inputs with either sign of the trace.
Varying $Z$ over a dual basis would call the flux repeatedly for a
full matrix readout.

## 3. Exact samples, and the formula they require

Use the same $n$ nodes for each axis,

$$
 x_a=\frac{(2a+1)\pi}{4ng},\qquad 0\le a<n.
$$

Only a small part of the physical period is sampled. The standing
waves and their symmetries matter. At a node, the shift $s\ell$
multiplies both cosine and sine by $(-1)^\ell$. Direct substitution gives

$$
 \sum_{\ell=0}^3(-1)^\ell h_\ell(A_i+s\ell)^p
     =\begin{cases}0&p=0,1,\\1&p=2.\end{cases}
$$

The $p=0,1$ identities set $R=0$ at every node and kill
$\Psi_{xz},\Psi_{zz}$. The last identity gives
$H(x_a,x_c)=\sum_{ki} Z_{ki} e_{C_k}(x_c)e_{A_i}(x_a)$.
Consequently **the full local density** at node $(a,b',c)$ is exactly
$F=PQH$. The high-mode work density $J$ vanishes there, even if one
first projects the nonlinearity. For $X=Y=Z=I_n$ its integral is $n$.

Let $O_A$ have entries $e_{A_i}(x_a)/\sqrt n$ and define $O_B,O_C$
likewise. They are the orthogonal cosine transform of type IV up to
signs. The offsets $12d,0,20d$ contribute fixed signs, and summing
products of cosines reduces to
$\sum_a\cos((2a+1)j\pi/(2n))=0$ for $1\le j<2n$.
With $\widetilde X=O_AXO_B^\top$, $\widetilde Y=O_BYO_C^\top$ and
$\widetilde Z=O_CZO_A^\top$,

$$
 n^{-3} F(x_a,x_{b'},x_c)
    =\widetilde X_{ab'}\,\widetilde Y_{b'c}\,\widetilde Z_{ca},
 \qquad n^{-3}\sum_{a,b',c} F(x_a,x_{b'},x_c)=\Pi_{23d}(U).
$$

Keeping just the carrier instead of all four shifts still gives the
right integral but loses the pointwise cancellations. The uniform grid
with more than $3K$ points per axis integrates both densities for every
bandlimited field, by the absence of aliasing into the zero frequency.

## 4. Sharp noise budget

Suppose the entries of $X,Y,Z$ are independent standard real Gaussians.
Each transformed array has the same law as the original, and the
three arrays are independent. The $N=n^3$ node products are orthonormal
in $L^2$, including pairs sharing a factor. The target trace has energy
$N$. Multiply each weighted density by $1+\xi_{ab'c}$, with conditional
mean error zero and conditional covariance $vI$ given the matrices,
$v>0$. The unbiased sum has mean squared error $vN$. In fact this first conclusion still holds with
arbitrary correlations between gains if their joint law is independent
of the inputs and each centered error has variance $v$. Distinct node
products have zero inner product. The competing-reader lower bound
still requires the covariance floor. Scaling the sum by
$1/(1+v)$ lowers the loss to

$$
 \mathbb E\,|\widehat T-T|^2/N = v/(1+v).
$$

The [calibration bound](RECORD_RIGIDITY.md) gives exactly this lower
bound for any fixed linear combination of $N$ separate noisy local
functions with one linear probe per matrix, even when those functions
are nonlinear. A nonlinear decoder after gain errors can break the bound. It also rules out fixed positive explained fraction with
$o(n^3)$ bounded-width readings for fixed $v$. Reading the full density
here requires a velocity and a high-mode derivative. At the special
nodes all information used reduces to three scalar probes. The
calculation assumes exact nodes and exact linear probes before gain
error. Misplaced sensors and inaccurate masks are separate questions.

For a general linearly coded cube field, a sample of $F$ depends on
at most $3+9$ linear forms per matrix. The uniform grid uses
$(3K+1)^3$ samples. The same bound applies to any estimator that
sums arbitrary local functions of those probes with a fixed positive
conditional covariance floor. At any fixed relative mean squared error
strictly between zero and one, this gives $n=O(K)$. For the sparse
design $K=26n$ suffices and replication by a fixed number of independent
readings gives any desired fixed accuracy. A spatial integral
implemented as one error-free global operation is outside that comparison.

The usual dense grid also reaches this order of growth without
relying on the sparse identity. Take $g=1,K=26n$ and replace $R$
by $dR$ to balance the three legs. The spatially integrated flux is now $dT$.
For every point each component of $U$ and of $\nabla(dR)/d$
has Gaussian standard deviation $O(n)$, since $|h_\ell|\le d^{-2}$
and all three arrays contain $n^2$ entries. By Hölder and the sixth
Gaussian moment, each density has second moment $O(d^2n^6)$.
Averaging over $M=(3K+1)^3$ sites and dividing by $d$, the conditional
gain covariance $vI$ therefore gives total mean squared error
$O(v n^6/M)=O(vn^3)$. This estimate also applies to $J$ using the
derivative bound for $U$. The constants can be reduced in the final
error estimate by a fixed number of independent repetitions.

## 5. Signal size at fixed intensity

Here is a distinction between **relative calibration** and **absolute
signal strength**. Keep the Gaussian input distribution and write
$T=\operatorname{tr}(XYZ)$. Suppose any deterministic linear encoding
of the three matrices in a cube field satisfies
$\sup_x \mathbb E|U(x)|^2\le A^2$. For any cut,

$$
 \left|\mathbb E[T\Pi_b]\right| \ \le\ C\min(b,\sqrt3 K) A^3 .
$$

Move the derivative to the low modes. In a product of three linear
probes, only terms containing one entry of each matrix pair with $T$.
For such a term the pairing is the trace of the product of the three
coefficient matrices in index order, bounded by their Frobenius norms
multiplied together. Each nondifferentiated probe has coefficient
norm at most $A$. The coefficient norm of each low derivative has
spatial $L^2$ norm at most $\min(b,\sqrt3 K)A$ by Parseval.
Sum the fixed number of terms and use Cauchy–Schwarz in space.
This proof needs a deterministic encoding, or a uniform bound
conditional on any independent random choice of the encoding.

Thus if $\Pi_b=\alpha T$ exactly,

$$
 |\alpha|\,n^3\le C\min(b,\sqrt3 K) A^3,\qquad
 \|\Pi_b\|_{L^2(\mathbb P)}\le C\min(b,\sqrt3 K) A^3 n^{-3/2}.
$$

For relative RMS error $\|\Pi_b-\alpha T\|_2\le\delta|\alpha|\|T\|_2$,
$\delta<1$, insert $1-\delta$ on the left of the first inequality,
and multiply the right of the second by $(1+\delta)/(1-\delta)$.
The construction at $K=26d$ attains this order at $b=23d$.
Use $U=(A/(C_0 n))(L+dR)$ with a sufficiently large numerical
$C_0$. The pointwise second moment bound follows as in §4, and the
trace multiplier is $d(A/(C_0n))^3$. Each input leg carries comparable
integrated energy. For the high leg this follows already from its
carrier, since $d^2(A_i^2+C_k^2)h_0^2$ is bounded below uniformly.

When $A\asymp K^{-1/3}$, the dimensional scale $KA^3$ stays of order
one. The encoded trace has RMS only of order $n^{-3/2}$. Its
**unconditional mean is zero** by Gaussian sign symmetry. An additive
error floor independent of $n$ on the integrated scalar would swamp
that signal. A transfer comparable to a sustained mean turbulent
flux requires extra structure beyond this linear Gaussian experiment.
Replacing a pointwise moment bound by spatially averaged energy
alone removes a hypothesis used in the estimate.

## 6. An exact obstruction to invariance

Set $X_{00}=Y_{00}=1$ and all other entries to zero, including $Z$.
Write $a=A_0,b'=B_0,c=C_0$. At the initially empty wave
$k=(a,2b',c)$ both ordered terms together give $i(c,0,a)/4$.
The second component after Leray projection is

$$
 -i\,a b' c /(a^2+4(b')^2+c^2)\ne 0.
$$

This wave lies in the retained cube for every $n,g$. All encoded fields
have zero second component everywhere. Consequently the Eulerian vector
field leaves the code, also with diagonal viscosity and forcing confined
to the code. An invariant flow would need an additional mechanism.

## 7. Checks and scope

Run `python3 -B checks/verify_trace_flux.py` from the research overlay.
It checks the six $(n,g)$ pairs $(1,1),(2,1),(3,1),(4,1),(2,5),(3,2)$.
An expansion of both advection orders verifies every monomial of the
three integrated densities by exact rational arithmetic. It repeats
the selection modulo the dense-grid size, counting 6,480 ordered
triads per quadrature. A separate root-of-unity calculation checks
the three discrete Gram matrices and 451 high-mode node evaluations
including first derivatives. The mask bounds have 5,355 rational tests.
The retained-wave leakage test also checks the signed coefficient directly.
These tests guard the construction. They do not replace the all-size proof.

The unshifted geometry is related to the complex two-input placement in
[Single wave](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/docs/SINGLE_WAVE.md#a-positive-example).
A different [one-field construction](SELF_UPDATE_FLUX.md) carries a
bank of independent products with arbitrary encoders. The family here
directly wires the three real matrix indices and optimizes a specified
readout in the presence of multiplicative errors. Neither construction
claims that physical trajectories visit these fields.
