# When noise acts on the six actual Fourier products

A low separated rank explains what a noiseless bilinear decoder can do.
With a different random gain on every product, the **size** of the
linear maps also matters. Here is an order-sharp tradeoff for the
particular six-channel quadrature used in Workshop, including the
quadratic update and the cubic cut measurement. All ranks and norms
are real. All errors below are relative **squared** errors.

## A list inequality

Let $T$ be the trace tensor of three side-$n$ matrices, $N=n^3$.
Write $F=\sum_{s=1}^r a_s\otimes b_s\otimes c_s$,
$t_s=\|a_s\|\|b_s\|\|c_s\|$, and
$\Gamma=\|A\|_{\rm op}\|B\|_{\rm op}\|C\|_{\rm op}$ for the
three tables of rows. Put $u=\langle T,F\rangle/N$ and
$S=\sum_s t_s^2/N$. Then
$$
 n|u|\le\Gamma,\qquad rS\ge u^2 N,\qquad \Gamma^2 S\ge u^4 N. \tag{1}
$$
For an individual row the trace inequality gives absolute pairing
at most $t_s$. Sum with the first row norm bounded by the operator
norm and Cauchy–Schwarz on the other rows. Since each table has
$n^2$ columns, this gives $|u| N\le n^2\Gamma$. Ordinary
Cauchy–Schwarz gives the second result. For the third, use
$$
 \sum t_s^{2/3}\le n^2\Gamma^{2/3},\qquad
 (\sum t_s)^4\le(\sum t_s^{2/3})^3\sum t_s^2
$$
by Hölder twice. In particular independent centered multiplicative
errors of variance $v$ on the rows yield relative risk at least
$$
 (1-u)^2+vN\max\{u^2/r,\ u^4/\Gamma^2\}.
$$
Use independent white inputs, or coefficient squared error, and
pair matrix outputs with an independent third input. Repeating each
of the $N$ elementary triples $\rho$ times with scale $u/\rho$ on
one leg gives equality in both noise bounds and in the displayed
risk. It need not saturate the first inequality in (1).

The trace norm and growth ingredients are classical. Compare
[Derksen, Corollary 1.10](https://arxiv.org/pdf/1308.3860#page=5),
[Dai and Lim, $3](https://arxiv.org/pdf/2207.08769#page=6)
and the row interpolation in
[Yan Ru Pei, equations (3)–(4)](https://hexagonmath.org/pdf/2612.05160v1#page=2).
Our application needs to retain all contributions sharing the same
physical multiplier.

## Fix the error location

Use the cubical real solenoidal Fourier space with both signs and
Haar-probability spatial norm as in [Self-update flux](SELF_UPDATE_FLUX.md).
Normalize $V_K$, $N_K(U)=V_K(U,U)/2$ and
$\Pi_b(U)=\langle U_{>b},N_K(U)\rangle$ by $K^{5/2}$. The last
quantity is low-mode gain, the negative of outward transfer. In this
experiment **the high-work formula** specifies the noisy channel.
Noise need not conserve energy, so replacing it by the low-work
formula is not an innocuous rewrite.

Take $q=3K+1,Q=q^3$. Evaluate the six real probes
$x,y,z,x+y,x+z,y+z$ at every grid point, with samples scaled by
$1/\sqrt Q$. Multiply corresponding values. Each of the $6Q$ scalar
products now gets its own independent multiplier $1+\xi_s$, errors
centered, independent of inputs and of variance $v>0$. For the
diagonal evaluation square each probe before its gain. Apply
[unpackFlux](https://github.com/todd866/workshop/blob/2f917b8260668117bdc60fd16292e22e32623cbb/lean/mathlib/Whole/RecordFourier.lean#L38-L63),
doubling diagonal entries and subtracting the two diagonal probes
from each sum probe. Use unitary inverse analysis on retained modes,
projected divergence and the compensating factor $\sqrt Q/K^{5/2}$.
Halve the diagonal result. The forward encoder $L$ and linear product
decoder $H$ have uniformly bounded operator norms. Indeed the six
probes have Gram eigenvalues $5,2,2$, unpacking has norm at most
$\sqrt{30}$ by its squared entries, and divergence costs at most
$\sqrt3 K$. Hence $\|L\|\le\sqrt5,\ \|H\|\le8\sqrt{90}$ for
$K\ge1$. Quadrature is exact in the noiseless case since no nonzero
multiple of $q$ occurs in a product frequency minus a retained one.

The three allowed experiments use independent standard Gaussian
matrices $X,Y,Z$ and fixed linear maps. Their amplitude budget is
$A$ as follows.

| Experiment | Input and readout | $A$ |
|---|---|---|
| Vertex to $XY$ | $E_1 X,E_2 Y$ then linear $D$ | $\|E_1\|\|E_2\|\|D\|$ |
| Update to $XY$ | $E_1 X+E_2 Y$ then linear $D$ | same |
| High-work flux to $\operatorname{tr}(XYZ)$ | $\sum E_i X_i$ with $(X_i)=(X,Y,Z)$, scalar multiplier $d$ | $|d|\prod_i\|E_i\|$ |

Norms in the table are operator norms. A single call is used.

**Bounds.** Squared error $0<\eta\le1/4$ implies
$$
 A\gtrsim (1-\sqrt\eta)n,\qquad
 K^3\gtrsim v n^3/\eta,\qquad A^2\gtrsim v n^3/\eta.          \tag{2}
$$
To see this, pair the matrix output with $Z$ as above. Project each
channel's full random-input polynomial onto tridegree $(1,1,1)$,
denoting its coefficient tensor by $F_s$. For the flux there are
three choices of the high input, each with the two remaining probe
orders combined. For the other tasks there is only one. A separated
term's three row tables are compositions of the encoders with $L$
or the high projection and $H^*$, using the transposed output
decoder in the matrix case. Their operator norm product is $O(A)$.
The projection drops terms missing an input by independence.
The sum of all projections has pairing $uN$ with $u\ge1-\sqrt\eta$.

For $z_s=\langle T,F_s\rangle$, the preceding row estimates and
subadditivity of the $2/3$ power give
$$
 \sum |z_s|\lesssim n^2 A,\qquad
 \sum |z_s|^{2/3}\lesssim n^2 A^{2/3}.
$$
Inside one channel cancellations are possible. But $F_s$ has rank
at most three so the [whole-leg projector bound](GAUSSIAN_TRACE.md)
gives $z_s^2\le3^{3/2}\|F_s\|^2$ for the **sum**. The actual noise
cost is at least $v\sum_s\|F_s\|^2$, by orthogonal projection and
independence of gains. Apply (1)'s two Hölder arguments to $|z_s|$
to prove (2).

## Achievability with all pure terms included

For integer $\rho\ge1$ and $K\ge36n\rho^{1/3}$ choose the largest
odd $m$ with $12m\le K$. Then $m\ge K/36$. Use the bounded maps
$E_1^0,E_2^0,D_0$ and $Z_0=D_0^*$ in
[the masked construction](SELF_UPDATE_FLUX.md#one-quadratic-evaluation).
The unnormalized decoded vertex on separate packets, or the update
on their sum, gives $m^{5/2}(a\odot b)$. The high-work cut at $9m$
on the three packets gives $m^{5/2}\langle a\odot b,c\rangle$.
In the matrix case the polarized mixed term is exactly the vertex.
The other two terms vanish after decoding.

Assign $R=n^3\rho\le m^3$ different slots to the elementary triples
and repetitions. Use the entries $s_l X_{ik},t_l Y_{kj},s_l t_l Z_{ji}$
at slot $l$, zeros elsewhere, with independent random signs $s_l,t_l$
across slots. The last table is interpreted as the adjoint readout
when the output is a matrix. Each replication map has norm
$\sqrt{n\rho}$, even with signs. A common output multiplier
$(K/m)^{5/2}/\rho$ makes the answer exact before noise. Thus
$A^2\lesssim n^3\rho$.

Bounding only the tridegree projection would leave a gap in this
upper bound. For any one list with row $w$ on occupied slots, its
linear form in signed repeated white entries has sixth moment at most
$225\|w\|^6$ over signs and inputs. Indeed, conditioning on the
entries, expansion of a Rademacher sixth moment costs at most
$15(\sum w_l^2 X_{i(l)}^2)^3$. Jensen on normalized squared weights
and the Gaussian sixth moment 15 finish the bound, repetitions allowed.
Each of the three sign lists is marginally independent across slots.
Hölder controls a product of three squared forms without any joint
independence requirement. Expand the bounded number of terms per
channel including pure terms, and use the squared sum bound by the
sum of squares times that number. Each pre-replication table restricted
to occupied slots has bounded row norms and squared Frobenius norm
$O(R)$ by its operator norm. The total squared response before
the common multiplier is therefore $O(R)$ in expectation. The actual
relative noise cost after that multiplier is $O(v/\rho)$. Choose
one fixed pair of sign lists attaining the average or better.

Consequently at fixed positive $v$ and fixed small $\eta$, under
$A\le K^\sigma$ with $\sigma>0$ and
$K=\mathrm{Re}^{3/4+o(1)}$, the largest matrix side has exponent
$\min(3/4,\sigma/2)$ in Reynolds number. This statement assumes the
particular independent errors **before** unpacking. It does not
transfer to a common multiplier on the final scalar, or to noiseless
unrestricted encoders, or to an unknown error law in a fluid.

## A check with no hidden factors of two

At $m=n=\rho=1$ take scalar waves
$a=2X\cos3z,\ b=2Y(1-\cos x)\cos8z,\ c=2Z\sin x\cos11z$
along axes one, two and two respectively. Then
$-\int ab\,\partial_x c=XYZ$. For $K=12,13,22$, multiplying the
unit-variance relative noise risk by $q^3$ gives

| Readout | Whole response | Tridegree alone |
|---|---:|---:|
| Vertex | $35/4$ | $35/4$ |
| Update | $23487/8$ | $35/4$ |
| Flux | $48099/8$ | $35/4$ |

[Exact checks](../checks/verify_record_gain.py) form Laurent polynomials,
fold modulo $q$, compare direct squaring and Fourier pairing, and use
integer Gaussian moments. The flux noise ratio is $48099/70$. This
finite discrepancy quantifies why the projected lower-bound argument
by itself cannot justify the construction.
