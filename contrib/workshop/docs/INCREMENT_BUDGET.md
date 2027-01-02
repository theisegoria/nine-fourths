# How many simultaneous increments determine the cost of a quadratic update?

Let $u$ be a real mean-zero solenoidal velocity on the three-torus,
supported in a finite Fourier cube. Assume finite fourth moments
and a translation-invariant law. Set
$Y=N(u)=\mathbb P_K\nabla\cdot(u\otimes u)$ with Leray projection
and truncation. A *direction* is a fixed real output field. Measure
the best mean squared error using an affine map and $d$ directions
with arbitrary scalar coefficients depending on the input. Linear
computations are free, as in [the mirror example](FOUR_FIFTHS_RECORD.md).

**Result.** The whole optimal error curve is determined by joint
vector increments across two freely placed segments if their relative
position is retained. Only moments through order four are needed.
Equivalently for sufficiency one may use three increments rooted at a
common point. In general, even the full distribution of **two**
simultaneous increments from a common point is insufficient. An example
in a cube of radius six needs two directions versus one at a common
tolerance. This last difference is finite and small. The
[one-increment obstruction](FOUR_FIFTHS_RECORD.md) has a growing gap.

There is also a [cutoff-two example](TRANSFER_COUPLING.md) with
positive mean flux. Even the distribution of the complete modal work
vector, observed separately, agrees in that construction.
The [cubic separation](CUBIC_GAP.md) amplifies this obstruction.

## 1. The observable cost

All error norms use the real spatial $L^2$ inner product with Haar
probability, followed by expectation. For $X=u$, let $C_{AB}$ denote
a centered cross-covariance matrix in real orthonormal coordinates.
Write $C^\dagger$ for the Moore–Penrose inverse. Put

$$
 H=C_{YY}-C_{YX}C_{XX}^{\dagger} C_{XY}.
$$

If $\lambda_1\ge\lambda_2\ge\cdots$ are its eigenvalues with
multiplicity, then

$$
 \inf_{L,a,f_j,v_j}\mathbb E
   \left\|Y-LX-a-\sum_{j=1}^d f_j(X)v_j\right\|^2
       =\sum_{j>d}\lambda_j .                                  \tag{1}
$$

Here $L$ is linear, $a,v_j$ fixed and $f_j$ measurable. First project
$Y$ onto the affine functions of $X$. The residual $W$ is orthogonal
to that space and has covariance $H$, also with dependent or unused
input coordinates. For a fixed span $S$ of directions the component
inside $S$ can be fit exactly, since $Y$ itself is a function of
$X$. Outside $S$ the best fit is the orthogonal complement of the
affine projection. Thus the remaining loss is
$\operatorname{tr}H-\operatorname{tr}(P_S H)$. In an eigenbasis the
subtracted trace is a weighted sum of eigenvalues with weights in
$[0,1]$ summing to $\dim S$. Choosing the top eigenvectors attains
(1). This is the usual principal-component argument applied after
linear regression. Counting fixed directions does not price the
nonlinear functions that produce the coefficients.

## 2. Sufficiency, including a finite sampling prescription

For four freely specified sites $x_0,x_1,x_2,x_3$, the law of the
three vector differences from $x_0$ determines every product of four
differences among the sites. The fourth moments needed below can also be obtained by varying
four slots independently and removing terms missing a slot.

For a function of $x_0,\ldots,x_j$ let $C_i$ subtract its average
in $x_i$ holding the other sites fixed. The $C_i$ commute.
They kill terms missing any site after all are applied. In a
multilinear term with exactly one velocity at each independent site
they change nothing, by the **samplewise** zero spatial mean. Write
$u_i=u(x_i)$, $d_{ij}=u_i-u_j$, $B_i=u_i\otimes u_i$. For
the covariance of the nonlinearity we need only
$\mathbb E[B(x)\otimes B(y)]$. Recover the symmetric pairs by

$$
 C_0 C_1 C_2 C_3\,\mathbb E[d_{01}^{\otimes 2}\otimes d_{23}^{\otimes 2}]
   =4\,\mathbb E[(u_0\odot u_1)\otimes (u_2\odot u_3)] ,
$$

where $\odot$ is the symmetrized tensor product with factor $1/2$.
After centering set $x_0=x_1=x$ and $x_2=x_3=y$. For the mixed covariance,

$$
 C_0 C_1 C_2\,\mathbb E[d_{01}^{\otimes 2}\otimes d_{23}]
     = -2\,\mathbb E[(u_0\odot u_1)\otimes u_2] .
$$

Keep $x_3$ arbitrary and again coincide the first two positions.
For second moments,

$$
 C_0 C_2\,\mathbb E[d_{01}\otimes d_{23}]=\mathbb E[u_0\otimes u_2].
$$

These formulas use the vector components, including the order of the
two pairs. In particular the last identity retains the antisymmetric
cross-covariances that a one-separation variance can lose. Applying
the known linear Fourier map $B\mapsto\mathbb P_K\nabla\cdot B$
to the corresponding slots now gives all covariances in (1) and the
target energy. Homogeneity allows a common translation of the four
sites, so the observations needed are indexed by two displacement
vectors and the vector between their origins.

All expectations before centering have degree at most $2K$ in each
coordinate of each independent point. A uniform grid of $4K+1$ points
per axis for each of the four sites suffices, using simultaneous
translation to remove one position. Use discrete averages before
coinciding points and Fourier interpolation. This concerns exact
ensemble moments. The number of trials needed to estimate them, the
conditioning of the inverse in (1), and the cost of evaluating a
predictor learned from them are separate issues.

For the common-origin version, three increments recover both disjoint
differences by subtraction.

### A direct two-segment estimator

There is an alternative that avoids interpolating a four-point function.
Choose four sites $x,y,z,w$ independently and uniformly on the same
grid, independently of one common field draw. Keep the ordered
increments $a=u(x)-u(y)$, $b=u(z)-u(w)$ and the origin separation
$x-z$. No absolute velocity or absolute position is needed.
For each nonzero retained $k$ put

$$
 F_k(a)=\binom{a}{iP_k a(k\cdot a)},\qquad
 M_k=\mathbb E\!\left[e^{-ik\cdot(x-z)}F_k(a) F_k(b)^*\right] ,
$$

where $P_k$ is the Leray projector and $*$ denotes conjugate transpose.
Then **one pair of increments per field draw** gives an unbiased
simultaneous estimate of all the joint Fourier covariance blocks

$$
 M_k=\mathbb E
 \left[\binom{u_k}{Y_k}\binom{u_k}{Y_k}^*\right].             \tag{2}
$$

Indeed, condition on the field. Averaging over $y$ gives $u(x)$ for
the first moment of $a$, and $u(x)u(x)^T+\int uu^T$ for its second
moment. The extra constant disappears at every nonzero frequency.
The remaining Fourier sums are exact because their degree is at
most $3K$ per axis. The second pair is conditionally independent
and supplies the conjugate factor. Homogeneity kills the means,
all cross-frequency covariances and the unconjugated moments within
one nonzero complex frequency. Thus (1) uses only these blocks.
Count the spectra for **both** signs of $k$ to get real multiplicities,
or count one sign twice. Zero eigenvalues along $k$ can be retained.
The separation in the exponential and the pairing on a *single*
field draw matter. For instance, using independent field draws would
give zero by homogeneity.

### A finite-sample guarantee and a necessary qualification

For a quantitative bound suppose $K\ge 1$ and $|u(x)|\le U$ almost
surely for a known $U>0$. Work in units $u/U$ and $Y/(\sqrt3 K U^2)$,
using $a/U,b/U$ and $k/(\sqrt3 K)$ in $F_k$, leaving the exponential
unchanged. Let $m=(2K+1)^3-1$. Average the Hermitian parts of the
sample matrices from (2) over $n$ independent draws. Write $M_k$ and
$\widehat M_k$ for the scaled truth and estimate. For $0<\rho<1$ and
$\epsilon>0$,

$$
 n \ \ge\ 36864\,\epsilon^{-2}\log(144m/\rho)
 \quad\Longrightarrow\quad
 \Pr\{\max_k\|\widehat M_k-M_k\|_{\rm op}\le\epsilon\}\ge 1-\rho.
$$

Each component of the scaled feature has absolute value at most four.
Apply [Hoeffding's inequality](https://doi.org/10.1080/01621459.1963.10500830)
to each of the real and imaginary parts in $[-16,16]$ at threshold
$\epsilon/(6\sqrt2)$, then take a union bound over $72m$ real entries.
The Frobenius norm controls the operator norm. These conservative
constants make no independence assumption across modes.

Write $S_\lambda(M)$ for the Schur complement in the output slot
after adding $\lambda I$ to the *input* block, with the generalized
inverse at zero for true covariance matrices. Use
$\widehat H_k=S_{2\epsilon}(\widehat M_k)$ and let $H_k=S_0(M_k)$.
On the high-probability event, in positive semidefinite order,

$$
 H_k-\epsilon I\ \preceq\ \widehat H_k\
 \preceq\ S_{3\epsilon}(M_k)+\epsilon I .                  \tag{3}
$$

For any fixed output test vector, the Schur quadratic form is the
minimum of the joint quadratic form over input test vectors. The two
comparisons follow by inserting $M_k\pm\epsilon I$ before taking
minima. The estimated regularized input block is positive definite
even for absent modes. Suppose every **nonzero** input eigenvalue
in the scaled blocks is at least $\gamma>0$. Diagonalizing that block
gives

$$
 0\preceq S_{3\epsilon}(M_k)-H_k
 \preceq \frac{3\epsilon}{\gamma+3\epsilon}\,(M_k)_{YY}.
$$

Null input directions have zero cross-covariance by positivity.
By Parseval the sum of the scaled output traces is at most one,
since the normalized divergence has operator norm at most one
on the retained stress modes and $|u/U|\le 1$. Hence for the
whole optimal loss curve in **scaled squared units**, simultaneously,

$$
 |\widehat e(d)-e(d)|\le (3m-d)\epsilon+
                  \frac{3\epsilon}{\gamma+3\epsilon},
                  \qquad 0\le d\le 3m .                    \tag{4}
$$

Here $\widehat e(d)$ sums the smallest $3m-d$ estimated eigenvalues,
clipped at zero. Compare ordered eigenvalues with those of the
lower and upper bounds in (3), using the total trace of the positive
regularization bias for the latter. Clipping cannot increase the
bound. Multiply by $3K^2U^4$ for physical squared units. A count
at a specified tolerance is certified only if the adjacent loss
values can be separated from that tolerance. Estimating the whole
curve to fixed absolute accuracy can require very many trials.

### A rare event can invalidate an unbounded affine predictor

The conditioning issue arises even for $K=1$. Use uniform random
translations of the fields below. For $0<t<1$ put
$w=-\cos x\sin y$ and take

$$
 u_t=(0,\cos x,\cos y+t w),\qquad
 v=(0,0,w).
$$

Both are mean-free, real, solenoidal and uniformly bounded. In the
cube cutoff,
$Y(u_t)=(0,0,w-(t/2)\cos y)$ and $Y(v)=0$. Indeed the other term
from differentiating $tw$ has first frequency two and is discarded.
On the single translated orbit of $u_t$ an exact linear predictor
multiplies the mixed modes by $1/t$ and the pure $y$ modes by $-t/2$.
Now take $v$ instead with probability $p$ and write $q=1-p$.
The pure mode stays predictable. On the mixed modes translation
averaging diagonalizes the regression. The minimum affine loss is

$$
 \min_c \frac{q(1-tc)^2+pc^2}{4}
    =\frac{qp}{4(p+qt^2)},                                  \tag{5}
$$

since $\|w\|_2^2=1/4$. With $p=t$ this tends to $1/4$, even
though the total variation distance of the two complete field laws
is at most $t$. For $n$ independent draws the two experiments can
be coupled to agree with probability at least $(1-t)^n$. Any
estimator, even one given the **full fields**, therefore has on
at least one of the laws probability at least $(1-t)^n/2$ of
absolute error at least half the gap. Couple any estimator
randomness identically and use that one number cannot approximate
both losses more accurately on that event. There is no uniform
finite sample size for high-confidence, small absolute error
under a field bound alone. Exact population identification and
statistical stability are different questions.

## 3. Two increments at one origin can miss the cost

The following law has no prescribed cascade. It isolates the number
of simultaneous points needed for (1). Take the cube $K=6$ and let

$$
 u=(0,f(x),g(x,y)),\quad
 f(x)=\sum_{1\le |h|\le3} z_h e^{ihx},\quad
 g(x,y)=2\operatorname{Re}\sum_{p=-3}^0 y_p e^{i(px+y)} ,
$$

where $z_{-h}=\overline{z_h}$. The Fourier coordinate $y_p$ is
distinct from the physical variable $y$. These fields are real,
solenoidal and spatially mean zero. Then
$Y=(0,0,f\partial_y g)$ even after projection and truncation.
Its positive second-frequency coefficients are

$$
 Y_k=i\sum_{h+p=k} z_h y_p,\quad -6\le k\le 3.
$$

Start with seven independent standard circular complex Gaussian
coordinates $z_1,z_2,z_3,y_{-3},\ldots,y_0$ (density
$\phi_1=\pi^{-7}e^{-|v|^2}$ for their combined vector $v$). Write
$\phi_2=(2/\pi)^7 e^{-2|v|^2}$. Define Wirtinger derivatives
$D_h=\partial_{z_h}$ for $h>0$, $D_{-h}=\partial_{\overline z_h}$
and $D_0=0$, and define the fourth-order operator

$$
 \mathcal D=\det\begin{bmatrix}
 D_{-j}\\
 D_{3-j}\\
 \partial_{y_{-j}}\\
 \partial_{\overline y_{j-3}}
 \end{bmatrix}_{j=0,1,2,3}.
$$

Here each column uses the displayed $j$. Conjugation reverses the
columns and swaps the first two and last two rows, leaving $\mathcal D$
real. Every nonzero monomial has zero total wavevector since
$0+3+0+3=\sum_{j=0}^3 j$, and the two vertical frequencies cancel.
The densities

$$
 \phi_1,\qquad \phi_1+t\,\mathcal D\phi_2,\qquad t=2^{-18}
$$

are therefore translation invariant. Integration by parts preserves
the total mass and every moment of degree less than four. To check
positivity, in each determinant term the $z$ derivatives act once
on a positive and once on a negative frequency, and similarly for
$y$. A pair contributes a factor bounded by $4r^2+2$ on $\phi_2$,
$r=|v|$. Consequently
$|\mathcal D\phi_2|/\phi_1\le 24\cdot128(4r^2+2)^2e^{-r^2}
\le24\cdot128(32+16+4)<2^{18}$, using
$x^j e^{-x}\le j!$ for $x\ge0$. Both laws are also even under
$v\mapsto -v$.

**All three-point zero-sum tests agree in law.** Take any
$\ell=\sum_{s=1}^3 \eta_s\cdot u(x_s,y_s,z_s')$ with
$\sum_s\eta_s=0$. Replace each entry in the differential determinant
by its action on $\ell$. The matrix is the sum over $s$ of the outer
products of

$$
 (\eta_{s,2},\ e^{3ix_s}\eta_{s,2},\
   e^{iy_s}\eta_{s,3},\ e^{3ix_s-iy_s}\eta_{s,3})^\top
 \quad\text{and}\quad (e^{-ijx_s})_{j=0}^3 .
$$

The two $D_0$ positions vanish by the zero-sum requirement. The
matrix has rank at most three. Integrating by parts four times against
$e^{i\ell}$ gives zero change of the characteristic function. As
the test weights vary this proves equality of the full joint laws of
two increments at a common origin for **every** pair of offsets.

This determinant method uses the obstruction behind
[Cuesta-Albertos, Fraiman and Ransford, Theorem 3.5](https://personales.unican.es/cuestaj/CramerWold.pdf#page=5)
on projective hypersurfaces of non-identifying directions. Here one
also needs an invariant perturbation visible to a specific Eulerian
quadratic observable.

**The cost changes.** By sign symmetry there is no linear correlation
with the quadratic output, and the output has zero mean by homogeneity.
Translations diagonalize the covariance. For each $k$, the two real
orthonormal sine and cosine components have common variance
$\mathbb E |Y_k|^2$. For the Gaussian law this counts pairs $h+p=k$.
The perturbation adds $t\,\mathcal D |Y_k|^2$, a constant. The two
rows below give each variance and its change divided by $t$.

| $k$ | −6 | −5 | −4 | −3 | −2 | −1 | 0 | 1 | 2 | 3 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Baseline | 1 | 2 | 3 | 3 | 3 | 3 | 3 | 3 | 2 | 1 |
| Change coefficient | 0 | 0 | 0 | 0 | −2 | 2 | 0 | 0 | 0 | 0 |

To obtain the second row, for every permutation $(a,b,c,d)$ of
$(0,1,2,3)$ with $a\ne0,b\ne3$, add its sign at $k=-a-c$ and at
$k=3-b-c$. These are exactly the two ways to pair a differentiated
$z$ factor with the positive-vertical $y$ factor. Both total energies
are 48. At mean squared loss at most $45-t$, equation (1) requires
two real directions in the Gaussian case but just one after perturbing
the law. Energy and lower-order moments are unchanged. The loss gap
is intentionally small and certifies failure of exact identification.

## 4. Reproduction

Run `python3 -B checks/verify_increment_budget.py`. It checks the
14 determinant monomials, cancellations grouped into 621
three-site patterns, the positivity bound and every diagonal and
off-diagonal correction to the positive-frequency update covariance.
It also checks the exact budgets and centering factors, a discrete
Fourier instance of (2), scalar Schur bounds and (5). The core
module `lean/core/MirrorBudget.lean` checks finite contrast identities
for the polarization step. The proof
of identification from continuous data and the homogeneous law
construction above are analytical. This finite example gives no
turbulence scaling by itself.
