# The spherical field is dominant in the spin complement

For the [Hoppe–Yau convention](https://github.com/todd866/workshop/blob/dd89ff7b1537c5123b92a3b954649188736da953/note/note.tex#L105-L114) and every
$N\ge 2$, the maximum real and complex differential rank of
$Q(W)=[L^{-1}W,W]$ is $N^2-4$. In particular the complex image is Zariski
dense in the annihilator of the three spin generators. The real image
contains a relatively open set there. This answers the reduced dominance
question in [#202](https://github.com/todd866/nine-fourths/issues/202).
The proof below is an argument over characteristic zero. The accompanying
exact calculations test it at finite sizes.

Set $F(P)=Q(LP)=[P,LP]$ on traceless matrices. The change of input is
invertible. The [three angular momentum constraints](FIELD_JACOBIAN.md)
give the upper bound. For the lower bound we construct real points using
Hermitian $X$ and stream $P=iX$, so $F(P)=-[X,LX]$. Work with the commutator
$[X,LX]$ and allow complex variations. At a real
point this computes the complexification of the real derivative.

## A path of vectors

In increasing magnetic order set $r=N-1$ and $d_j=(j+1)(r-j)$ for
$0\le j<r$, with missing boundary terms zero. The spin ladder entries are
$\sqrt{d_j}$. Encode a traceless tridiagonal $X$ by $r$ triples
$v_j=(a_j,b_j,c_j)$ where

$$
a_j=X_{j+1,j+1}-X_{jj},\quad
b_j=X_{j+1,j}/\sqrt{d_j},\quad c_j=X_{j,j+1}/\sqrt{d_j}.
$$

This is a linear isomorphism. The diagonal differences determine the
diagonal up to a constant which the trace fixes. The three sequences
transform under $L$ by the same operator

$$
(Bu)_j=2d_j u_j-d_{j-1}u_{j-1}-d_{j+1}u_{j+1}.
$$

Indeed the diagonal of $LX$ is $d_{j-1}a_{j-1}-d_j a_j$ at vertex $j$.
Taking its forward difference gives $Ba$. Substitution in the two first
off-diagonals gives $Bb,Bc$ since $2s(s+1)-2m_jm_{j+1}=2d_j$.

For sequences $u,w$ put $D_j(u,w)=u_j(Bw)_j-w_j(Bu)_j$. Writing
$Y=[X,LX]$, direct multiplication gives

$$
Y_{j+1,j}/\sqrt{d_j}=D_j(a,b),\quad
Y_{j,j+1}/\sqrt{d_j}=-D_j(a,c),\quad
Y_{jj}=d_{j-1}D_{j-1}(b,c)-d_jD_j(b,c).
$$

These three output bands therefore recover the three $D$ sequences,
using prefix sums on the diagonal. In turn, with
$e_j=u_jw_{j+1}-w_ju_{j+1}$,

$$
d_jD_j(u,w)=d_{j-1}d_j e_{j-1}-d_jd_{j+1}e_j .
$$

Prefix sums recover every $e_j$ since the interior weights are nonzero.
Thus on tridiagonal inputs the three low bands are an injective linear
image of the $r-1$ exterior products $v_j\wedge v_{j+1}$.

## Rank of the exterior products

Take $r\ge 2$. Suppose consecutive pairs are independent and consecutive
triples form bases. A variation in the kernel satisfies

$$
\dot v_j\wedge v_{j+1}+v_j\wedge\dot v_{j+1}=0 .
$$

Wedging with either endpoint shows that both variations belong to the
plane of that edge. Each interior variation therefore belongs to the
intersection of its two planes, the line through its own vector. Each
endpoint may also move along its sole neighbour. Substitution leaves
just $\alpha_j+\alpha_{j+1}=0$ on the coefficients along the original vectors. There
are three free scalars, one alternating coefficient and two endpoint
coefficients, including when $r=2$. Hence the rank is $3(r-1)$.
For $r=1$ the map has no outputs and again has rank $3(r-1)$.

## Restoring the other bands

Choose $a_j=1$, $b_j=j+\mathrm{i}j^2$, $c_j=j-\mathrm{i}j^2$ with $\mathrm{i}^2=-1$.
The triples come from an invertible coordinate change of $(1,j,j^2)$, so
the independence tests follow from Vandermonde determinants. For real
$t$ let $X_t=S_3+tT$ where $T$ contains just these two off-diagonals.
This is Hermitian.

For $t\ne0$ precompose the derivative at $X_t$ with scaling the two
first off-diagonal input bands by $t$. Divide the output diagonal by
$t^2$ and both first bands by $t$. Keep all other coordinates unchanged.
These invertible changes preserve rank. Split inputs and outputs into
low bands (offsets $0,\pm1$) and high bands ($|j-k|\ge2$).

* The low-to-low block is exactly the preceding tridiagonal derivative
  at the unscaled triples, by the displayed formulas.
* The low-to-high block tends to zero. The only high output of a
  tridiagonal input has offset $\pm2$ and is quadratic in the first
  bands.
* The high-to-low block stays bounded and has a limit. The Laplacian
  preserves offsets. Commuting with a first band changes an offset
  by one and contributes a factor $t$, so no high input can reach
  the diagonal and a first-band output is divisible by $t$.
* The high-to-high block tends to $[S_3,(L-2I)H]$ on high inputs $H$,
  since $LS_3=2S_3$. It is invertible. On offset $k$ the commutator
  with $S_3$ is multiplication by $k$. In the Hilbert–Schmidt inner
  product $\langle H,LH\rangle=\sum_a\|[S_a,H]\|^2\ge4\|H\|^2$
  on the high bands, using the $S_3$ term alone.

The limiting block triangular matrix has rank
$3(N-2)+(N-1)(N-2)=N^2-4$. A witnessing minor remains nonzero for all
sufficiently small nonzero real $t$. In fact the scaled entries are
polynomials, so there are only finitely many possible exceptional $t$.
For $N=2$ the target is zero and $L=2I$ on traceless matrices.

The submersion theorem now gives a real open set in the spin complement
and complex dominance. Maximal rank holds off a proper algebraic set.
At a maximal-rank point the local fibre has dimension three. No orbit,
spectrum or angular momentum was fixed in the input. This reasoning
alone does not give a real inverse at an arbitrary reduced target.

## Why the imaginary part matters

As a check, replace $b_j,c_j$ by $j,j$. Now the unscaled triples span
one plane for $N\ge3$. The projected derivative on tridiagonal inputs
has rank $2r-1$. In-plane variations prescribe the $r-1$ oriented area
variations successively along the path, since no vector is zero.
The $r$ transverse coordinates map injectively into the other two
exterior-product components. Vanishing on an edge would force both
transverse coefficients to be zero by independence of its endpoints.
The same limit argument gives rank at least $N(N-1)-1$ for small
nonzero $t$.

This is sharp even among **all** real symmetric $X$ in this magnetic
basis, with the derivative still allowed every traceless variation.
Transposition commutes with $L$ by the ladder formula. A symmetric
variation therefore gives a skew-symmetric output. That space loses
one dimension to the skew-symmetric spin generator $S_+-S_-$ by
trace orthogonality. Skew-symmetric variations have dimension
$N(N-1)/2$ to start with. Adding gives at most $N(N-1)-1$,
a loss of $N-3$ compared with the unrestricted maximum for $N\ge3$.
The restriction here is on $X$ at the evaluation point. General
physical streams $iX$ allow complex Hermitian $X$.

At $N=3$ the planar example at $t=1$ has rank four and at $t=1/2$
it has rank five. Thus full rank of the scaled limit alone would not
justify setting $t=1$.

## Every reduced real target at size three

Use the [Cartesian spin-one identity](https://github.com/todd866/workshop/blob/dd89ff7b1537c5123b92a3b954649188736da953/note/note.tex#L932-L934)
$Q(W)=[W,W^{\mathsf T}]/6$. The spin algebra is the real skew-symmetric
part of $\mathfrak{su}(3)$, so a reduced target is $iC$ with $C$ real
symmetric traceless. Choose an orthonormal basis in which $C$ has zero
diagonal. Indeed a unit vector giving zero quadratic value exists
between the extreme eigenvectors by continuity. The compression to its
orthogonal plane is again traceless, so repeat there. The last diagonal
entry is then zero.

In this basis fix any distinct real $\beta_j$ summing to zero and put
$B=\operatorname{diag}(\beta_j)$. Set $A_{jj}=0$ and
$A_{jk}=3C_{jk}/(\beta_k-\beta_j)$ for $j\ne k$. Then $A$ is real
skew-symmetric. Transforming back by the same real orthogonal change,

$$
W=A+iB\in\mathfrak{su}(3),\qquad Q(W)=i[A,B]/3=iC .
$$

This includes zero and gives infinitely many preimages by varying the
spectrum of $B$. Real surjectivity for larger sizes is left undecided.

## Reproduction

Run `python3 checks/verify_sphere_inversion.py` at the Workshop root.
The check uses ladder matrices rescaled to rational entries and exact arithmetic.
It also tests the Cartesian inverse on a rotated example. See
[all three operators](FIELD_JACOBIAN.md) for separate witnesses and
[the size-four torus](TORUS_FOUR_FIBRE.md) for a different obstruction.
