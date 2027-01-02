# Which matrix does a Fourier measurement test?

There are three distinct locality questions. What is the rank of one
scalar readout of the symmetric velocity vertex? How many stored modes
can influence a mesh sink? How large a **spatial** patch is needed to
estimate the whole field? In particular, the cutoff and the divergence
constraint have to be specified on the **prediction**, not just on
the target. Here are quantitative answers for independent Gaussian
waves. The [signed transfer examples](FOUR_FIFTHS_RECORD.md) use a
different law and a different cost model.

## Model and normalization

Use the $2\pi$ torus, Haar probability, both signs, Euclidean frequency
length and cube $B_K=[-K,K]^3\cap\mathbb Z^3$. Work at zero mean.
Write $P_p$ for transverse orthogonal projection. Set
$$
 W_r=iP_r\sum_{p+q=r}[(r\cdot U_p)V_q+(r\cdot V_q)U_p],
 \qquad N(U)=W(U,U)/2,                                      \tag{1}
$$
zero outside the cube and at zero. These are the symmetric vertex
and positive self-advection in
[the source convention](https://github.com/todd866/workshop/blob/2f917b8260668117bdc60fd16292e22e32623cbb/lean/mathlib/Whole/RecordFourier.lean#L50-L63).
For each nonzero opposite pair take independent real and imaginary
Gaussian parts of covariance $w_pP_p/2$, with conjugates at the opposite
mode. Pairs and the two fields are independent. Use $w_p=|p|^{-\alpha}$,
with white meaning $\alpha=0$. Constants in comparisons may depend
on $\alpha$, fixed cut fractions and fixed loss tolerance.

A real scalar readout has coefficients $c_{-r}=\bar c_r$ transverse
to $r$, with the bilinear dot convention in $\sum c_r\cdot W_r$.
Up to the common $i$ its whitened coefficient blocks are
$$
 D_{pq}=\sqrt{w_pw_q}\ P_p (r c_r^\top+c_r r^\top)P_q,\quad r=p+q.  \tag{2}
$$
The normalized cosine/sine pair and the two conjugate coordinates
are related by a unitary change after complexification. Thus norms
and ranks in (2) are those of the real matrix on independent whitened
coordinates. In particular the variance is $\|D\|_F^2$. Best bilinear
rank-$s$ squared loss is its squared singular tail starting at $s+1$.
Seeing only $s$ linear forms on one white input cannot improve on
this even with arbitrary nonlinear processing, by conditional
expectation. Rank here refers to a **matrix contraction**, not the
separated rank of the entire trilinear tensor.

## White inputs and a chosen number of modes

For one retained signed sum $r$, put
$A_r=\sum_{p+q=r}\|D_{pq}\|_F^2$. Then
$$
 K^3 |r|^2\|c_r\|^2/36\le A_r\lesssim K^3 |r|^2\|c_r\|^2 .
$$
The upper bound counts pairs. For the lower bound test (2) on the
right with the unit normal to $p,r$. Squared norm is at least
$| (c_r\times r)\cdot p|^2/|p|^2$. For collinear pairs take the
bound zero. Replace the denominator by $3K^2$ and include the two
zero-input positions at zero numerator. The integer box
$B_K\cap(r-B_K)$ has at least $K+1$ entries on each axis and coordinate
variance at least $K^2/12$. The mean vector is parallel to $r$.
Summation gives the claim, also for complex $c_r$.

If at most $L$ opposite pairs are read, each signed sum is one block
permutation with operator norm at most $|r|\|c_r\|$ (the two summands
act between orthogonal directions). Triangle and Cauchy–Schwarz
therefore give stable rank at least $K^3/(72 L)$. In particular at
relative squared loss $0<\eta<1$ the **cheapest nonzero readout**
requires order $\Theta_\eta(K^3/L)$ products, for $1\le L$ up to
the available number of pairs. The lower bound follows by multiplying
stable rank by $1-\eta$. In contrast
[exact readout rank](MESH_DEPTH.md#lower-bound-for-every-informative-output)
is at least $2K(K+1)^2$ for every informative output.

Here and below use the grid $M=4K+1$ with $\zeta=e^{2\pi i/M}$,
so even two unrestricted cube inputs have no collisions of sums.
For the upper example choose a cube of side
$m=\min(\lfloor L^{1/3}\rfloor,\lfloor K/8\rfloor)$ starting at
$(\lceil K/2\rceil,0,0)$ and its negative, with $c_r=P_r e_2$.
Use large $K$. The unprojected test symbol $A(r)=i(rc_r^\top+c_r r^\top)$,
extended by zero, has squared mass comparable to $H=K^2m^3$.
A coordinate shift by $l$ changes it by squared mass at most
$C H l/m$. For $l<m$ count $O(lm^2)$ boundary sites and use the
bounded derivative inside. For larger shifts use total mass.

Keep the inverse-transform coefficients at offsets
$|s|_\infty\le R$. Parseval and averaging shifts $1\le l\le
\lceil M/(R+1)\rceil$ bound the discarded mass by
$C H M/(m(R+1))$. Indeed for $|s_j|>R$ the absolute mean of
$\zeta^{ls_j}$ is at most $1/2$ by the geometric sum and
$\sin(\pi |s_j|/M)\ge2|s_j|/M$. Each sum frequency has at most
$O(K^3)$ input pairs. Comparing with the lower bound for the chosen
tests, $R=O_\eta(M/m)$ suffices, using the full grid if smaller.
Each retained spatial site needs only three scalar products for
its bilinear form, giving the matching count.

## A single high mode with colored inputs

Take $|r|\ge cK$ with $c>0$ fixed, and $\|c_r\|=1$. Write
$d=\min(|p|,|q|)$. At small scale $m\le c_1 K$ there are
$O(m^3)$ pairs at $d\asymp m$. Each block has squared norm
$O(K^{2-\alpha}m^{-\alpha})$. For a lower estimate take
$m\le |p_j|\le2m$ with signs toward $r_j$ (any fixed choice at
zero), $q=r-p$. For small enough $c_1$ all are retained and
$|q|\asymp K$. Centering the numerator of the box estimate above
can only decrease its sum. This gives mass
$\gtrsim K^{2-\alpha}m^{3-\alpha}$ on that box. Use geometric
scales with bounded overlap. The remaining comparable-size pairs
have total $O(K^{5-2\alpha})$.

* For $0\le\alpha<3$ the required rank at fixed loss is
  $\Theta_\eta(K^3)$. Delete pairs with $d<\delta K$, losing an
  arbitrarily small fixed fraction. On the rest use the operator
  norm bound for a block permutation. Equivalently apply any rank-$s$
  output projection separately to the two pieces, then the triangle
  inequality. Choose $\delta$ after $\eta$.
* For $\alpha>3$ the best relative squared loss for rank $s$ is
  $\asymp(1+s)^{-(\alpha-3)/3}$ up to $s\le c_2K^3$ with small
  $c_2$. Retain the two low ends through order $s^{1/3}$ for the
  upper bound. For the lower bound restrict to the preceding box
  and the columns $r-p$ for its rows. The opposite sum $-r$ cannot
  occur there. The block permutation has mass as above and squared
  operator norm at most $C K^{2-\alpha} m^{-\alpha}$. Choose
  $m^3$ a sufficiently large constant times $1+s$ and subtract the
  maximum captured energy. This also accounts for real readouts.
* At $\alpha=3$ and distance at least $c'K$ from the outer faces,
  for **one signed** sum the mass with $d\le m\le c_1K$ is
  $\frac{16\pi}{3|r|}\log m+O(K^{-1})$. Both signs double this to
  $\frac{32\pi}{3|r|}\log m+O(K^{-1})$. For $p$ small,
  $P_q c_r=c_r+O(|p|/K)$, $|P_q r|\le |p|$. The leading summand
  is $|r|^{-3}|p|^{-3}|P_p r|^2$. The summed error is $O(K^{-1})$.
  Replace lattice points by unit cubes: the gradient of the normalized
  angular integrand times $|p|^{-3}$ is $O(|p|^{-4})$, summable
  away from zero. The angular integral is $8\pi/3$, and the second
  low end contributes equally. Taking $m\asymp K$ gives total mass
  to the same precision.

At the critical exponent the best rank for relative squared loss
$\eta$ is $\Theta_\eta(K^{3(1-\eta)})$ under this face separation.
Indeed capturing through $m$ costs $O(m^3)$. Conversely the mass
captured by any rank-$s$ output projection is at most the low-end
mass through $m\asymp (1+s)^{1/3}$ plus $O(K^{-1})$. To see the
additive bound even for the two signs, split by **input columns**.
In a column at most two possible rows share the column. When a
low-end block is present the other block, if present, has both legs
large except when the column itself is small. In that case both are
included. For mixed columns the sum of cross bounds is
$O(K^{-1}\sum_{d\le m}d^2 d^{-3/2}K^{-3/2})=O(K^{-1})$.
The high remainder has squared operator norm $O(K^{-1}m^{-3})$.
Alternatively the two signs' low pieces are orthogonal in Frobenius
norm and the same cross estimate follows by columnwise Cauchy–Schwarz.
Changing $m$ by constant factors absorbs the additive error in the
logarithm. The same proof on a face, edge or corner with all other
faces separated uses the inward spherical wedge in the angular
integral. For moving intermediate distances the dyadic estimates
alone give lower and upper powers $K^{c_\eta}$ and $K^{3-c_\eta}$
for some positive $c_\eta$. For the lower power, the low part
through $m$ captures $O(K^{-1}\log(2m))$, the rest costs at most
$O(s K^{-1}m^{-3})$ under a rank-$s$ projection, up to a fixed factor
by the squared triangle inequality. The upper power follows by
discarding a small fraction of the logarithmic scales.

## Full field and input layout

For $3<\alpha<5$ the total squared signal is $\Theta(K^{5-\alpha})$.
The preceding high modes give the lower bound. For the upper bound
use $\sum_p w_p<\infty$ and $\sum_{q\in B_K}|q|^2 w_q=O(K^{5-\alpha})$.
The part with both legs longer than $m$ has relative mass
$O(m^{3-\alpha})$. With arbitrary free copies in a modal layout,
retaining one short leg suffices at fixed loss, using only boundedly
many inputs per output.

With **one copy** of each independent mode coordinate, bounded data
and one prescribed sink per scalar mode coordinate at bounded
occupancy, optimal mesh time is $\Theta_\eta(K)$. Indeed all but
$O_m((1+T)^3)$ sinks after $T$ rounds cannot see any low input.
At those sinks the conditional mean of the kept interactions is
zero. The squared signal in $|r|\le cK$ is $O((cK)^{5-\alpha})$:
split the convolution at the larger input, at least $|r|/2$, and
sum the other weight. The remaining scalar coordinates each carry
at most $O_c(K^{2-\alpha})$. First choose $m$ large and $c$ small,
then $T/K$ small. The accessible energy is insufficient for any
fixed positive explained fraction. The exact
[line-transform schedule](MESH_DEPTH.md#vertex-depth) gives the upper bound.


## Spatial samples with leakage charged

Store samples on the full periodic $M^3$ grid, $M=4K+1$, one site
per position. Loss counts every predicted component at every site,
including leakage outside $B_K$, with grid-average squared norm.
Allow arbitrary measurable square-integrable predictors at each
position using both inputs at offsets of maximum norm at most $R$.
This grants more access than $R$ nearest-neighbor rounds. Project
onto the multilinear Gaussian component. At each site it is a
bilinear function of precisely the observed linear forms (condition
on their spans). Average the translated rules over grid translations.
Invariance and Jensen do not increase error. Consequently a lower
bound may assume a single bilinear stencil with symbol
$$
 B(p,q)=\sum_{|s|_\infty,|t|_\infty\le R}\zeta^{p\cdot s+q\cdot t} B_{st}.
                                                                  \tag{3}
$$
Here $B_{st}$ are constant bilinear maps. The loss is the squared
symbol error summed over frequencies and transverse polarizations
with weights $w_pw_q$, by whitened orthogonality. For a single
field and target $N$ project instead to the centered quadratic
Gaussian component. Polarize the resulting symmetric form. A
centered symmetric quadratic has squared norm twice the squared
coefficient norm on white coordinates, so relative lower bounds
transfer. The true quadratic has zero mean since paired opposite
waves give zero sum. All upper constructions below also have zero
mean or can be centered by subtracting a fixed constant.

**White case.** For $0\le R\le cK$ with sufficiently small absolute
$c$, the optimal relative squared loss is
$\Theta((R+1)^{-1})$. Total squared target norm is $\Theta(K^8)$
by the per-mode estimate. For the upper bound use the earlier shift
estimate with $H=K^5,m=K$ and symbol the cut projected divergence
on the stress. The homogeneous degree-one symbol extended by zero
at the origin is Lipschitz away from the cutoff jump, since its
derivative is bounded on the unit sphere. This gives a radius-$R$
convolution of the pointwise symmetric products. It costs $O(R+1)$
mesh rounds. Partition each axis into intervals of lengths between
$R$ and $2R$ for $R\ge1$. Copy the required halos from the 26
adjacent blocks in $O(R)$ by line shifts. Zero-pad each expanded
block and kernel on side $8R+1$, evaluate the cyclic convolution
by line transforms, and keep the interior. Each block has enough
sites to simulate this padded grid with bounded congestion by
grouping bounded-size subcubes into one site. Different blocks work
independently. Radius zero needs no communication.

For a lower bound, take $(p_2,p_3,q_2,q_3)$ in a small box about
$(K/2,0,0,K/2)$, yielding $\gtrsim K^4$ disjoint slices. Choose unit
transverse inputs in the directions $e_1\times p,q\times e_1$.
These are constant in the free coordinates $p_1,q_1$. Take
$p_1=\lfloor K/2\rfloor+i,\ q_1=K-\lfloor K/2\rfloor-j$,
$0\le i,j<m=\lfloor\delta K\rfloor$. Test output component one
and divide by $i_{\mathbb C}K$ where $i_{\mathbb C}^2=-1$. The
target is upper triangular Toeplitz $a_{j-i}\mathbf1_{j\ge i}$.
At the central transverse slice $a_0=-1/3$. By continuity it stays
bounded away from zero and $|a_{d+1}-a_d|\le C/K$. Factor the matrix
as the upper triangle of ones times the triangular Toeplitz matrix
of first differences starting with $a_0$. For small $\delta$ the
second factor's minimum singular value is at least $|a_0|/2$ by
the row and column sum bounds on the strict triangle. The singular
values of the ones triangle in decreasing order are
$[2\sin((2j-1)\pi/(4m+2))]^{-1}$, $1\le j\le m$.
Indeed its inverse is first difference with final diagonal one,
whose Gram is tridiagonal with end diagonal one at the first
position and two elsewhere. Substituting
$\cos((i+1/2)(2j-1)\pi/(2m+1))$ for zero-based $i$ gives the
eigenvectors.

The stencil on each slice has matrix rank at most $2R+1$ by its
frequencies in $p_1$. The squared tail is at least
$c' m^2/(R+1)$ by summing the next $2R+1$ singular values for
$4R+2\le m$. Undo the scaling and sum slices. This proves the
lower bound. With $3<\alpha<5$ the same slices yield relative loss
$\gtrsim K^{3-\alpha}/(R+1)$, since both frequencies are of order $K$.

**Exact constraint.** If $K\ge4(2R+1)$, requiring even one of the
following almost surely forces relative squared loss at least one.

1. All output modes outside the retained cube vanish.
2. Output modes inside the cube have zero spectral divergence.

Projection and translations preserve the constraint. For each fixed
$a,b$ substitute $u=p\times a,v=q\times b$ into (3).
Output cutoff forces the result to vanish whenever
$p_1,q_1>K/2$, taking the other coordinates anywhere in the input
cube. Exact divergence forces its dot product with $p+q$ to vanish
on $|p_j|,|q_j|\le\lfloor K/2\rfloor$. Zero-mode exceptions cause
no problem because the corresponding polynomial factor vanishes.
In each coordinate these are exponential polynomials with
$2R+1$ distinct nodes and degrees at most one for cutoff, two
for divergence. A zero interval of length $(h+1)(2R+1)$ suffices
at degree $h$. Indeed the shift polynomial
$\prod_{s=-R}^R(S-\zeta^s)^{h+1}$ propagates zeros both ways.
Applying all factors except a chosen node kills every other term
and acts invertibly on that node's polynomial coefficients. Iterate
on the Cartesian box. Each offset coefficient vanishes as a
polynomial identity. In the cutoff case this gives $B_{st}=0$.
In the divergence case scale $p$ independently to separate the dot
products with $p$ and $q$. For any $u,v$ vary $p\perp u,q\perp v$.
The image is parallel to both $u,v$, hence zero for independent
directions and by continuity always. This proves the claim for
the relevant projected predictor. Zero is optimal. The true exact
answer costs $O(K)$ rounds by transforms.

**Colored upper bound without the exact constraints.** First use
the full advective derivative without pressure or truncation.
For $|p|\le |q|$ and unit transverse velocities the longitudinal
part of (1) before projection has norm at most $2|p|$, by
$|r\cdot U_p|\le |r|$ and $|r\cdot V_q|\le|p|$. The total
squared pressure cost is bounded by
$C\sum_{m\ \mathrm{dyadic}\le C K}m^{8-2\alpha}$, summing the
larger input first. For overflow, $|q|\ge K/2$ and at most
$C K^2 |p|$ choices of $q$ per $p$. The cost is at most
$C K^{4-\alpha}\sum_{m\ \mathrm{dyadic}\le C K}m^{4-\alpha}$.

A radius-$R$ derivative approximates each frequency exponentially
well on the input band. For $|x|\le2\pi K/M<\pi/2$ put
$u=(1-\cos x)/2$. Then
$$
 x=\sin x\,\frac{\arcsin\sqrt u}{\sqrt u\sqrt{1-u}}
    =\sin x\sum_{j\ge0}c_j u^j,\quad c_0=1,\quad
 c_j=\frac{2j}{2j+1}c_{j-1}.
$$
The recurrence follows by differentiating. Truncate to $j<R$,
scale by $i_{\mathbb C}M/(2\pi)$ and use $u\le1/2$. The relative
error is $O(2^{-R})$, including exact zero at the origin. Multiply
the differentiated velocity locally by the other velocity. Summing
against the input weights as for the full signal gives relative
squared loss bounded by
$$
 C_\alpha\left(4^{-R}+
 \begin{cases}
 K^{3-\alpha}&3<\alpha<4,\\
 (1+\log K)/K&\alpha=4,\\
 K^{-1}&4<\alpha<5 .
 \end{cases}\right) .                                      \tag{4}
$$
For a single input, use the centered quadratic form as above.

At $\alpha=11/3$ the dyadic energy has order $m^{-2/3}$.
At $R=C\log K$, (4) and the triangular lower bound give relative
squared error $K^{-2/3+o(1)}$, or $\mathrm{Re}^{-1/2+o(1)}$ under
the imposed cutoff. These are estimates for the indicated Gaussian
law, whose mean cubic transfer is zero. They do not prove a cascade.
The bound at logarithmic radius does not settle the least radius
for each prescribed accuracy or give a nonzero mean flux.

[Finite checks](../checks/verify_matrix_graph.py) cover projected
blocks, small-leg pressure, triangular slices, confluent rank over
finite fields, the coefficient divergence system, exact derivative
moments and periodic halos. They do not certify the analytic bounds.
