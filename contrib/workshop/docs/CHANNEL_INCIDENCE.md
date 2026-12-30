# Saving products requires extra matrix-entry incidences

An exact expression for matrix multiplication as $d$ scalar products
has three coefficient tables. Each table has at least $n^3$ nonzero
entries. **Saving even one product forces strict inequality in each
table.** More quantitatively, when $d\le 2n^3/9$, each table has at
least

$$
 n^3+\frac{4n^5}{45d}
$$

nonzero entries. A version for arbitrary subsets of matrix entries
shows that the excess cannot all sit at a small number of entries.
These counts are for direct coefficient tables, with no charge for
coefficient magnitudes, distances, or shared intermediate sums.

## Setup and exact rigidity

Fix a field and $n\ge 1$. Use the standard matrix coordinates and
bilinear coefficient pairings in

$$
 \operatorname{tr}(ABC)=\sum_{t=1}^d U_t(A)V_t(B)W_t(C).
$$

Thus the output matrix of product $t$ has entries $W_{t,ki}$ at
position $(i,k)$. For a first-leg entry $e=(i,j)$ set

$$
 S_e=\{t:U_{t,ij}\ne0\},\quad s_e=|S_e|,\quad
 \delta_e=s_e-n,\quad k_t=|\{e:t\in S_e\}|.
$$

Repeated channels count with multiplicity. Cyclic permutation gives
the other legs. Regard the coordinate functionals $b_{jk}$ and $c_{ki}$
as column vectors, writing $B_j$ and $C_i$ for their respective
$n$-dimensional spans as $k$ varies. The coefficient slice is

$$
 M_e=\sum_k b_{jk}c_{ki}^{\mathsf T}
     =\sum_{t\in S_e} U_{t,ij} V_tW_t^{\mathsf T}.
$$

Its rank is $n$. This proves $s_e\ge n$. The spaces
$V(e)=\operatorname{span}\{V_t:t\in S_e\}$ and $W(e)$ defined in the
same way contain $B_j$ and $C_i$. With $r_V,r_W$ their dimensions,
Sylvester's rank inequality applied to the two rectangular factors
with an invertible diagonal between them gives
$n\ge r_V+r_W-s_e$. Equivalently,

$$
 \dim(V(e)/B_j)+\dim(W(e)/C_i)\le\delta_e.                 \tag{1}
$$

One direct proof of the rank inequality is that the map with columns
$V_t$ has kernel of dimension $s_e-r_V$, so it can kill at most that
many dimensions of the image of the other factor.

Call $e$ **tight** if $s_e=n$. By (1), all its active channels have
$V_t\in B_j$ and $W_t\in C_i$, with both vectors nonzero since every
term is needed for rank $n$. Distinct tight entries cannot share a
channel. Their sectors on at least one side have zero intersection.
In fact $|S_e\cap S_f|\le\delta_e+\delta_f$ for all distinct entries.
If the $B$ sectors differ, the horizontal concatenation $[M_e\ M_f]$
has rank $2n$ and uses at most $|S_e\cup S_f|$ distinct column factors
$V_t$. If the $C$ sectors differ, transpose both slices first.
Consequently

$$
 \#\{\text{tight entries}\}\le\lfloor d/n\rfloor,\qquad
 \sum_t k_t=\sum_e s_e\ge n^3+\max(0,n^2-\lfloor d/n\rfloor).
$$

The least possible budget $n^3$ is attained by the $n^3$ schoolbook
products. At this budget every active first-leg channel has just one
first-leg coefficient and the other two factors form dual bases on
the indicated sectors, after absorbing its nonzero weight. If all
three legs reach their floors, removing unused terms leaves exactly
the schoolbook triples up to rescaling and reordering.

## A larger penalty in the compressed regime

For any nonempty set $F$ of entries write $D_F=\sum_{e\in F}\delta_e$.
For every $0<p\le 1$,

$$
 \frac49 |F|\ \le\ \frac59 p D_F+\frac{d}{np}.               \tag{2}
$$

In particular if $d\le 2n|F|/9$, take $p=9d/(2n|F|)$ to obtain

$$
 D_F\ \ge\ \frac{4n|F|^2}{45d}.                              \tag{3}
$$

For example, the number of entries having $\delta_e\le r$ is at most
$\max(9d/(2n),45dr/(4n))$. This follows by applying the threshold and
then (3) to that set. No symmetry of the coefficient table is required.

**Proof of (2).** Retain each row and each column independently with
probability $2/3$, giving a rectangle $I\times J$. Independently draw
a uniform permutation $\pi$ on the full index set. Sum the $M_e$ for
$e\in F$ inside the rectangle and on the graph of $\pi$. Project
the two sides onto $\bigoplus_{j\in J} B_j$ and
$\bigoplus_{i\in I} C_i$ by keeping those coordinates. All the
selected blocks survive and lie in disjoint sectors on both sides.
The expected rank of this matrix is $n|F|(4/9)/n=4|F|/9$.

Independently mark each entry in $F$ with probability $p$. For each
channel touching any marked entry outside the rectangle, assign it to
one such entry. A group assigned to $e=(i,j)$ has projected rank at
most $\delta_e$, even with arbitrary weights in the sum of products.
Indeed, at least one of $j\notin J$ or $i\notin I$ holds, so at least
one projection kills the entire corresponding exact sector $B_j$ or
$C_i$. The projected span on that side has dimension at most
$\delta_e$ by (1). Summing over groups, the expected rank charged this
way is at most $(5/9)pD_F$.

For one remaining channel let $k$ be the number of its incidences in
$F$. For a contribution it needs a permutation hit in those $k$
positions, with probability at most $k/n$ by a union bound. It must
also have no marked position outside the rectangle. These two necessary
events are independent because we ignore retention for the permutation
hit. If $z$ of the $k$ positions were marked, using $x$ rows and $y$
columns, the chance they all survive the rectangle equals
$(2/3)^{x+y}\le 1/(1+z)$. To see this, put $m=x+y$. Then
$z\le xy\le m^2/4$ and $(3/2)^m\ge 1+m^2/4$ by direct checks up to
$m=4$ and induction thereafter.

The mark count $Z$ is binomial with parameters $k,p$, so

$$
 \mathbb E\frac1{Z+1}
 =\frac{1-(1-p)^{k+1}}{(k+1)p}.
$$

The expected contribution of the channel to the rank bound is thus
at most $1/(np)$, also valid for $k=0$. Summing over $d$ channels and
using rank subadditivity proves (2).

**At the proposed crossing.** If $n=s^4$ with integer $s>1$ and
$d\le s^9$, the direct coefficient count on each leg exceeds $s^{12}$.
The mean width per channel exceeds $s^3$, so some channel has width at
least $s^3+1$ on that leg. Equation (3) further gives a mean excess
*per matrix entry* at least $4s^3/45$. The three wide channels need
not be the same. Neither the existence of the proposed decomposition
nor an optimality claim about the constant in (3) is assumed.

## Approximation in the same coordinates

Over the real or complex numbers let $\widetilde T$ be a $d$-term
approximation. The Frobenius error satisfies

$$
 \|T-\widetilde T\|_F^2
 =\sum_e\|M_e-\widetilde M_e\|_F^2
 \ge\sum_e(n-s_e)_+\ge n^3-\sum_t k_t.
$$

Indeed $M_e$ has $n$ unit singular values, and at most $s_e$ dimensions
can be captured by the column space of $\widetilde M_e$. This gives
budget at least $(1-\epsilon^2)n^3$ at relative coefficient error
$\epsilon$, sharp on the discrete grid obtained by deleting arbitrary
schoolbook terms.

A different tolerance restores strictness. Write
$\eta_e=\|M_e-\widetilde M_e\|_{2\to2}$. If every $\eta_e<1$, then
$s_e\ge n$ for every entry. If two distinct tight entries share a
channel, then $\eta_e^2+\eta_f^2\ge1$. For proof, a tight approximating
slice has rank $n$, so each of its active vectors belongs to its
corresponding column or transposed-column space. For any unit vector
in the exact column sector its distance to the approximate one is
at most $\eta_e$, by applying the two matrices to the same unit input.
This gap bound works in the reverse direction as well. For two equal
dimensional subspaces with orthonormal basis matrices $P,Q$, the
squared worst distance is $1-\sigma_{\min}(P^*Q)^2$ in either direction.
The same reasoning applies to transposes. A shared unit factor would
therefore have squared projections summing to at least
$2-\eta_e^2-\eta_f^2$ on two orthogonal sectors, proving the claim.

Thus $\max_e\eta_e<1/\sqrt2$ gives the same tight-entry count and
strict budget inequality. This threshold for disjoint tight supports
is sharp for this *per-entry* tolerance. In the schoolbook expansion
take two entries $(i,j),(i',j)$ with $i\ne i'$. For one common $k$
replace their two terms by

$$
 (a_{ij}+a_{i'j})\, b_{jk}\,(c_{ki}+c_{ki'})/2 .
$$

Each affected slice has operator error $1/\sqrt2$, uses $n$ products
and shares one of them. The other slices are exact. These tolerances
refer to one chosen leg. No approximate counterpart of (2) is used.

## What the incidence graph measures

The support is a bipartite graph from matrix entries to products.
Transposing a table reverses these incidences. It defines one direct
linear recording or reconstruction rule once the weights are supplied.
It also gives a checkable obstruction if the rule must read at most
$s^3$ raw coordinates per product at the proposed crossing. The graph
alone specifies no distances, causal order, intermediate memory, shared
linear computations or time steps. It cannot identify local physical
records or a Reynolds number. A shared linear circuit may realize a
dense coefficient table with far fewer direct wires.

The starting slice argument is classical. For comparison see
[the rational nonzero-slice theorem](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/lean/core/WholeAndCuts.lean#L837-L844),
[the zero-sum-free product bound and signed seven-term example](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/lean/mathlib/Unification/NineFourthsTime.lean#L204-L230),
[Jukna on cubic wire counts in finite-field depth-two circuits](https://web.vu.lt/mif/s.jukna/ftp/entropy-sub.pdf)
and [Kalorkoti on reuse of additions](https://doi.org/10.1137/S0097539793251761).
Here the extra conclusions concern equality, the additive excess and
coordinatewise stability for scalar-channel coefficient tables.
No historical priority claim is needed.

## Reproduction and proof scope

The companion Lean core file `ChannelIncidence.lean` develops the entry
bound, tight uniqueness, cubic and strict floors and the crossing
implication for one leg, with repeated channels counted. The stronger
quantitative, approximation and classification arguments above are
ordinary mathematical proofs. The companion standard-library script
`python3 -B checks/verify_channel_incidence.py` tests small examples exactly. In the seven-term
example each leg has widths summing to 12 and two tight entries.
Tensor powers have $d=7^\ell$, budget $12^\ell$ and $2^\ell$ tight
entries at side $2^\ell$. Finite checks are separate from the proofs.
