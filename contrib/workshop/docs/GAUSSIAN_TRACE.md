# White-input matrix error and a finite correlation test

For the unrestricted linear encoders of the [resolved-side comparison](https://github.com/todd866/workshop/blob/2f917b8260668117bdc60fd16292e22e32623cbb/docs/RESOLVED_SIDE.md),
what changes if a decoded matrix product only has to be accurate in RMS?
The answer below reduces the exponent to an optimization over **finite** real
tensors. Its numerical value remains open here.

## Quantity and conclusion

Use the real coefficient inner product and Euclidean norm. Write
$$
 T=T_{I,K,J}=\sum_{i,k,j}e_{ik}\otimes e_{kj}\otimes e_{ji},
 \qquad Q(F)=\frac{\langle T,F\rangle^2}{\|F\|^2},\qquad Q(0)=0.
$$
Treat the three matrix spaces as **whole** tensor legs. Rank counts real
separated products, with arbitrary real linear maps on each leg free.
A matrix output is paired against a third independent input by trace.
For centered, identity-covariance inputs independent *between* legs, the
squared coefficient error equals the expected squared output error.
No Gaussian fourth moment enters this fact. There is no same-input
quadratic identification in it.

Define
$$
 E(r)=\sup_{\text{all finite rectangular sizes},\ {\rm rank}\,F\le r}Q(F),
 \qquad a=\sup_{r\ge2}\log_r E(r).
$$
Let $R_\epsilon(n)$ be the minimum rank with
$\|F-T_n\|\le\epsilon n^{3/2}$ for the square tensor. With $\omega$
the real exact separated exponent,

$$
  3/\omega\le a\le 3/2,\qquad
  \boxed{\displaystyle \lim_{n\to\infty}\frac{\log R_\epsilon(n)}{\log n}
              =3/a\quad(0<\epsilon<1).}                         \tag{1}
$$

**Consequences for the vertex.** The two restrictions in
[Whole.record_finite_bounds](https://github.com/todd866/workshop/blob/2f917b8260668117bdc60fd16292e22e32623cbb/lean/mathlib/Whole/RecordMatch.lean#L385-L413)
sandwich the resolved real symmetric vertex of cutoff $K$ between
diagonal products of at least
[$K^3/8$](https://github.com/todd866/workshop/blob/2f917b8260668117bdc60fd16292e22e32623cbb/lean/mathlib/Whole/RecordRank.lean#L12-L30)
and $6(3K+1)^3$ channels for $K\ge2$. Composition in each direction
gives largest side $K^{a+o(1)}$ at any fixed relative decoded RMS
tolerance in (1). Under the **additional** choice
$K=\mathrm{Re}^{3/4+o(1)}$ the side exponent is $\mu=3a/4$.
Taking the external
[separatedOmega_real](https://github.com/todd866/workshop/blob/2f917b8260668117bdc60fd16292e22e32623cbb/lean/mathlib/Unification/OmegaNetworks/Closed.lean#L31-L40)
as input gives $1\le\mu\le9/8$. Strict improvement over one is
equivalent to a single finite **rational** list of $r$ products with

$$
                \langle T,F\rangle^6> r^4\|F\|^6.              \tag{2}
$$

Indeed this says $Q(F)>r^{4/3}$. Strictness lets us perturb the factors
to rational entries. Failure of a finite search cannot prove equality.
An exact border-rank statement using closure at each fixed size
([source, geometric border bound](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/consequences.tex))
alone gives no uniform relative radius as the size grows. We do not
reprove the external exponent or infer fluid dynamics from these maps.

## Prior quantities and the easy direction

For output slice $z=(j,i)$, independently rescale $F_z$ by
$\langle T_z,F_z\rangle/\|F_z\|^2$, taking zero on zero slices.
This is a single linear map on the third leg. Cauchy–Schwarz and this
choice show the supremum equals the supremum of
$\sum_z\langle T_z,F_z\rangle^2/\|F_z\|^2$, omitting zero slices.
This is squared **efficacy** in
[Alman and Zhang, Definition 3.1](https://arxiv.org/pdf/2311.01630#page=14)
after transposing indices and zero padding. Their light bulb algorithm
has a different target. Here the step requiring proof is turning
correlation at arbitrary shape into a small relative error at a common
square size.

If the three leg supports have dimensions $d_X,d_Y,d_Z$, project $T$
onto their product. Its squared projected norm is the trace of the
product of three reshaped projectors, grouping together the two
copies of each index in the bra and ket. For example the first array
has row $(i,i')$, column $(k,k')$, entry $P_X[ik,i'k']$.
Taking the cyclic product and applying Frobenius Cauchy–Schwarz gives
$Q(F)\le\sqrt{d_Xd_Yd_Z}$. Hence $E(1)=1$ and $E(r)\le r^{3/2}$.
Exact algorithms imply $a\ge3/\omega$. Monotonicity and tensor
products give $E(rs)\ge E(r)E(s)$. Comparing every large integer to
successive powers of any fixed rank proves $E(r)=r^{a+o(1)}$.
Projection on the line through $F$ gives
$Q(F)\ge(1-\epsilon^2)n^3$ for a feasible approximation. This proves
the lower bound in (1).

## Three paired random maps

Write a tensor in six coordinates with matching pairs $(i,i'),(k,k'),(j,j')$
and whole legs $(i,k),(k',j),(j',i')$. For a subset $S$ of the three pairs
let $C_S$ identify and sum both occurrences of each pair in $S$.
Thus $C_{\rm all}F=t=\langle T,F\rangle$. For each pair choose an
independent $b$-by-old-size matrix of independent random signs and
apply the **same** matrix to both occurrences. The resulting $Y$
has rank at most that of $F$. Then

$$
 \mathbb E Y=tT_b,\qquad
 \frac{\mathbb E\|Y-tT_b\|^2}{b^3}
 \le\sum_{S\subsetneq\{i,k,j\}}(b+1)^{3-|S|}\|C_S F\|^2.        \tag{3}
$$

For one pair the map is $Z\mapsto HZH^\top$ with mean
${\rm tr}(Z) I_b$. The centered second moment is
$b^2\|Z\|^2+b\langle Z,Z^\top\rangle-2b\sum_x Z_{xx}^2$:
off-diagonal output positions use independent rows, while a diagonal
position sees only off-diagonal input terms after centering. This
also holds slice by slice. Expand the three maps as mean plus centered.
Different centered sets are orthogonal in expectation by conditioning
on one different axis. Each mean inserts an identity of squared norm
$b$. Applying the one-pair bound successively gives (3).

Independent signs at the two ends would give zero mean. Even paired
signs need balance. For $T_{m,1,1}$ two pairs produce rank-one sign
outer products with squared norm $b^2$ each. Jensen on the first
pair gives relative variance at least $b^2-1$ regardless of $m$.

**Dual bound.** For a singleton $S$ let $D$ be the whole opposite leg.
For a doubleton take one occurrence of the one remaining index as $D$.
For either choice, with the indicated flattening,
$$
 \|C_S F\|^2\le E(r)\,\|F_{D\,|\,{\rm rest}}\|_{\rm op}^2.    \tag{4}
$$
Indeed, a unit Frobenius dual tensor on the remaining occurrences is
a matrix from $D$ to its matched coordinates. Applying it on $D$
and pairing against $T$ gives precisely the dual pairing, up to the
choice of transpose. Its application has norm at most the displayed
operator norm. It acts within one whole leg and preserves the rank bound.
Take the supremum. In particular the coarser bound $E(r)\|F\|^2$
holds for every nonempty $S$, including all three.

## Balancing without a size assumption

Put $E=E(r), B=16r^2$. Start with a unit tensor of rank at most $r$
and $t^2\ge E/2$. Apply (3) at $b=B$ and set $W=Y/B^3$. Then
$\mathbb E\langle T_B,W\rangle=t$ and
$$
 \mathbb E\|W\|^2\le
 \frac{(B+1)^3+3E(B+1)^2+3E(B+1)+E}{B^3}\le4.
$$
Cauchy–Schwarz yields a nonzero realization with $Q(W)\ge E/8$.
Normalize it. Everything now fits in polynomial dimension.

* On each whole leg take the Gram matrix of its flattening and order
  its positive eigenvalues decreasingly. Split their **ordinal indices**
  starting at one into bins $[d,2d)$ for dyadic $d$. There are at most
  $L=1+\lfloor\log_2 B\rfloor$ bins per leg since each rank is at most $r$.
  Some triple of orthogonal projections preserves at least $L^{-3}$ of
  the absolute overlap by the triangle inequality. Each resulting
  leg dimension is at most its $d$ and its squared operator norm at most
  $1/d$ by unit total trace.
* For each pair sum its two one-occurrence Gram matrices after the
  preceding step. Use the **same** eigenbasis at both ends. Trace is
  at most two. Bin by ordinal index again, now including zeros. Only
  matched bins contribute to the overlap, since the pairing is an
  identity matrix. Choose three matched bins retaining a further
  $L^{-3}$ of the absolute overlap. Each occurrence now has dimension
  at most its bin start $h$ and squared operator norm at most $2/h$.
  These projections only contract the earlier whole-leg maps. One may
  rotate each pair together to use coordinate bases on the bins.

For the unnormalized result $U$, let $s=\langle T,U\rangle^2$.
Then $\|U\|\le1$ and
$$
 s\ge E/P,\quad P=8L^{12},\quad
 d_Xd_Yd_Z\ge s^2,\quad h_i h_k h_j\ge s .
$$
The last two inequalities follow from the projector bound and the
norm of the restricted target, respectively.

Take the tensor product of three copies cyclically permuting the
three vertices, denoting the result by $V$. The whole legs rotate
as well. It has rank at most $r^3$, norm at most one and squared
overlap $s^3$. By multiplication of contractions and (4), each
singleton contraction has squared norm at most $E^3/s^2$ and each
doubleton at most $8E^3/s$. This uses (4) **before** taking products.
Apply (3) to $V$ at side $b$ and divide by its signed overlap.
With $x=(b+1)/s$ the expected relative squared error is at most
$$
 x^3+(3x^2+24x)(E/s)^3.
$$
For $b+1\le\epsilon^2 E/(28P^4)$ this is at most $\epsilon^2$ since
$1\le E/s\le P$. Thus some deterministic product list works.
For any $0<\delta<a$ one may take $r=\lceil n^{1/(a-\delta)}\rceil$
and $b=n$ for all large $n$. Let $\delta$ decrease to zero. This
proves (1) without assuming an optimizer exists.

## Two error regimes

For explained fraction $0<\beta=1-\epsilon^2\le1-c$ with fixed $c>0$,
write $d=\max(1,n\beta^{1/3})$. The rank is at least $d^{3/a}$
and at most $d^{3/a+o(1)}$ as $d\to\infty$, bounded for bounded $d$.
For $\beta\le1/2$ approximate just a principal block of side
$\lceil n(2\beta)^{1/3}\rceil$ to squared error $1/2$ there.
For larger $\beta$ use fixed accuracy on the full tensor.

For $0<\epsilon\le1/2$ an upper bound is
$\min(n^{\omega+o(1)},\epsilon^{-2} n^{3/a+o(1)})$.
Start with fixed RMS error $1/2$ and rescale to overlap $n^3$, hence
bounded relative norm. A uniform matched signed permutation on each
pair takes expectation to $T_n$. This is the symmetrization behind
[Malik and Becker, Definition 2 and Proposition 3](https://arxiv.org/pdf/1905.07439#page=5).
Average $O(\epsilon^{-2})$ independent copies. This proves (1)'s
exponent for subpolynomially shrinking $\epsilon$ as well.

## An exact repair for shared copies

The next lemma allows a three-dimensional array of replicas to
share axis tables. For a side-$b$ rank-$r$ approximation with relative
error $\delta\le1/8$, there is a rank at most
$$
             (1+3m)r+7b^2,\qquad m=\lceil\log_2(8b^2)\rceil
$$
approximation with relative error at most $3\delta$ and
$C_i(U-T_b)=0$ for **each** pair (here $i$ ranges over the three
pair names).

Write $F=T_b+H$. Let $P_i$ contract its pair and reinsert $I_b/b$.
These are commuting orthogonal projections. Write
$P=1-\prod_i(1-P_i)$. Split $P$ into its three orthogonal parts
$P_i,(1-P_i)P_k,(1-P_i)(1-P_k)P_j$ in a fixed order.
Each part $W_i$ of a residual is an identity on that pair, hence
$W_i=A_i T_b$ for a matrix on the opposite whole leg, with
$\|W_i\|^2=b\|A_i\|^2$. For random matched signed permutations $g$,
the expected Gram matrix of $gH$ on that leg is
$\|H\|^2 I/b^2$ by signs and permutation symmetry. Thus
$\mathbb E\|A_i gH\|^2\le\delta^2\|W_i\|^2$.

Start with $U_0=F$ and residual $R_t=U_t-T_b$. Subtract from $U_t$
one $A_i g_i F$ per part of $PR_t$, choosing the three realizations
by the preceding bound. Since $g_i T_b=T_b$,
$$
 \|R_{t+1}-(1-P)R_t\|\le\sqrt3\,\delta\|PR_t\|\le\tfrac14\|PR_t\|.
$$
Hence $\|PR_m\|\le4^{-m}\|H\|$ and $\|R_m\|\le(4/3)\|H\|$.
Finally let $J_i$ contract and reinsert $e_1 e_1^\top$ and put
$D=\prod_i(1-J_i)$. Set $U=U_m+(D-1)R_m$. The new residual
$DR_m$ has all three contractions zero. The change has norm at most
$((1+\sqrt b)^3+1)4^{-m}\|H\|\le\|H\|$, since $D-1$ annihilates
the kernel of $P$ and $\|J_i\|_{\rm op}=\sqrt b$. Each of the seven
nonempty terms pins two incident whole legs to spaces of dimension
at most $b$ each, so expansion in their bases costs at most $b^2$.
This proves both estimates.

Now draw $h$ independent matched signed permutations **per pair**,
independently across pairs. Use all $h^3$ triples. For any two distinct
triples, integrate out a draw unique to one of them. Its mean on that
residual is $P_i(U-T_b)=0$. Thus mean squared residual of the average
is exactly $h^{-3}$ times the original. A scalar overlap correction
alone fails: the residual ${\rm diag}(1,-1)\otimes I_2\otimes I_2$
in paired coordinates has zero overlap but only $h^{-1}$ reduction.

[Exact checks](../checks/verify_gaussian_trace.py) enumerate 4,096
compressions, independently reconstruct their variance, check the
dual contractions and cyclic product, and execute a rational repair
with a negative control. These finite tests do not decide (2).
See [persistent site gains](PERSISTENT_GAIN.md) for the application.
