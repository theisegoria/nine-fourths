# Why cubic volume alone cannot set the cost of a matrix trace

Let n = s⁴. Consider graphs with Θ(n⁹ᐟ⁴) sites. Even if every ball
has volume comparable to its radius cubed, at fixed positive noise and
fixed explained fraction the time in the model below can be of order
n³ᐟ⁴, n or n². The lower bound first uses two-way communication across
separators. The constructions in the second part attain all three
orders. The cubic ball dimension here is an assumption on access.

## Result

Let $X,Y,Z$ be independent standard real Gaussian $n\times n$ matrices.
Take either the scalar target $\tau=\operatorname{tr}(XYZ)$ or the matrix
target $XY$ with squared Frobenius loss. In both cases the signal power
is $n^3$. Say that an estimator explains $\beta$ if its mean-square
error is at most $(1-\beta)n^3$, where $0<\beta\le1$.

Consider a finite graph of treewidth $w$. There is one initial copy per
entry. For matrix output, each entry has a designated sink. At most
$b$ initial entries and output slots together are assigned to each
vertex. Each vertex sends and receives at most $b$ scalar messages
**in total** per round along incident edges. The computation has $T$
rounds. Use fixed linear input traffic, local events with arbitrary
square-integrable responses to available linear probes, and fixed linear
output routing and addition. No event can feed a probe. An event may
have an unobserved gain $1+\xi$ with conditionally centered error given
all inputs. Conditional independence of errors and positivity of their
variance are unnecessary. An independent program seed is allowed if the
centering and resource limits still hold conditional on the seed.

Then

$$
 \boxed{\qquad \beta^2 n^2 \ \le\ 42\, b (T+1)(w+1). \qquad}
$$

The constant is conservative. The power of $\beta$ is attained by a
family of partial-product schedules below. No gate count, bit cost,
ambient embedding or classical multiplication schedule enters the lower
bound. It is a statement about the graph of communication and the
specified estimator. It makes no inference about physical spacetime.

## Reductions

Condition on the program seed. Jensen removes the gain errors as the
conditional mean estimator is exactly the response with all gains set
to one. The resulting bound on explained power averages over the seed.
For the matrix case adjoin an independent standard Gaussian $Z$ and
pair the matrix answer $W$ with $Z$ by $\operatorname{tr}(WZ)$. This
preserves the loss after averaging over $Z$. Treat $Z_{ji}$ as a dual
input at the sink of $W_{ij}$. The coefficient pairing a response with
$Z$ comes from reversing the **linear** output map. Each sent scalar in
the original schedule carries one scalar adjoint backwards, with
fan-out reversed by local addition. This is just transposition of the
linear part, with no need to send every output to one physical sink.
The $X,Y$ probes use the forward network. Each leg separately satisfies
the same communication bound in its own direction. Direct affine output
terms have zero trilinear projection.

The span of $X_{ij}Y_{kl}Z_{pq}$ is isometric in $L^2$ to the tensor
product of the three entry spaces. Orthogonal projection onto this span
discards all other terms without increasing error. If the three probe
spaces of a sensor are $A,B,C$, its projected tensor lies in
$A\otimes B\otimes C$. Indeed conditional expectation on the probes of
a linear form in one leg is its orthogonal projection. First enlarge
any mixed probes by exposing their three separate components, then
apply this identity on each leg using independence. The reverse scalar pairing above just supplies a
linear third leg to each matrix sensor. This proof still works with
independent isotropic rotation-invariant legs, for example independent
uniform spheres of radius $n$ in entry space.

Write $\mathcal T$ for the target tensor. For orthogonal projectors of
ranks $a,b,c$,

$$
  \|(P\otimes Q\otimes R)\mathcal T\|^2
  = \sum_{ijk,i'j'k'} P_{ij,i'j'}Q_{jk,j'k'}R_{ki,k'i'}
  \le \sqrt{abc}.
$$

Group each matrix's indices as $(ii'),(jj')$ and cyclically. The sum
is a trace of three realigned matrices, bounded by the product of
their Frobenius norms. This is also the maximally entangled triangle
case of [Renou et al., Theorem 2](https://arxiv.org/pdf/1901.08287#page=3).

## Geometric reduction

Put $d=b(T+1)(w+1)$. Take a tree decomposition of width $w$, duplicating
bags in small trees if necessary to make the degree at most three.
Assign each graph vertex to one containing bag. Sites and events always
use this assignment. Give the bag weight equal to its number of initial
entries, including dual entries in the matrix case. Total weight is
$3n^2$ and each weight is at most $d$.

Across one decomposition edge the assigned sites on opposite sides can
only communicate through vertices in its bag intersection. Indeed a
graph edge has some bag containing both endpoints. The endpoint
assigned to the other side belongs to both boundary bags by connectedness.
This puts at most $d$ crossing scalars on the cut for each leg, forward
or reverse. Consequently the restrictions to one side's coordinates of
all probes used on the other side span at most $d$ dimensions. This
follows by induction along the fixed linear transmissions, including
repeated crossings. Both directions of the cut matter.

Repeatedly contract any adjacent tree nodes of combined weight at most
$36d$ whose contraction preserves maximum degree three. In the resulting
tree of $B$ clusters every edge still represents a single original cut.
Each local weight is at most $36d$. If $B=1$ the conclusion follows
from $3n^2\le36d$. Otherwise $B\le n^2/(3d)$ by the following count.

* Delete from the count all edges joining two degree-three nodes.
  For each degree-three node with no such neighbor also discard one
  incident edge. At most the number of degree-three nodes have been
  discarded, since the subgraph induced by those nodes is a forest.
* The counted edges have maximum degree two and number at least $B/2$,
  since a nontrivial tree of maximum degree three has at most
  $(B-2)/2$ degree-three vertices. Every counted edge could be
  contracted by degree and so has endpoint weight sum greater than
  $36d$. The sum of these sums is at most $6n^2$, proving the count.

## Orthogonal bookkeeping

Root this tree at a leaf. Work one leg at a time. For a node $u$, let
$V_u$ be the coordinate space assigned to its whole rooted subtree and
$L_u$ that of just its cluster. Let $S_u\subset V_u$ be the span of
restrictions to $V_u$ of probes used outside the subtree, so
$\dim S_u\le d$ and $S_{\rm root}=0$. Let $I_u\subset V_u^\perp$ be the
span in the other direction, also of dimension at most $d$, zero at the
root. The space visible outside is nested in the following sense, for
children $v$ of $u$.

$$
 S_u \subset M_u=L_u\oplus\bigoplus_{v} S_v,\qquad
 D_u=M_u\ominus S_u .
$$

Restriction of any outside probe to a child belongs to the child's
outside-visible space. Thus $V_u$ is the orthogonal sum of $S_u$ and
all $D_t$ in the subtree, by induction. The whole leg splits into
orthogonal details $D_u$. In particular an event outside this subtree
has zero component on $D_u$. A single global projection off all
crossing probes would not suffice. Projecting the two coordinate axes
off their common sum already leaves coincident lines.

Let $H_u$ denote the sum of detail spaces on the path from the root
through $u$, and $H_u^-$ the same sum omitting $u$. If a probe is
used inside the subtree, its projection to $H_u$ belongs to

$$
 J_u=M_u\oplus P_{H_u}I_u,\qquad
 h_u:=\dim J_u \le \dim L_u+\deg(u)d .
$$

Here $P_{H_u}V_u=M_u$, because the proper descendant details are
discarded, and $S_u$ lies in $H_u^-$ by orthogonality to the subtree
details and to incomparable nodes. Since $M_u\subset H_u\cap V_u$,
the two summands in $J_u$ are orthogonal. The projected incoming
summand lies in $H_u^-$, so projecting further onto $H_u^-$ keeps the
probe in $J_u$. This uses the inbound rank bound on **all** such
probes at once, avoiding a factor for the depth of the tree.

Restore leg labels. A nonzero product of detail projections of a local
event can only involve nodes on the path to its location. Group these
projected tensors by their deepest node $u$. The resulting blocks
are orthogonal. The projector for $u$ is

$$
 \Pi_u = \bigotimes_{\ell=X,Y,Z} P_{H_{\ell,u}}
     - \bigotimes_{\ell=X,Y,Z} P_{H_{\ell,u}^-}.
$$

Indeed, it keeps the tuples of labels from the path to $u$ that use
$u$ at least once. This projector kills events outside the subtree.
For an event inside, **both** tensor products send its trilinear
component into $J_{X,u}\otimes J_{Y,u}\otimes J_{Z,u}$. Intersect this
product with the actual block to bound what can be recovered in it.
The larger products at different nodes need not be orthogonal. Only
their intersections with the specified blocks are used.

Within each block the most target power one can explain equals the
squared norm of the target projection onto the allowed subspace.
Apply the three-projector bound to the larger product independently
in each block. Write $g_u=\sum_\ell h_{\ell,u}$. Then

$$
 \beta n^3
 \le \sum_u\sqrt{h_{X,u}h_{Y,u}h_{Z,u}}
 \le \sum_u (g_u/3)^{3/2}
 \le \sqrt{15d}\,\frac{5n^2}{3}.
$$

Indeed $g_u\le 45d$ by the weight and degree limits, and
$\sum_u g_u\le 3n^2+6(B-1)d\le5n^2$. Squaring gives a constant
$125/3<42$, uniformly in any independent program seed.

## Sharp scaling and controls

Let $n=pm$. Split the three indices into $p$ groups of size $m$.
For outer row group $a$ and column group $c$ retain only inner group
$b=a+c\bmod p$. Every input block and, in the matrix case, every output block occurs
exactly once.
This captures $p^2m^3=n^2m$ orthogonal monomials. In each block use an
$m$ by $m$ torus. Initially site $(i,j)$ holds the two factors with
inner label $k=i+j\bmod m$ and its local $Z_{ji}$ or matrix sink.
Shift the first factor left and the second up after each sample.
After $m$ samples each site has seen every inner label once. This
is the cyclic-shift schedule of [Cannon](https://scholarworks.montana.edu/server/api/core/bitstreams/643669d9-055d-4345-a467-41ad612599c8/content) applied within each block.

The matrix case ends locally. For a scalar sum, first reduce rows
and then one column in each block, then connect one designated
site per block by a balanced binary reduction tree with new internal
sites. This costs $O(m+\log p)$ rounds and treewidth $O(m)$, as three
columns suffice per torus bag by keeping one wraparound column, and
the inter-block edges are bridges. Each site has constant capacity.
The noiseless estimate explains $\beta=m/n$. With independent centered
event errors of variance $v$, multiply the sum by $1/(1+v)$ to explain
$\beta=m/[n(1+v)]$. This attains the $\beta^2 n^2$ order for the matrix
and for the scalar when $m\gtrsim1+\log p$, with $v$ fixed.

Several restrictions are substantive.

* With only per-edge capacities and unrestricted operations at a
  high-degree hub, a star can gather one copy of each entry, send
  factors to one leaf per triple and reduce the answers in constant
  rounds. With unbounded initial replication even a binary reduction
  tree suffices for $O(\log n)$ rounds.
* Mere independence and identity covariance are insufficient. For
  symmetric independent signs, a weighted linear sum per leg with
  distinct binary place values identifies every coordinate. A balanced
  binary reduction tree and one arbitrary root sensor recover the
  scalar trace in $O(\log n)$ rounds with width one.
* Even a fixed bounded non-atomic distribution admits this failure.
  Take each entry as a variance-normalized independent copy of
  $\sum_{j\ge0}\epsilon_j3^{-4^j}$ with independent signs. Give entry
  $i$ the weight $3^{-2\cdot4^i}$. The digit locations $4^j+2\cdot4^i$
  are distinct because the positions of their two binary ones have
  opposite parity. The first differing ternary sign dominates the
  entire tail. Thus the single exact sum determines all entries.
  On the compact support the continuous injection has continuous inverse.
  Continuous scalar extensions across gaps exist by interpolation.
  This uses unlimited precision, with no numerical robustness implied.
* If arbitrary nonlinear routing is allowed, finitely many Gaussian
  entries can instead be packed recursively in a single exact real by
  interleaving binary expansions after a bijection to the unit interval.
  A consistent terminating convention handles dyadic numbers. This
  violates fixed linear routing. If the final decoder is allowed global
  nonlinear access to all responses for free, even the very first
  separator step no longer models the resources.

## Context

[Chazelle and Monier, §7.1, Theorem 11](https://www.cs.princeton.edu/~chazelle/pubs/ModelComputVLSI.pdf#page=11)
treat exact Boolean or integer products in a VLSI model.
[Scquizzato and Silvestri, §2, Theorem 1](https://arxiv.org/pdf/1307.1805#page=7)
give distributed communication bounds with semiring and work-distribution
hypotheses. [Alstrup et al., §2](https://arxiv.org/pdf/cs/0310065)
describe bounded-boundary clusters in tree data structures. The
contraction and orthogonal argument here is self-contained. These links
provide context, with no claim of priority or extension to arbitrary
distributed programs.

Run `python3 -B checks/verify_cubic_tree.py` with no dependencies. It
uses exact Gram–Schmidt directions and rational projected energies,
checks both incoming and outgoing constraints on small routing trees,
then checks the contraction count and cyclic schedules. The finite
instances exercise the argument and do not establish the asymptotic bound.

The standalone core module `lean/core/RecordSeparator.lean` proves
the final integer inequality for a list of blocks satisfying the local
and total bounds above. Its `width` specialization uses bag size
(treewidth plus one) and a slot budget (rounds plus initialization).
To interpret the recovered fraction $a/b$ one needs $b>0$.
This use of $b$ is separate from the per-vertex capacity above.
The orthogonal decomposition, routing model and schedules are
mathematical arguments outside Lean.

## Uniform cubic growth with adjustable bandwidth

Use the fixed linear traffic, additive sensor, fresh-gain model of
[the mesh schedule](CALIBRATED_MESH.md), with one initial copy of each
entry and designer-chosen positions. For variance $v>0$ and required
explained fraction $\beta\in(0,1)$ fixed, the following family attains
the communication and event bounds simultaneously, for both trace
and distributed matrix output. Growth alone leaves a wide gap.

## Geometry

Set $n=s^4$, $p=s^3$, $h=s^2$ for integers $s\ge2$. Use the ordinary
$p^3$ grid with coordinates $(i,k,j)$ and partition it into subcubes of
side $h$. Choose any $g\mid h$. For each cyclic axis order $(x,y,z)$
retain all $x$-edges inside subcubes, but across a subcube boundary
retain an $x$-edge only when $y=0\bmod g$. Call this a trunk line.
There are $h^2/g$ trunks per interface, in particular $s^3$
when $g=s$.

These graphs have maximum degree six, diameter between $3(p-1)$
and $6(p-1)$, and ball sizes comparable to $r^3$ for all sites and all
integer radii from 1 to the diameter, with absolute constants.
Indeed connect the origin to each subcube origin by a monotone path
along trunks and then move inside the subcube. The upper volume bound
follows from the grid. To move from any site to another at ordinary
grid distance $d$, change one coordinate at a time, first backing up its
transverse $y$ to a multiple of $g$ and restoring $y$ afterwards. This
costs at most $d+6(g-1)$. For $r\ge12(g-1)$ the ball therefore contains
a rectangular box with $\lfloor r/24\rfloor+1$ sites per side by
choosing the longer direction on each axis. For smaller radii use the
same box inside the starting subcube since $r/24<(h-1)/2$.

In fact the treewidth obeys

$$
    w+1\asymp p^2/g .
$$

Order the subcubes lexicographically and then sites inside each
lexicographically. Along each axis at most $p^2/g$ trunk edges cross
any prefix since each line is ordered. A nontrunk crossing lies inside
the current subcube and there are at most $h^2$ per axis. The previous
prefix's boundary vertices plus the next site form path-decomposition
bags. Thus $w+1\le3(p^2/g+h^2)+1$. Since $g\le h$, $h^2\le p^2/g$.

For the reverse inequality use the paths just described for every
ordered pair of sites, with the same order of axes. Each ordinary
straight segment of the unmodified path visits a specified site for
at most $p^4$ pairs. The two fixed transverse coordinates determine
two of the six endpoint coordinates. Moving segments to trunks
costs a factor of at most $g$. Each transverse detour at the start or
end of a segment visits a specified site for at most $gp^3$ pairs
because three coordinates are specified up to one choice among $g$.
Thus the total site congestion is at most $3g(p^4+2p^3)$. A centroid
bag in a tree decomposition, weighted by assigning each vertex to
one containing bag, separates into components of size at most $p^3/2$.
At least $p^6/2$ ordered pairs have to meet this bag, giving the bound
without any computational assumption.

## One common address convention

Write a site as $(Ih+i,Kh+k,Jh+j)$ with $0\le i,k,j<h$ in subcube
$(I,K,J)$. Write $[I,i,a]=(Ih+i)s+a$ with $0\le a<s$.
After block replication the desired entries are

| Family | Missing axis $x$ | Slot in that axis | Datum |
| --- | --- | --- | --- |
| $X$ | third | $j=as+b$ | $X_{[I,i,a],[K,k,b]}$ |
| $Y$ | first | $i=bs+c$ | $Y_{[K,k,b],[J,j,c]}$ |
| $Z$ | second | $k=cs+a$ | $Z_{[J,j,c],[I,i,a]}$ |
| $D$ | second | $k=cs+a$ | $D_{[I,i,a],[J,j,c]}$ |

Only one of $Z,D$ is needed. Each datum of a family has exactly one
address per subcube along its missing axis. Place the unique initial
copy, or designate the output sink, in the first such subcube.
No layout permutation is needed.

## A clocked transfer in both directions

Fix a missing axis and its cyclic $(x,y,z)$ order. Along a trunk indexed
by transverse coordinates $(gq,z)$, attach the disjoint $g$-site teeth
$(x,gq+r,z)$ with $0\le r<g$ to each trunk position. All tooth edges
are present since $g\mid h$. The rooted tree consists of one length-$p$
line and its teeth. Each root-to-site distance is $x+r$.

The $hg$ distinct data on this tree have labels $m=g u+r$ for
$0\le u<h$. Datum $m$ starts at $(u,gq+r,z)$ and belongs at
$(Bh+u,gq+r,z)$ in each subcube $0\le B<s$. With $L=p+g$,
deliver datum $m$ to the trunk root at clock $L+m$ by sending along
the unique path, at clock $L+m-d$ at a vertex of depth $d$. Immediately
broadcast down the tree. The same datum is present at depth $d$ at
clock $L+m+d$. Only designated addresses retain it. Distinct labels
never contend on a directed edge, and every site keeps at most one
stationary datum of the family and a bounded number of in-flight
values. A zero-length leg needs only local copying. All clocks are
nonnegative. Opposite directions can use two constant subslots.

For matrix outputs do exactly this with the source set and destination
set swapped. For label $m$ simultaneously gather from the $s$ designated
sites at times $L+m-d$, adding at merges, then send the total back
down to its unique first-subcube sink. All timing and capacity bounds
are unchanged. Inactive branches supply zero. Thus each transfer phase
takes at most $2L+hg+1$ clocks. Three phases suffice, with disjoint time
windows for different families.

## Local computation and risk

The intact side-$h$ subcube now has one side-$p$ matrix block per
required family, the exact starting layout of the dense mesh
schedule with local mesh side $h$ and inner block side $s$. For
$t=(as+b)s+c$ the three terms meet at local clock
$h-1+i+k+j+t$. In a line with transverse sum $d$ and position $x$,
start the partial sum toward zero with time at $x$ given by
$d+t+h-1-x$. Only the required slot adds its datum. Broadcast from zero
to increasing $x$ at times $d+t+h-1+x$. For the matrix task, skip $Z$,
sum each bilinear term along increasing $k$ at the event times, then
return the total along decreasing $k$, retaining and accumulating at
$k=cs+a$. All time windows cost $O(p+h)$ with one scalar per directed
edge per clock and constant registers. A trace needs only a final
scalar reduction along an origin-rooted spanning tree of height
at most $3(p-1)$.

Each index triple occurs once because its three indices determine the
subcube, the site and $t$. Thus there are $n^3$ elementary events
and their sum is the noiseless answer. With independent centered
multiplicative errors of variance $v$, $\rho$ repetitions and the
final factor $\rho/(\rho+v)$, relative mean-square error is
$v/(\rho+v)$ by independence and unit expected squared norm per
unscaled event. Take $\rho=\lceil v\beta/(1-\beta)\rceil$ and schedule
whole local passes sequentially, averaging their answers. Transfers
of the original input blocks need only happen once.

Consequently, with fixed $\beta,v$ the optimal time in this model is

$$
 T+1\asymp p+hg
       = n^{3/4}+n^{1/2}g .
$$

Here the positive-variance event floor presumes the fixed per-site
limits on probe ranks and events per slot in the mesh model.
The event floor is $\Omega(n^3/p^3)=\Omega(p)$ and the two-way
separator floor is $\Omega(n^2 g/p^2)=\Omega(hg)$. At $g=s$ this
achieves $T+1\asymp n^{3/4}$, $w+1\asymp n^{5/4}$, on $n^{9/4}$
sites. The ordinary grid ($g=1$) has extra bandwidth at this speed.
At $g=h$ the time becomes order $n$ with the same uniform cubic
growth. Constants do not claim optimal dependence on noise or accuracy.

## A still slower tree with the same growth

Use the $m=6$ instance of the treelike fractals of
[Lin, Wu and Zhang, §II, Fig. 1](https://arxiv.org/pdf/1009.2851#page=2).
Replace each edge by an eight-leaf star, taking its old endpoints as
two leaves. After $a$ steps there are $8^a+1$ vertices, degree at most
eight, and diameter $2^a$. The last fact follows by writing the next
tree as eight previous trees glued at one marked endpoint. The other
marked endpoints stay at the doubled distance.

For any $1\le r\le2^a$ choose $2^j\le r<2^{j+1}$. The cell formed by
$j$ replacements on an edge and containing the center fits inside the
ball and gives at least $8^j+1$ sites. For the upper bound use cells
of diameter $2^{\min(j+1,a)}\ge r$. These meet only at marked endpoints
whose mutual distance in a cell equals its diameter. Thus the ball
is covered by a containing cell and at most fourteen cells incident
to its two marked endpoints. Reaching an additional cell through
one of these uses the whole radius and adds no new vertex. This proves
the uniform cubic estimate up to the diameter.

Take $s=2^d$ and $a=3d$. Volume and diameter match the sparse example
up to constants but treewidth is one. The separator floor is now
$\Omega(n^2)$, and even this floor can be attained for both tasks.

For $s\ge8$, assign to each row $i$ a distinct cell from
a partition into cells of size $8^j+1$ with $j=\lceil\log_8 n\rceil$.
There are at least $n$ available cells since $8^j<8n$ and $p^3=n^2s$. In row cell
$i$, use $n$ sites indexed by $j'$ to hold $X_{ij'}$ and $Z_{j'i}$
or the corresponding output sink. Each site is in at most eight
cells. Place the $n^2$ entries of $Y$ injectively anywhere. Let
$\Delta=p$ be the global diameter and $t_k=3\Delta+8nk$.

* Gather $Y_{kj'}$ to a global root at $t_k+j'$ and immediately
  broadcast to all sites, by the depth clock above. The whole tree
  receives that row in $[t_k,t_k+n-1+\Delta]$.
* In each row cell gather its $X_{ik}$ to a cell root at $t_k-\Delta$
  and broadcast so every row site has it by $t_k$. The next local
  broadcast begins only after all current $Y$ events finish.
* Site $j'$ samples just when its corresponding $Y_{kj'}$ arrives.
  Each row accumulates its output locally, or reduce the scalar
  accumulators once at the end. Shared endpoints cost only a bounded
  increase in registers and subslots. Fresh repeats can use entire
  repeated passes.

This uses linear traffic, no nonlinear feedback, $O(1)$ registers
per site, and $O(n^2)$ time. The comparison separates routability
from volume growth within the model and imposes no spacetime law.

The companion Python checker tests all entry placements, all elementary
triples, noiseless trace and matrix sums, directed-edge capacity and
clocking on representative trunks in both directions, and the prefix
ordering at $s=2,3$. It exhausts all rooted ball counts at $s=2$ and
tree levels zero through three. These finite checks complement the
proof. The test does not simulate a full noisy processor or clock every
edge of the large tree schedule.
