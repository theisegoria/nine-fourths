# How long can a gain persist before storage and time change?

This closes the exponent gap for the schedules in
[Calibrated mesh](CALIBRATED_MESH.md) in terms of the **same**
finite correlation exponent $a$ as [white-input approximation](GAUSSIAN_TRACE.md).
The exponent is conditional on that optimization, with $1\le a\le3/2$.
No identification of a laboratory gain, a physical clock or a spacetime
dimension is implied.

## Fixed model

Use independent standard Gaussian matrices of side $n$. Target either
$\operatorname{tr}(XYZ)$ at one sink or $XY$ at distributed sinks.
The full squared norm in expectation is $N=n^3$. Require squared loss
at most $(1-\beta)N$ with $0<\beta<1$. One initial copy of each
entry, bounded live data and arithmetic, scalar messages between
nearest neighbors and bounded events per round on a three-dimensional
mesh. Fixed programs are free. Each event is an arbitrary square
integrable function of at most $D=O(1)$ linear probes per input.
All input processing and output decoding outside events are linear,
with affine terms allowed. No event feeds another. The layout and
fixed schedule can be chosen by the designer.

An event is multiplied by an unknown gain $1+\xi$. A site shares one
gain for exactly $G=n^{\gamma+o(1)}$ active events or exactly $G$
clock slots with known phase. The active-event counter starts fresh
or at a known phase. Zero events may be issued. Different batches,
including those at different sites, are independent of each other and
of inputs, with centered errors of fixed variance $v>0$. Permanent
means one gain per site and $\gamma=\infty$. Sending, receiving and
arithmetic can be staggered by fixed constants, using a single
pipelined logical event per slot. In the clock model take slots on
that clock. Time $L$ includes initialization.

## Result

For $\beta$ bounded below and $1-\beta=n^{-\lambda+o(1)}$ with
$\lambda\ge0$, the minimum time is $n^{t+o(1)}$. At that speed the
minimum number of sites has exponent $3t$. For both tasks,
$$
 g=\min(t,\gamma),\qquad 4t-g+\min(ag,3)=3+\lambda.             \tag{1}
$$
The left side is continuous and strictly increasing in $t$.
For fixed accuracy,
$$
 t=\max\{(3-\gamma(a-1))/4,\ 3/(3+a)\}.
$$
Interpret permanent separately as $3/(3+a)$. Thus the decoded side
exponent of [white-input approximation](GAUSSIAN_TRACE.md), under the
specified cutoff, also obeys
$\mu=\tfrac94(t_{\rm permanent}^{-1}-1)$ at fixed accuracy.
This is an algebraic relation between two operational definitions
sharing the same $a$.

For general $\lambda$ permanent gives
$\max\{(3+\lambda)/(3+a),\lambda/3\}$. A reset process can even be
**slower** than fresh gains at high accuracy. Substituting the fresh
time $(3+\lambda)/4$ into (1) shows this happens in exponent precisely
when $\lambda>9$ and $\gamma>3$. The number of independent gains
then matters even for complete exact computations.

## Lower bound with distributed outputs

Project onto degree one in each independent input. For the matrix
case first pair the output with an independent standard Gaussian $Z$
by trace. This preserves the norm and makes each output direction
one linear form on the last leg. Conditional expectation for Gaussian
linear probes shows that the projected tensor for an event lies in
the product of their spans. Its separated rank is at most $D^2$
by expanding in two bases. Orthogonality only decreases signal and
gain-error losses under projection.

For a group of requested outputs, let $B_j$ be each projected batch
contribution, including the fixed decoder, with $m_j$ relevant events.
Write $F=\sum B_j$, target $T$ for the group, $\ell=\|T\|^2$ and
$z=\langle T,F\rangle$. Write $s$ for squared target norm accessible
on this group's input coordinates. By input projection and the
correlation bound applied after zero extension to all entries,
$$
 z^2\le s\|F\|^2,\qquad
 z^2\le H\sum_j\|B_j\|^2,\qquad
 H=\sum_j\min\{(D^2m_j)^a,N\}.
$$
For the second inequality pair each batch with the full target, then
use weighted Cauchy–Schwarz. The positive part $w$ of improvement
over predicting zero is at most the maximum of
$2z-z^2/s-vz^2/H$. Thus
$$
 w\le \frac{sH}{H+vs},
 \qquad v w \le H(1-w/\ell),                               \tag{2}
$$
with zero cases by continuity. A single site contributes at most
$$
 U=C(1+L/G)\min\{\min(G,L)^a,N\},
$$
where for permanent gains use $C\min(L^a,N)$. This counts **distinct**
available batches, including partial batches at the ends. A maximum
length alone would not justify the saturated bound.

A scalar cone contains $O(L^3)$ sites. Thus $H_*=C'L^3 U$ must
be at least $vN\beta/(1-\beta)$. For matrix sinks partition space
into side-$L$ cubes. In a cube take $c$ sinks and count $u,u'$
entries of the two inputs in its enlargement by the propagation
distance. Now $\ell=nc$ and $s$ counts accessible triples
$(i,k,j)$, so $s\le\sqrt{u u' c}$ by the trace inequality on three
indicator matrices. The available batch budget is at most $H_*$.
Using $w\le s$ twice with (2) gives
$$
 \frac{w}{(1-w/\ell)^{1/3}}\le (H_*/v)^{1/3}(u u' c)^{1/3}.
$$
Sum over nonempty cubes. Jensen with weights $\ell/N$ uses convex
increasing $x/(1-x)^{1/3}$. Hölder and bounded overlap (at most 27
for unit propagation) bound the right by $O((H_*/v)^{1/3} n^2)$.
Hence $H_*\gtrsim vN\beta^3/(1-\beta)$. A single grouping of all
outputs also gives $V U\ge vN\beta/(1-\beta)$ for $V$ total sites.
Comparing exponents proves (1)'s lower bounds, including the volume
at the optimal speed. A subpower fluctuation in $L$ can equivalently
be handled by taking subsequences of $\log_n L$.

## Upper bound with shared tables

Here are the allocation and scheduling details. Put
$$
 w=\min(ag/3,1),\quad d=\min((t-g)/3,1-w),\quad
 e=t-g-3d,\qquad f=t-1+d+w .
$$
The letter $w$ now denotes a side exponent. We have $e,f\ge0$,
$3f+e=\lambda$ and $2(d+w)\le t$. Indeed if $d=(t-g)/3$ then
$3f=\lambda$, otherwise $f=t$. Also $2w\le g$ and $g\le t$.

Fix arbitrarily small slack $\zeta>0$. With integer rounding use
$w'=\max(0,w-\zeta)$, fine side $b=\lfloor n^{w'}\rfloor$,
$l=\lfloor n^d\rfloor$ fine blocks per coarse axis, $R=\lceil n^e\rceil$
serial repetitions, $h=\lceil n^{f+\zeta}\rceil$ spatial offsets
per axis, coarse side $B=lb$, and $p=\lceil n/B\rceil$. Pad inputs
to $pB\le 2n$. The physical cube side $P=ph$ has exponent
$t+\zeta+w-w'\le t+2\zeta$. In particular $B^2\le P$ for large $n$.

1. Use sites $((I,u),(K,v'),(J,z'))$ with $p$ coarse positions
   and $h$ consecutive offsets within each. Store each coarse $X$
   block **once** along the length-$P$ line in $(J,z')$ at fixed
   first offsets in its two other axes, one entry per position.
   Broadcast along the two offset axes successively. Repeat cyclically
   for $Y,Z$, omitting $Z$ for the matrix task. This costs $O(P)$
   with bounded live data. For matrix output the corresponding line
   reduction and two offset reductions run in reverse.
2. For $b>1$ take a fixed-accuracy side-$b$ approximation with
   initial relative error at most $1/8$. Apply the
   [exact repair](GAUSSIAN_TRACE.md#an-exact-repair-for-shared-copies).
   Its rank $r=b^{3/a+o(1)}=o(n^g)$ since $3/a\ge2$ and the slack
   is strict. For $b=1$ take the one exact term. For each fine triple
   and serial repetition use a matched signed permutation table
   indexed by the offset of **each** axis. Tables depend only on
   that axis's index, its offset and the common job (fine triple and
   repetition). Use independent draws for distinct axes, offsets and
   repetitions. Crucially an $X$ row needs no third-axis data, and
   the matrix output row needs no inner-axis data.
3. There are $l^3 R$ jobs per site. Use the
   [skewed line schedule](CALIBRATED_MESH.md#one-schedule-for-both-targets)
   over length $P$. With flattened site indices $i,k,j$ the three
   forms for slot $s$ meet at time $P-1+i+k+j+s$. The matrix task
   reduces over $k$ before applying the common output table, then
   broadcasts and accumulates at designated entry positions.
   Each direction carries bounded traffic and fixed tables require
   no queue of live results.
4. Keep one complete job under a single gain. For absolute clocks
   send two adjacent length-$r$ copies when $2r\le G$. At most one
   copy can be cut internally. Choose an intact one locally and issue
   zero on the other. Use the same decoder on both, allowing mixed
   phases even along a reduction line. Separate starts by $2G$ to
   keep used batches distinct. For active counters, pad with active
   zeros between jobs and use the same two-copy rule if necessary.
   A single term always fits. Permanent or $g=t$ has one job per
   site. Total time including traffic is
   $O(P+r+(l^3R-1)G)$ with the last term omitted for one job.
   If there is more than one job, $g=\gamma$ and $3d+e=t-g$.
   Thus no waiting of order $G$ is charged to a lone job even for
   arbitrarily long persistence.

Average the $h^3R$ copies. The repair makes residuals pairwise
orthogonal in expectation over tables even when two axes are shared.
The same bound holds for the centered gains by independence, since
the average squared norm of a complete job is bounded by a constant
times target energy. Different fine triples have disjoint coefficient
supports. The relative squared loss on the padded problem is
$O((1+v)/(h^3R))$. Restricting to original coordinates only deletes
coefficients and costs at most a factor eight in relative error.
Some fixed tables attain this average or better. The slack gives
$h^3R\ge n^{\lambda+3\zeta}$. Letting $\zeta$ tend to zero by a
diagonal sequence proves the asserted time and volume exponents.

## Low explained fraction

For $\beta=n^{-x+o(1)}\le1-c$ put
$y=\max(0,1-x/3)$ for trace and $y=\max(0,1-x)$ for matrix.
The respective optimal time exponent and site exponents at that speed
are
$$
 t_y=\max\{(3y-\gamma(a-1))/4,\ 3y/(3+a)\},
 \qquad
 \begin{cases}
 \max(2,3t_y)&\text{trace},\\
 2(1-y)+3t_y&\text{matrix}.
 \end{cases}
$$
Use the second term for permanent. For $x=0$ this includes the
fixed-accuracy case and subpower decay. For the lower bounds use
(2), the cube bounds and the one-copy input count. The per-site
exponent is $t_y+(a-1)\min(t_y,\gamma)$, since saturation is absent.
For the matrix with $x\le1$ the global bound then gives
$3-x-(3y-3t_y)=2(1-y)+3t_y$. For $x>1$ input storage already suffices
as a lower bound.

For $\beta\le 1/8$ keep a principal side
$\lceil n(2\beta)^{1/3}\rceil$ for trace. For matrix use
$q=\min(n,\lfloor1/(4\beta)\rfloor)$ nearly equal classes per axis
and retain $K=I+J\bmod q$. Each coarse input and output pair occurs
once. The energy fraction is at least $\lfloor n/q\rfloor/n\ge
1/(2q)\ge2\beta$. Run $q^2$ disjoint cubes in parallel, zero-padding
smaller classes to $\lceil n/q\rceil$. A squared relative error
of $1/16$ on every padded cube suffices because padding costs at
most eight. The omitted terms are orthogonal to all kept coordinates.
The same allocation proof uses $3y$ on the right of (1), $w\le y$,
$d\le y-w$ and $f=t_y-y+d+w$, or rescales the side exponent by $y$.
For subpower sized problems classical evaluation and a bounded number
of spatial replicas suffice. Larger $\beta$ uses the full problem.

[Reproduction](../checks/verify_persistent_gain.py) tests clock phases,
a mixed-phase matrix reduction against direct evaluation, a perturbed
Strassen list, exponent identities and disjoint coarse partitions.
Known resets matter. Nothing here gives the same upper bound for an
unknown, adversarial reset process.
