# A nearest-neighbor schedule for noisy traces and matrix products

This note gives a sharp mesh schedule for fresh independent errors,
a lower bound that also covers scattered matrix-output sinks, and
a faster schedule when one gain persists at each site. The power 3/4
for classical three-dimensional multiplication already appears in
[Stout, Algorithm A and Theorem 1](https://arxiv.org/pdf/2412.14441#page=5).
The distinction here is between statistical error models, including
signed fast algorithms and partial recovery in mean square.

## Assumptions and targets

Inputs X,Y and, for the trace, Z are independent real n by n matrices
with independent standard Gaussian entries. We estimate either

    τ = tr(XYZ) ,                      or       D = XY .

In the second case use squared Frobenius loss. Both targets have
expected squared norm N=n³. A desired explained fraction β means
expected squared loss at most (1−β)N, with 0<β<1. This permits shrinkage.

Use a finite three-dimensional integer mesh with O(1) real registers,
arithmetic operations, nearest-neighbor messages and local events per
site per round. There is initially one copy per matrix entry. A scalar
trace has one sink. A matrix has one designated sink per entry with
bounded occupancy. Requiring a single bounded-bandwidth port to deliver
n² separate scalars would itself cost order n² rounds. Sensors and
traffic have a fixed input-independent schedule. Each event produces
an arbitrary square-integrable scalar function of O(1) linear forms
per input, multiplied by an unobserved random gain. Linear maps on
the inputs, and linear combinations and routing of the sensor outputs,
are exact. Only the sensor events introduce nonlinear dependence on
the data. The decoder is a fixed linear map. An input-affine skip
has zero correlation with either target and can be projected away
in the lower bound (equivalently, retain just the appropriate Gaussian
multilinear component of every response). A sensor cannot feed another sensor. Coefficients may depend
on problem size, location and clock. Local data storage excludes the
fixed program. We charge transmissions of scalar values, with exact
real arithmetic and no bit-cost claim.

For the fresh model the gains are 1+ξ, centered around one, with errors
independent of the inputs and each other and variance v>0. The lower
bounds also hold for conditional mean zero errors with conditional
covariance at least v times the identity given the inputs. No Gaussian
assumption on the errors is needed. For fixed v the optimal time,
including one initialization slot, is

| Task | Optimal rounds plus one |
| --- | --- |
| Scalar trace, one sink | Θ(1 + [v n³ β/(1−β)]^(1/4)) |
| Full matrix, distributed sinks | Θ(1 + [v n³ β³/(1−β)]^(1/4)) |

For fixed v these bounds are uniform in n and β. A refinement below
covers very large v. Input and output layout for the upper bounds may be chosen by the designer.
For fixed v,β both tasks take Θ(n^(3/4)) rounds and can use
Θ(n^(9/4)) sites. Volume of that order is necessary **at this speed**.
The model does not demand n³ individual classical products in advance.
The volume bound is a time–space tradeoff. For example, order n²
sites suffice at time O(n) at fixed accuracy. Use the same elementary
scheme in the volume-limited variant below.

The first construction below uses exactly one elementary event
per intended index triple, with no padding when n=s⁴. Each event
couples X_{ik}Y_{kj}Z_{ji} for the scalar target, or X_{ik}Y_{kj}
for the matrix target. Computing a trilinear event uses bounded local
arithmetic, with the one random gain applied to the whole event.
Noise on additions, scalar multiplication by known constants, register
storage and transmission would change this model.

## One schedule for both targets

Suppose n=p b. Assign one site (i,k,j)∈{0,…,p−1}³ to each triple
of coarse blocks. Fix any exact separated trace identity on side b,

    tr(A B C) = Σ_{t=0}^{r−1} l_t(A) m_t(B) h_t(C) .

Its matrix identity is A B = Σ_t l_t(A) m_t(B) W_t with
h_t(C)=tr(W_t C). Assume b²≤p. The endpoint uses r=O(p). For the classical scheme
r=b³, take t=(a,d,e) with l=A_{ad}, m=B_{de}, h=C_{ea}. The fast
variant below uses a different identity. The following routing works
for arbitrary fixed coefficient tables.

**Initial placement.** Each X block X_{ik} has b² entries stored
once on the line varying j, in positions 0 through b²−1. Similarly
store Y_{kj} on its i line and Z_{ji} on its k line. These are
distinct lines within each family. Each site holds at most one
entry of each family. An alternative bounded-density initial layout
in the same cube can be converted in O(p) rounds by mesh permutation
routing, but the displayed placement suffices.

**Form linear combinations on each line.** Number positions by
x=0,…,p−1. For the line of X_{ik} set d=i+k. For each t start a
partial sum at x=p−1 at time d+t. Add the coefficient of the entry
held there times that entry, then send to x−1. At x add its fixed
contribution at time

    d+t+p−1−x .

Empty positions add zero. At x=0, after the last addition, broadcast
the completed value back along the same line toward x=p−1. This
time it is copied to each local event stream. At x=j it is available
at time

    p−1+i+k+j+t .

For the Y and Z lines use respectively d=k+j and d=j+i. The three
completed values for term t therefore meet at the same site and time.
The two directions along an edge carry at most one scalar each per
time slot. No queue of r terms is stored. If a model separates
arithmetic, receiving and sending, implement each displayed time slot
in a fixed number of physical rounds.

**Trace answer.** At that time issue one noisy trilinear event. Sum
its value into a local accumulator. After all events, reduce over
the whole cube by parallel sums down first-coordinate lines, then
the second and third axes. At most 3(p−1) further slots suffice.
This produces a scalar at one sink, with any specified global
shrinkage applied linearly.

**Matrix answer.** Skip Z. At the event time issue one noisy
bilinear event. For fixed i,j,t add the values across k while moving
in the positive k direction. The partial sum from k−1 for this
t arrives precisely when the next local value is computed, because
the event time increases by one with k. At k=p−1 the total is
available at time 2(p−1)+i+j+t. Broadcast it back down the line.
Assign each of the b² entries of the output block one distinct k
position and accumulate the corresponding fixed W_t coefficient
times each passing total. The last arrival is by slot
5(p−1)+r−1. This gives one answer per matrix entry. As with the
trace, a final common shrinkage takes constant time.

In either task each site has at most three stationary inputs,
three streams of partial sums, three completed streams and a fixed
number of scratch and result registers. Even if each send and
receive needs a separate buffer the count is bounded independently
of n,p,b,r. Each site makes one event per active slot and each
incident directed edge carries at most a fixed number of scalars.
The number of logical slots including trace reduction is at most
7(p−1)+r+O(1). In particular no cyclic wraparound, nonlocal
broadcast, hidden vector addition or uncharged replication is used.

### Unpadded fresh-noise endpoint

Take n=s⁴, p=s³, b=s, r=s³=p and the classical identity. There
are p³=n^(9/4) sites, exactly n³ independent elementary events and
O(p)=O(n^(3/4)) rounds. The noiseless computation is exact. Each
individual unscaled event contribution has expected squared norm
one, and the target has expected squared norm n³. Thus the relative
mean squared error before shrinkage is v. Repeating each event ρ
times independently and averaging reduces this to v/ρ. Multiplying
the answer by ρ/(ρ+v) gives relative risk v/(ρ+v), and attains the
fresh-model event lower bound below. Fixed ρ only changes constants.

### Smaller volume at slower speed

For n=p b, b²≤p and p≤b³, the same unpadded classical
schedule takes O(b³) rounds with volume p³. The routing uses
one slot per term after filling the pipeline, regardless of whether
r exceeds p. This saturates the event-time product bound for fixed
v and fixed β. For n=s³ take b=s, p=s² giving volume n² and
time O(n). Intermediates interpolate continuously in exponent,
as in Stout's classical tradeoff. More generally choose p between
ceil(n^(2/3)) and ceil(n^(3/4)) and b=ceil(n/p), allowing up to
four input slots per line position. Padding preserves the order
of work. The comparison concerns a mesh chosen for the task.
Filling an enormous machine with arbitrary far-apart initial ports
need not attain the same time.

### Arbitrary size and repetition count

For side m≥1 and a positive integer ρ, put

    p = ceil((ρ m³)^(1/4)) .

If p≤m take b=ceil(m/p) and pad to p b, taking known zeros for all
missing entries. Here b²≤4p, so it suffices to give each position
up to four fixed input or output entries. Their contributions to
a linear combination take bounded work. There are ρ b³≤8p event
slots per site when each term is repeated ρ times. Thus the schedule
uses O(p) rounds and O(p³) sites. Discard the padded outputs.

If p>m, put q=ceil(p/m) and P=q m. Use a P-cube by giving each
single-entry triple a q by q by q block of sites. Along the first
axis the coordinate is q i+i', along the second q k+k', along
the third q j+j', with primed coordinates in [0,q). Replicate X_{ik}
from the corner of its q by q by P rectangular slab, by copying
along the three axes in succession. Slabs are disjoint for different
entries of X. Similarly broadcast Y and, when needed, Z in separate
phases. This costs O(P) time and O(1) registers. The q³ sites of
each history share the ρ repeats as evenly as possible. Even if
some sites are idle this costs at most ceil(ρ/q³)≤p+1 slots.
After local sums, a trace uses one cube reduction. For the matrix,
reduce first along the k direction, then within the q by q face
for each i,j. These reductions also cost O(P)=O(p) time. Each
history has exactly ρ fresh copies, out of one initial copy of
each input entry.

## Lower bounds

The one-sensor estimate needed here is

    ‖E[τ | projections of X,Y,Z of dimensions a,b,c]‖² ≤ √(abc).

It follows by realigning the three orthogonal projectors and using
Frobenius Cauchy–Schwarz around the triangle, as detailed in the
[noisy trace analysis](RECORD_RIGIDITY.md). It is also the
maximally entangled triangle case of the
[quantum Finner inequality, Theorem 2](https://arxiv.org/pdf/1901.08287#page=3).
For a matrix event with a single output coefficient vector W, take
an independent Gaussian Z and pair the event with tr(W Z).
The third measurement dimension is then one. Restricting the reader
to some subset of matrix outputs simply zeros entries of W.
Consequently, for either target T, if F_e denotes a scalar or
matrix-valued contribution before gain, its squared correlation
satisfies

    |⟨T,F_e⟩|² ≤ m_e ‖F_e‖² ,        m_e=O(1) ,

where the inner product includes expectation. We can take m_e=1
for a classical pointwise event. Applying the scalar theorem to the
matrix reader by this pairing works as E_Z tr(W Z)²=‖W‖_F².

Consider any chosen group of outputs and the linear combination
F=Σ_e F_e estimating them before gain. Write h=Σ m_e. Suppose
the squared norm of the target's projection onto all available input
data for the group is g. Put a=⟨T,F⟩ and let w be the positive part
of target mean square minus risk. Then

    w ≤ g h/(h+v g) .                                           (1)

Indeed ‖F‖²≥a²/g, and Cauchy–Schwarz on the event correlations
gives Σ ‖F_e‖²≥a²/h. The risk improvement is at most
2a−a²/g−v a²/h. Maximizing gives (1), including the zero case by
continuity. The symbols g,h may also be upper bounds. This argument
is applied separately to each output group. A sensor can contribute
to several groups without any independence assumption between
the resulting output errors.

For either task take g=N globally and h at most a constant times
the total number of events E. Thus

    E ≳ v N β/(1−β) .

A mesh of V sites and T rounds has E=O(V L) with L=T+1. For a scalar
sink only O(L³) sites can influence it, giving L⁴≳v N β/(1−β).
Taking ρ=ceil(v β/(1−β)) in the preceding construction proves the
upper bound when β is bounded below. For smaller β one may compute
only a fraction of the target, as shown next.

### A finite check of the count

`RecordNoise.crossing` in `lean/core/RecordNoise.lean` treats unit
variance and relative squared error at most one half in finite
rational coordinates. For each event it assumes a predictor with
squared norm at most one and the same pairing with the response
as the target has. Multiply target, responses and predictors by a
common denominator L, chosen so that the risk times L² is integral.
Set `scale` to L². The target energy becomes L²n³, and the same
factor multiplies the event cap, so it cancels from the count.
`crossing_witness` checks the one-event equality case with L=2,
target one and response one half before scaling.

This factor matters. With integer coordinates and an unscaled cap
of one, each predictor entry belongs to {−1,0,1}. Then its pairing
with the event response is at most the response's squared norm,
since |a|≤a² for every integer a. Summing, the risk is at least
‖F−T‖²+⟨F,T⟩=‖F−T/2‖²+3‖T‖²/4. No positive target can meet the
half-error hypothesis in that special case. The Gaussian predictor
argument, mesh layout and timing estimates use the separate proofs
here.

### Low-accuracy scalar endpoint

To explain only a small fraction of a scalar trace, retain one
principal m by m by m cube of index triples and set the other terms
to zero. Its energy is m³ by independence and orthogonality of the
monomials. For β≤1/2 take m=ceil(n(2β)^(1/3))≤n and ρ=ceil(v).
The computed part explains at least half of its own energy. For a designer-chosen layout the unused ports may sit
outside the computation region. The total number of sites must
still accommodate all n² entries of each input. For fixed v
this gives the claimed time including the regime β n³<1.
For v growing and β≤1/2, take instead
ρ=ceil(v β n³/(m³−β n³)), which is O(1+v β n³/m³).
This also yields the stated uniform bound.

### Distributed sinks do not defeat the time lower bound

For the matrix, partition space into disjoint cubes of side L.
For each occupied cube count c output coordinates there. Enlarge
the cube by T positions in every direction. Count a,b initial
entries of X,Y in this enlarged cube. Their coordinates comprise
all input data accessible to these outputs. Other data and events
cannot reach the group. There are O(L⁴) relevant events, so
h≤H=C L⁴. Conditioning on this enlarged input set gives exactly the triples
(i,k,j) whose two inputs and output are present. Their number g
equals their squared norm and satisfies g≤√(abc) by Frobenius
Cauchy–Schwarz on the three zero-one incidence matrices. The target
energy in the group is ℓ=n c. Summed across occupied cubes,

    Σ a ≤ 27 n² ,      Σ b ≤ 27 n² ,      Σ c = n² .

Here a lattice site belongs to at most 27 of the enlarged cubes.
This is where the bounded replication assumption on initial entries
enters the full-matrix bound.

From (1), w≤g≤ℓ and v w≤H(1−w/g). Thus, omitting a zero-g group
where w=0,

    w / (1−w/ℓ)^(1/3) ≤ (H/v)^(1/3) (abc)^(1/3) .

Sum, use convexity of x/(1−x)^(1/3) with weights ℓ/N on the
left, and Hölder with the displayed entry counts on the right.
Since Σ w≥βN this yields

    β n³ / (1−β)^(1/3) ≤ 9 (H/v)^(1/3) n² ,
    L⁴ ≳ v n³ β³/(1−β) .                                     (2)

Separately c≤C' L³ implies
β n³≤Σ√(abc)≲ L^(3/2) n² by Cauchy–Schwarz. Thus
L≳(β n)^(2/3) even when the fresh-noise floor tends to zero.

### Sharp distributed-sink construction at low accuracy

For β>1/8 use the complete product and ρ=ceil(v β/(1−β)).
For β≤1/8 put q=min{n,floor(1/(4β))}. Partition indices on
each of the three legs into q classes of sizes floor(n/q) or
ceil(n/q). For each coarse output pair I,J retain exactly one
inner class K=I+J modulo q. The retained triples have energy
fraction f≥floor(n/q)/n≥1/(2q)≥2β. Each coarse input or output
pair occurs in one chosen block because two coarse indices determine
the third. Run the full algorithm for each retained block, padding
to m=ceil(n/q) if necessary, in q² disjoint cubes in parallel,
and use independent gains.

Within each block let ρ=ceil(v β/(f−β)). This guarantees
f ρ/(ρ+v)≥β. The omitted triples are orthogonal to all retained
monomials. If βn is bounded below by 1/4 this yields
O(1+[v(β n)³]^(1/4)) time. If βn is smaller, m=1 and f=1/n.
For fixed v the slots remain bounded. For growing v and βn<1/4,
the singleton construction costs O(1+(v β n)^(1/4)), and (2)
alone can be loose there. The sharper bound is given below.

### The very small fraction regime

At most n² groups are occupied. Each uses h≤C L⁴. Summing these
budgets or counting only events that can reach an output in the
global event bound gives L⁴≳v β n/(1−β).
Consequently the distributed formula for v bounded below by a
fixed positive constant, allowing unbounded v, is

    L ≍ 1 + [v max{ β n, (β n)³ } / (1−β)]^(1/4) .

At fixed v this is equivalent to the table. For v bounded below
and β≥1/n it is also equivalent to the table uniformly in v.

## Why a persistent site gain changes the exponent

Now take one centered error ξ_{ikj} per site, independent between
sites and independent of the inputs, with variance v. Every event at
that site has gain 1+ξ_{ikj}. Distinct terms at the same site have
perfectly correlated gains. Thus their common multiplier factors out
of every signed cancellation within the block identity. For the trace
the site contribution is exactly

    (1+ξ_{ikj}) tr(X_{ik} Y_{kj} Z_{ji}) .

For the matrix, linear summation and W_t decoding give the (i,j)
block exactly as Σ_k (1+ξ_{ikj}) X_{ik} Y_{kj}. These equalities
hold for every choice of inputs and gains. Under the stipulated
input distribution, the sum of the noiseless block contributions'
squared norms in expectation equals n³ for both targets, by
orthogonality. Hence relative risk is v before shrinkage and
v/(1+v) after multiplying by 1/(1+v). Although errors from a
single site now persist, they preserve the signed block identity.

With b=2^m, r=p=7^m take the recursive
[Strassen identity](https://doi.org/10.1007/BF02165411).
The schedule realizes n=14^m in time O(7^m) and volume 7^(3m).
Since 7⁴<14³ the exponent log(7)/log(14) is strictly below 3/4.
The same schedule for fresh gains on these terms has a different
risk. On side two the sum of squared norms of the seven rank-one
trace terms is 32, while the target energy is 8. Indeed the term
using the sums of the two diagonals has squared norm 8, and each
other term has squared norm 4. At m levels this gives a ratio 4^m.
Thus the fresh model pays v 4^m before shrinkage and the maximal
fraction explained by common rescaling falls to 1/(1+v 4^m).
This calculation also applies to the matrix Frobenius target.
It is an illustration of cancellation sensitivity, independent of
the lower bound on arbitrary fresh-gain readers.

More generally for a fixed side d with exact rank r₀, take
b=d^m, r=p=r₀^m. The requirement b²≤p follows by flattening, since
the matrices with a fixed entry equal to one and others zero
give linearly independent maps on the second input. The time power
is log(r₀)/log(d r₀). Taking sides approaching the infimum ω of
log_d r₀ gives an upper exponent ω/(1+ω), hence 9/13 conditional
on ω=9/4. The exponents are understood with arbitrarily small
positive slack. Padding to the next power of d r₀ changes only a
constant in each fixed family. No bounded uniform constant at the
limiting exponent follows. The strict improvement already holds
using side two and requires no rank-conjecture input.

To achieve any desired fixed fraction β<1 with fixed v, repeat
the whole calculation a fixed number ρ≥vβ/(1−β) of times in
disjoint translated cubes. Use nearest-neighbor pipelines from
the first copy to the matching positions in all other cubes,
one coordinate line at a time. For a translation by p along one
axis send a saved array one position per round for p rounds
and keep the original. Bounded local copies and fixed repetitions
give O(p) time. Reverse this arrangement to add estimates in
the first cube, then rescale by ρ/(ρ+v). Freshness is now
required **between cubes**, leaving perfect temporal correlation
within each site. A single global gain shared everywhere would
give a different bound and cannot be averaged this way.

### Bounds with intermediate gain lifetime

For a concrete intermediate model let G≥1 be an integer. A site
uses one gain for a batch of at most G consecutive elementary
events. Different batches have independent gains. If a maximum
batch length is given without a guarantee of persistence, only
the lower bounds in this paragraph apply. Group the ≤G elementary
event contributions that share a gain. Their sum depends on
O(G) measured dimensions per input for the trace. For the matrix
their output coefficient vectors span dimension O(G), so pairing
with an independent Z again gives O(G) dimensions on all three
legs. Thus the correlation budget of a batch with g≤G events is
O(g^(3/2)). The total budget in a region holding E useful events
is O(E √G). This grouping allows arbitrary signed cancellations.

For fixed v and 0<β<1 the scalar cone argument and (2), replacing
H by C L⁴ √G, give the common lower bound

    L ≳ n^(3/4) G^(−1/8) .

Since any one site has O(L) useful events, one may also use
G'=min{G,C L} up to constants. The resulting bound is at least
order n^(2/3) for both tasks. For a trace this also follows by
counting the n² input entries visible to a sink. These arguments
alone leave a gap between 2/3 and the upper exponent ω/(1+ω) for
arbitrarily persistent gains.

If each gain is known to persist for G events before reset, one
can split a block into smaller subblocks and exploit fast identities.
For example choose d≥2 with an exact r₀-term identity, and choose
u=d^m with r₀^m≤G. In the earlier p-cube construction replace
each site’s side-b task by a classical collection of side-u
subblocks. Use one persistent batch for each subblock, of length
r₀^m, allowing the same gain to cover consecutive subblocks if
needed. The total number of scheduled terms per site is

    (b/u)³ r₀^m .

Take p≥1, b=ℓu with ℓ≥1 an integer, p=ℓ³r₀^m and n=p b.
Then b²≤p and the site has exactly p terms. All traffic bounds
continue to hold. A gain constant on each complete subblock
preserves the cancellation within that subblock. All different
subblock histories are orthogonal in mean square, even when
adjacent subblocks share a gain. The same relative risk follows.
If fixed batch boundaries are imposed, insert known zero events
to avoid splitting an identity. For G between r₀^m and r₀^(m+1)
this costs at most a fixed factor r₀ per subblock.

Here resets are counted by active events on each site. Send G
terms per subblock using zero padding. This version costs G per subblock and requires no
wall-clock synchrony assumption. If resets occur on an absolute
clock with known phase, one can still implement the same bound as
follows. Choose the inner rank at most floor(G/2) by dropping at
most one recursion level when r₀≥2, G≥2. Each subblock stream is
sent twice in a 2G-slot interval, once starting at offset zero and
once at offset floor(G/2). At every site, regardless of the arrival
skew, at least one copy lies entirely within a single gain interval
of length G. A boundary that cuts the interior of one copy cannot
cut the other. Each site retains only the first good copy and
contributes zero on the other. Matrix decoding simply uses both
streams with identical W_t tables and zeros in the unused slots.
The modified schedule changes costs by bounded factors for fixed
r₀, including the loss of one level by padding. Unknown gain reset
times fall outside this guarantee.

For G=r₀^m, the displayed sizes give

    p = n^(3/4) G^((1−3/log_d r₀)/4) .

For fixed β,v use disjoint repeated cubes if needed. In particular
Strassen's identity already improves on the fresh exponent along
growing G. This interpolation is an upper bound. The batch
lower bound above does not prove it optimal.

## Interpretation and sources

[Stout's mesh model and systolic discussion](https://arxiv.org/pdf/2412.14441#page=3)
give context for the three-dimensional mesh calculation. His
classical Theorem 1 at α=9/4 matches the fixed-accuracy fresh-gain
powers but uses a count of unrestricted elementary products for
general multiplication. Theorem 2 concerns noiseless ring
operations. Neither theorem imposes the gain model here. The linear
pipelining idea is classical, see for example
[Kung, §4 and Figure 9](https://www.eecs.harvard.edu/~htk/publication/1984-kung.pdf#page=14).
Here the same three skewed streams handle trace and distributed matrix
outputs, arbitrary fixed signed block encoders and a change in error
correlation. These are mathematical statements about a specified
communication and noise model. They identify no physical viscosity,
cascade, intrinsic spacetime dimension or universal hardware law.

Run `python3 -B checks/verify_calibrated_mesh.py` to check the packet timing,
edge counts, noiseless coefficients, gain contractions, fresh and
persistent risks, and the coarse Latin-square selection on small
instances. The asymptotic estimates use the written arguments.
