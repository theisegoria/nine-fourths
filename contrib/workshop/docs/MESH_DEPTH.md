# Local depth for matrix multiplication and the resolved Fourier vertex

Consider two bilinear maps with exact real inputs. The first is the
product of two n by n matrices. The second is the equal-time symmetric
Fourier vertex V_K on the full resolved velocity space of
[RecordMatch](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/lean/mathlib/Whole/RecordMatch.lean#L318-L337).
In a specified communication model, the matrix side and the cutoff can
be compared by the distance that information must travel.

The comparison has three ingredients.

1. Every informative scalar linear readout of V_K has ordinary bilinear
   rank at least L_K = 2 K (K+1)². This forces linear-in-K communication
   depth on a three-dimensional nearest-neighbor mesh, even with
   distributed linear preprocessing at initialization. It also gives a
   finite border-rank gap above every flattening.
2. If every product in a separated matrix scheme has a dedicated local
   slot, then its optimal depth exponent on a d-dimensional mesh is ω/d.
   The same exponent is attainable with all products in a single layer.
   Here ω denotes the exponent of exact real bilinear rank.
3. In three dimensions a side-n matrix product can be recovered from
   one V_K at cutoff and local depth both of exponent ω/3. This uses
   explicit local circuits for the encoders, vertex and decoder. An
   independent bank of products also admits the conversion, despite
   failing the intrinsic lower bound in item 1 for individual outputs.

All depth statements concern implementations with bounded propagation.
A product slot is a data register. No identification of slots with
positions in ambient space, thermodynamic bits, or physical time is made.
The exponents below are infima, allowing arbitrarily small positive slack.
No finite constant at the limiting matrix-rank exponent is assumed.

## The full symmetric vertex

Let Q = [−K,K]³ ∩ ℤ³ and K ≥ 1. Use wave labels p and
the real vector space of tables u satisfying

    u(−p) = conjugate(u(p)),     p·u(p) = 0.

The constant velocity is allowed. With P_r the projection onto r⊥,
the output for r ≠ 0 is

    V_K(u,v)(r) = i P_r Σ_{p+q=r} [(r·u(p)) v(q) + (r·v(q)) u(p)].

The zero output mode vanishes. This is
[equalTimeVertex](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/lean/mathlib/Whole/RecordFourier.lean#L52-L62),
including both orders and no factor 1/2. The dot is bilinear after
complexification. In particular the second term cannot generally be
dropped. Only exact, unaliased sums enter.

### Lower bound for every informative output

**Proposition.** If a real linear functional ℓ has ℓ ∘ V_K ≠ 0,
its matrix as a scalar-valued bilinear form has rank at least

    L_K = 2 K (K+1)².

The same result holds for complex linear functionals on the complexified
map. Taking the minimum over informative output contractions gives the same lower bound. It is a different
quantity from the matrix rank of a flattening and from tensor slice rank.

**Proof.** Real bilinear rank of a scalar form is ordinary matrix rank and
is unchanged by complexification. Complexifying removes the Hermitian
constraint, keeping each p⊥ constraint. Indeed J u(p) = conjugate(u(−p))
is an antilinear involution on these complex tables, and u decomposes
as (u+Ju)/2 + i (u−Ju)/(2i) in its real fixed space and i times that
space. The Fourier formula is complex bilinear and agrees on real inputs.

Write the functional as a sum of tests c_s·w(s) on nonzero waves with
c_s ⊥ s, ignoring the identically zero mean. A transverse test is unique
on s⊥ because s is a real nonzero vector. Choose the largest r in
lexicographic order with c_r ≠ 0 and put c = c_r. Candidate pairs
p, q = r−p have p in the rectangular box Q ∩ (r−Q). Its three side
counts N_j = 2K+1−|r_j| are at least K+1.

Keep p when c·(r×p) ≠ 0. This is the complement of a proper complex
linear hyperplane, since c × r ≠ 0. For a coordinate with a nonzero
coefficient in that equation, at most one integer value is lost per
choice of the other two. Thus at least K (K+1)² labels remain. Neither
p nor q can be zero or parallel to r. Put

    h = r × p,     a = P_p r,     b = P_q r.

In input bases (a,h) on p⊥ and (b,h) on q⊥ the p,q block, divided
by i, has the form

    [ *            (r·a)(c·h) ]
    [ (r·b)(c·h)       0       ].

Its determinant is nonzero because r·a and r·b are positive squared
real lengths. Use one two-row block per retained p and the corresponding
two-column block for q = r−p, both ordered by increasing p. A later
row p′ and earlier column r−p have sum strictly larger than r, giving
zero either by the cutoff or by maximality of r. The resulting square
minor is block upper triangular with invertible diagonal blocks.
This proves the bound. The same argument works for mean-zero inputs,
since none of the chosen rows or columns uses p or q zero.

There is a more precise count. Eliminate coordinate j with nonzero
coefficient in the hyperplane equation. The lower bound improves to
2(N_j−1)∏_{i≠j}N_i. Keeping all three side counts explicit gives
one way to test anisotropic truncations. For a rectangular cutoff
with independent half-widths K_i ≥ 1, the same proof gives at least

    2 [∏_i (K_i+1)] min_j K_j/(K_j+1).

This is comparable to the total mode count even for highly unequal
aspect ratios. Replacing the cube by a set with almost no additive
overlaps breaks the argument.

A complex test at a single corner r = (K,K,K) has at most (K+1)³
nonzero input blocks, each of rank at most two. The two endpoint
blocks include a constant-mode input but a two-dimensional other input.
So the complex minimum is asymptotic to 2K³. The real part of a corner
test uses both r and −r, giving the order K³ over the reals. The complex
leading constant has not thereby been proved for real tests.

### Consequences for tensor rank and input restriction

Write M = (2K+1)³. The real input dimension is 2M+1 and the nonconstant
transverse output dimension is h = 2M−2. These are real counts using
two complex components per opposite pair of nonzero waves, plus three
real constants on input. The proof applies to every nonzero test on
that h-dimensional output, so the output flattening has rank h.

**Corollary.** Exact rank and border rank of V_K are at least

    h − 1 + L_K = 2(2K+1)³ − 3 + 2K(K+1)².

Here border means coordinatewise limits of bounded-rank tensors as in
[InfiniteWhole.HasBorderRankLe](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/lean/mathlib/Unification/InfiniteWhole.lean#L141-L149)
over ℝ, or the analogous complex limits. Project approximants onto
the h-dimensional output first. If each has rank ≤ s then s ≥ h by
the flattening. In an s-term expression padded with zeros choose a unit
test annihilating the first h−1 output vectors. The remaining contraction
has matrix rank ≤ s−h+1. Along a subsequence these tests converge to a
unit test. Its contraction on the limit has rank ≤ s−h+1 by closedness
of determinantal conditions, proving the claim. This is the substitution
argument for border rank, see
[Landsberg and Michałek](https://doi.org/10.1137/16M1067457).

In particular this exceeds even the input dimension by L_K−4 > 0.
The ratio to the largest flattening is asymptotically at least 9/8.
The [six-probe upper bound](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/lean/mathlib/Whole/RecordMatch.lean#L386-L414)
is 6(3K+1)³. Hence this strict finite gap yields **no exponent excess**.

**Ordered control.** For the different law
[navierQuad](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/lean/mathlib/Unification/Triads.lean#L358-L369)
on the full unrestricted complex input space from
[GalerkinRank](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/lean/mathlib/Unification/GalerkinRank.lean#L1-L18),
the zero output mode can be nonzero. Instead contract the **first
input** by fixing an arbitrary nonzero u with lexicographically largest
active p. In v ↦ navierQuad(u,v), the block from q to p+q is
i(u(p)·q) P_{p+q}. At least K(K+1)² of the admissible q have
u(p)·q ≠ 0 by the same counting argument. Each block has rank at
least two, including at p+q=0 where P_0 is the identity. In increasing
q order, a later output row p+q′ with earlier input column q would
require u(p+q′−q) ≠ 0, impossible. Taking an invertible 2 by 2
submatrix per diagonal block gives rank ≥ L_K. Hence the first
flattening has dimension 3M and border rank is at least 3M−1+L_K,
strictly greater than every flattening. This addresses the finite-gap
question in the header of GalerkinRank for its precise ordered law.
The 9(3K+1)³ upper bound there remains compatible.

For a scalar matrix product readout Σ C_ij (AB)_ij, its bilinear
matrix is n copies of C after grouping the summed index. Its rank is
n rank(C), with minimum n. For independent products D_m the minimum is one.
If inputs of V_K are restricted to subspaces of codimensions e,f,
each output contraction loses at most e+f in rank, by deleting rows
and columns in adapted bases. Thus an exact reduction of the matrix
product to V_K must obey

    e + f ≥ L_K − n,

using the ranges of the two real linear encoders and any single matrix
output. In particular, small-codimension restrictions cannot convert
all the output tests into single-product tests. The unrestricted
encoders in RecordMatch may discard most directions.

## Local computation model

Sites form a finite d-dimensional integer mesh with nearest-neighbor
communication. A site's mutable state holds a bounded number of real
numbers. In one round it performs a bounded number of real arithmetic
operations and sends a bounded number of scalars to each neighbor.
Local constants and schedules may depend on problem size, time and
position, never on the input data. All complexity is measured in this
nonuniform exact scalar model. Routing many bits of precision and
storing a program are outside the cost. A complex register amounts
to two reals. Counting one product per site instead of a fixed number
changes constants only, via a bounded-size local subdivision.

### Vertex depth

**Lower.** Allow each site's initial data to include at most b fixed
real linear measurements of the first input, possibly mixed with
linear measurements of the second input. Grant free replication and
arbitrary choice of those measurements. A sink at depth T has seen
the initial data of at most (2T+1)^d sites. The subspace of first
inputs with all those measurements zero is in the left kernel of
any bilinear form computed there. This follows by keeping the second
input fixed and comparing with zero first input. Thus computing even
one informative scalar linear output of V_K forces

    b (2T+1)^d ≥ L_K.

This proof requires no linearity of the processing inside the cone.
It does require a sink for the answer. Treating a distributed code as
an answer with a free global nonlinear decoder changes the problem.

**Upper in dimension three.** There is an exact O(K) implementation
for all outputs with a single simultaneous layer of scalar products.
Here are details, including why the Fourier linear maps fit the budget.

* Permutations on a d-cube of side m take O_d(m) rounds. Split into
  parallel lines in the first coordinate. Form a bipartite multigraph
  between source lines and destination lines, one edge per packet.
  Every degree is m, so repeated perfect matchings by Hall's theorem
  color the edges with m colors. Within each source line permute to
  the color, then recursively route each (d−1)-dimensional color
  slice in parallel, then permute within the destination lines. Each
  length-m line permutation takes at most m adjacent matching rounds
  by odd-even transposition. The total is ≤ (2d−1)m. All exchanges
  are data-independent. Partial injections extend to permutations.
  This is the classical [matching routing method](https://doi.org/10.1137/S0895480192236628).
* Even a dense linear map between two length-m lines of registers
  costs O(m) rounds on one line. In the odd-even reversal schedule
  each pair of traveling registers meets once. Give packet j its
  input x_j and its own running sum y_j, initialized with the diagonal
  contribution. As packets j and k cross, add the fixed multiples of
  x_j and x_k to the other packet's sums. Reverse again to restore
  order. Fixed-size messages take a constant number of rounds.
  Reversal by m alternating phases follows by tracking a packet until
  it hits an endpoint, pauses one phase, and reverses direction.
* Fourier transforms on rectangular arrays of side counts O(K) are
  therefore O(K) by three families of parallel line transforms.
  Inject a cube of coefficients into the padded grid of side 3K+1
  using signed modes modulo 3K+1, with a bounded number of real
  registers per site. Evaluate each input by synthesis. At each site
  multiply the corresponding three components and three pair sums
  as in [six_flux_products](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/lean/mathlib/Whole/RecordFourier.lean#L34-L52).
  The six real products recover the symmetric flux there. Analyze
  by the inverse transform, retain the cube, then apply i r· and
  P_r locally. Since |p_j+q_j−r_j| ≤ 3K, congruence is equality
  for the retained outputs. The construction uses only the stated
  O(K) rounds and O(K³) sites.

This proves Θ(K) for the full three-dimensional task under linear initial
encoding, with an explicit upper construction for the ordinary full table
layout. A compressed real table with a single copy of each independent
mode coordinate can be expanded by a constant number of permutations
and local linear maps. An arbitrary **prescribed** dense encoding could
itself cost more to invert. By contrast, an independent bank of products
needs one round in a paired layout of the same size.

### Matrix depth from actual coefficients

For matrix multiplication use one input copy per entry and one output
sink per entry. A separated algorithm is

    AB = Σ_t u_t(A) v_t(B) W_t,

with real linear forms u_t,v_t. An encoder of linear operations produces
the two forms at a product site s_t. A linear decoder distributes
and sums contributions to the sinks. A schedule may interleave
different products, but the input encoders use no earlier bilinear
values. Delete zero terms. Write R(n) for exact real bilinear rank.

**Causal radius.** Every A_ik and every B_ℓj input port must be within
T of the same sink C_ij. Indeed the coefficient of A_ik B_kj in C_ij
is one, so some summand has all three coefficients nonzero, yielding
a path through its site. The analogous path for B_ℓj may use a different
summand. A fixed B port can therefore reach every A port in at most
2T undirected hops, and each live product depends on some A entry.
All product sites lie within **3T** of that fixed B port. This includes
a product that only contributes to off-support cancellations. No choice
of a unique covering term for each (i,k,j) is needed.

If each site performs at most b products over the whole computation,
then

    R(n) ≤ r ≤ b (6T+1)^d.

This is different from placing an upper bound on the extent of the
chosen mesh. Idle sites can lie arbitrarily far away. The argument
also works for graph metrics with the corresponding ball-size bound.
The companion core file `lean/core/MeshDepth.lean` states the coefficient
and counting steps for any commutative ring with 1 ≠ 0. It takes the
hop budgets, volume estimate and numerical rank floor as hypotheses.
In three dimensions, with one slot per site and n⁹ ≤ r⁴, it yields
n³ ≤ (6T+1)⁴. The exponent specialization concerns reals.

**Optimal depth theorem.** For every fixed integer d ≥ 1, if each site
gets O(1) products, the infimum local depth exponent is ω/d. Requiring
one simultaneous product layer gives the same result.

The lower bound follows from the radius estimate. For the upper bound,
fix q ≥ 2 and an exact r-term scheme for side q. Then q² ≤ r by
flattening. Tensor d copies to obtain a base scheme for side Q = q^d
with r^d terms. This uses the Cartesian indexing of matrix rows,
inner indices and columns, hence the product still has the usual
matrix coefficients. For side Q^k use a mesh of side r^k and the
base scheme recursively on blocks.

Partition the mesh into r^d child cubes of side r^(k−1), one per base
term. Distribute one copy per entry of each parent matrix, which fits
since Q^(2k) ≤ r^(dk). For each base term and each of its fixed
input coefficients, route the indicated input block into the child's
corresponding registers by a partial permutation on the parent cube.
Accumulate its weighted contribution. The number of such routing
passes depends on q,r,d and is independent of k. Separate buffers
keep the originals during this step. Discard them before descending.
Compute all child products simultaneously, then reverse the pattern to
accumulate their contributions into parent output blocks. No parent
data need to survive the descent. Thus the number of registers per site
stays bounded through the recursion.

With common phase boundaries, every leaf performs its scalar product in
the same round. The depth satisfies T_k ≤ T_{k−1}+C r^k, hence is
O(r^k). The construction always uses (r^k)^d dedicated product sites.
Pad arbitrary n to the next Q-power and discard extra outputs. The
depth exponent is log_q(r)/d. Taking q with log_q R(q) arbitrarily
close to ω proves the result. This argument neither assumes nor proves
R(n) = O(n^ω).

### Sensitivity to product-slot reuse

A hardware assumption can be varied continuously. Suppose each site
performs O(n^λ) total products, λ ≥ 0, and still only O(1) per
round. The optimal depth exponent is

    τ_d(λ) = max{ 2/d, ω/(d+1), (ω−λ)/d }.

Indeed each of the n² initial A entries lies within 2T of one B port.
Constant initial storage gives the first lower bound. The 3T radius
and O(T) products per site give the second. The same radius and
O(n^λ) give the third.

Here is a construction to justify sharpness at the exponent level.
The case λ=0 was proved above. If ω=2 that construction already
meets the first lower bound. Otherwise choose any real s with

    max{ 2/d, ω/(d+1), (ω−λ)/d } < s < ω/d.

If the interval is empty the dedicated construction suffices. Choose
large q with a side-q scheme satisfying log_q r → ω, and set

    Q = q^d,    S = ceil(Q^s),    B = ceil(r^d / S^d).

For all sufficiently large fixed q we have q² < S ≤ r and

    log_Q S → s,   log_Q B → ω−ds < min{s, λ}

as q grows. Use a side-S^k mesh at level k. Batch the r^d base
terms into B waves of at most S^d children each. A wave computes
the child encodings in fixed-many permutation passes, descends into
all its child cubes in parallel, then accumulates its contributions
into the output before proceeding. Per site this gives at most B^k
products and T_k ≤ B T_{k−1}+C S^k, with B<S. The exponent bounds
survive padding to the next power of Q.

For storage, assign the persistent two inputs and output of a height-j
call 3Q^(2j) distinct slots in its own cube. Reserve these locations
bottom-up, keeping slots reserved for all descendants even if inactive.
At height j the required number per site on average, including all
descendants, is

    3 Σ_{i=0}^j (Q² / S^d)^i ≤ 3 / (1−Q²/S^d).

Thus a fixed integral capacity above this bound suffices at each site.
The child reservations can be made first, since the remaining total
slots in the parent region suffice for its own three arrays. Positions
repeat across successive waves. Routing uses a separate fixed scratch
register at each site and passes are split by source and target slot
numbers, a constant factor. This validates the recurrence with O(1)
storage even when parents keep data between waves. Let s decrease to
the displayed threshold.

At ω = 9/4 and d = 3 the result is

    τ_3(λ) = max{ 2/3, 3/4 − λ/3 }.

Any fixed positive polynomial reuse allowance lowers the optimal
exponent. At λ = 1/4 the input bound already dominates.
For this value of ω and integer d ≥ 1, τ_d(λ) = 3/4 exactly for
d = 3 and λ = 0. The conclusion uses **optimal** depth. Slowing
a schedule or embedding a 3-mesh as a slice of a larger mesh need
not change its measured exponent.

[Gentleman's communication argument, as presented by Stout](https://arxiv.org/pdf/2412.14441#page=4)
already uses a common output for widely separated inputs. Stout's
[Theorems 1 and 2](https://arxiv.org/pdf/2412.14441#page=5)
give the three-dimensional general-product and ring endpoints, including
a recursive subcube construction for the ring case. The distinction
here is the budget **per product site** for a separated field scheme.
The 3/4 exponent here uses signed products with bounded reuse.
A model demanding n³ individual events can reach 3/4 by a different
work argument. A computation of those events and a one-layer field
computation do not share a registration mechanism by counting alone.

## An operational version of the resolved-side comparison

Let D_m be m independent real products. The
[finite comparison](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/lean/mathlib/Whole/RecordMatch.lean#L386-L414)
in the source states, using arbitrary real linear maps,

    D_{q(K)} ≼ V_K ≼ D_{6(3K+1)³},     q(K) ≥ K³/8 for K ≥ 2.

These particular reductions themselves have O(K) depth and O(1) local
storage on three-dimensional meshes of side O(K). For the rightward
reduction use the six-probe circuit above. For the leftward one use
the following steps from the source.

* In [RecordGrid](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/lean/mathlib/Whole/RecordGrid.lean#L65-L118),
  complete the omitted plane with a vertical negative line sum.
  Interpolate by three families of one-dimensional transforms.
* In [RecordMatch](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/lean/mathlib/Whole/RecordMatch.lean#L10-L74),
  the velocity factors are modewise. The zero vertical frequency
  vanishes by the line sum. The second encoder shifts and scales into
  three bands, using three partial permutations and addition.
* The [curl readout](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/lean/mathlib/Whole/RecordFourier.lean#L166-L185)
  multiplies each mode by its local curl symbol and samples on the
  odd rectangular grid. The rectangular transforms can use different
  input and output lengths by padding with zeros. Keep the real part
  at the retained sites. The [masked identity](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/lean/mathlib/Whole/RecordMatch.lean#L146-L163)
  supplies the exact products.

Consequently, for each ε > 0 and all n one can recover a matrix product
of side n in a single call to V_K with K = O_ε(n^(ω/3+ε)), using
three-dimensional local encoders and decoder, including full vertex
evaluation, in O(K) rounds. To see this, take the one-layer recursive
algorithm with mesh side m = r^k in dimension three. Use K = 2m.
Route its m³ product pairs into the available q(K) channels and the
answers back by permutations. Replace the entire product layer by the
displayed reduction through V_K. All extra linear work has depth O(K).
Conversely, even with uncharged linear maps any such restriction needs
R(n) ≤ 6(3K+1)³, forcing the cutoff exponent ≥ ω/3. If charged as a
local separated implementation with bounded product reuse, the matrix
radius bound also forces the depth exponent ≥ ω/3.

**The reverse direction has a different scale.** Suppose the full
vertex V_K is recovered from one matrix product of side n by linear
maps. Then any informative output has contraction rank ≤ n², so
n² ≥ L_K. At K proportional to n^(3/4) this eventually fails.
There is an exact reverse construction up to a subpower in n. To
see it directly, let M be large and S ⊆ [1,M] a set of size
M^(1−o(1)) containing no nonconstant three-term arithmetic progression.
For every x in [1,M] and s in S, put independent data at

    A_{x,x+s},    B_{x+s,x+2s},    read C_{x,x+2s}

of a side-3M matrix product, all other inputs zero. An accidental
contribution would give s₁+s₂=2s in S, forcing s₁=s₂=s.
This is the [Ruzsa–Szemerédi triangle construction](https://leanprover-community.github.io/mathlib4_docs/Mathlib/Combinatorics/Extremal/RuzsaSzemeredi.html)
using [Behrend's sets](https://doi.org/10.1073/pnas.32.12.331).
For completeness, in base 2m take t digits each from 0,…,m−1,
all with the same sum of squares. Among ≤1+t(m−1)² values of the
sum one level has ≥m^t/(1+t(m−1)²) members. Addition of two numbers
or doubling has no carries. Strict convexity rules out nonconstant
progressions. Take t = floor(√log M), m = floor(M^(1/t)/2) for large M and add
one to the numbers. This gives the stated size.

Thus D_{M |S|} ≼ matrix product of side 3M. Composing with the
six-probe upper bound gives the infimal reverse matrix-side exponent
3/2 in K. This argument concerns exact linear reductions. It also
shows why a side-n matrix law and the full vertex at K of order
n^(3/4) are not two descriptions of a single tensor at equal scale.
The elementary dimension test already forbids recovery in reverse
at these sizes. A finite constant in a reverse comparison via
degenerations has different quantifiers. For example
[Kopparty, Moshkovitz and Zuiddam, Theorem 6.1](https://arxiv.org/pdf/2002.09472#page=16)
gives a border subrank formula. The progression-free construction
above uses ordinary exact restrictions. The minimum-contraction argument gives the stronger
obstruction for **even one** informative scalar output of the full
vertex.

## Which part connects to Kolmogorov?

If ω is the 9/4 in the
[Workshop rank source](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/lean/mathlib/Unification/RegistrationHeat/WholeRecord.lean#L8-L27),
the three-dimensional dedicated matrix circuit has optimal depth
exponent 3/4 in n. At an imposed K41 cutoff K ∼ c Re^(3/4), c>0,
the full three-dimensional vertex has depth Θ(Re^(3/4)) and needs
Θ(Re^(9/4)) separated products. A linear reduction at the best
exponent can be done at this depth for the moving sequence of sides
supplied by the recursive scheme. Equivalently, the largest recoverable
side with an O(K) local-depth budget has logarithmic exponent 1 in Re,
in the sense of a supremum over fixed-constant circuit families.
The exact side n = Re for every large Re is a stronger endpoint claim.

The numerical exponent is an input from the repository's matrix-rank
development, whose [external status](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/docs/EXTERNAL_RESULTS.md)
is recorded separately. Keeping ω symbolic makes the change of rate
visible. Interpreting bounds for a nearest-neighbor implementation as
properties of a physical record is an additional hypothesis. The K41
cutoff, the identification of causal hops with a physical clock, the
choice of which fields are reachable, and the need for dedicated
product slots have not been deduced. The motion of fluid, the heat
of a registration and the latency of a simulation are distinct
observables. Neither the matrix law nor the finite vertex alone
forces an ambient spacetime.

## Checks

Run `python3 -B checks/verify_mesh_depth.py` from the repository
root. The standard-library checks cover the contraction minors, direct
Fourier coefficients, matching routes, product masks and reuse. They
are finite checks of the written arguments. The separate Lean module
only addresses the matrix port and counting lemmas.
[Separator bounds](CUBIC_TREE.md) test a different model in which
noisy readings and restricted traffic replace the dedicated exact
product sites.
