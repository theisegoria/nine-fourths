# Matrix depth beyond separated products

An exact real mesh circuit may reuse a nonlinear result, divide by a
varying denominator on its regular domain, mix the two inputs early
or pass through nondifferentiable gates. For locally Lipschitz gates
the optimal depth exponent in [MESH_DEPTH](MESH_DEPTH.md) survives
these changes. There is also a sharp distinction between approximating
values and approximating one Jacobian.

## Model and statement

Fix the finite directed acyclic graph of a real scalar computation
with inputs A and B of positive dimensions. Free affine gates have constant coefficients.
Each paid gate has one output and at most q incoming edges. Write h
for the **total** number of incoming edges at paid gates. Thus h ≤ qG
for G paid gates. An arbitrary fixed affine readout is allowed, including
a skip from either input. All wiring, affine coefficients and scalar
gate functions are fixed before seeing an input. Scalar gates must be
locally Lipschitz on their open domains. One can restrict the computation
to any open set of inputs where every gate is defined.

Let T be a real bilinear target on finite coordinate spaces. A term
u(A)v(B)w is **routed through gate g** if every nonzero coordinate
of u and v has an input path to g, and g has a path to every nonzero
coordinate of w. This is a statement about possible dependencies,
without any assertion that the paths can simultaneously carry new
messages. A decomposition may keep zero terms.

**Theorem.** Each of the following gives at most one routed rank-one
term per paid incoming edge, with the term at its head gate.

1. If the output F agrees with T on any set of positive Lebesgue
   measure, the terms sum exactly to T.
2. Fix the graph and a bounded open product box of inputs. Allow
   arbitrary changes of the gate functions and affine constants along
   a sequence. Suppose, at accuracies ε tending to zero, that

       ‖D_B F(A,B) − T(A,·)‖_∞ ≤ ε

   on a measurable fraction at least α > 0 of the box. The norm here
   is the largest absolute matrix entry. The successful sets may
   move. Then T is a real Euclidean limit of the routed sums. In fact
   for each such ε the coefficient error can be made at most Cε,
   for C depending on the fixed graph, target, box and α.
3. For a family of circuits definable in **one fixed o-minimal family**
   the second conclusion also holds with value error in place of
   Jacobian error, with C allowed to depend on the family. For instance
   this includes straight-line circuits with fixed rational operations
   and changing real coefficients on their regular domains.

These are finite-size statements. C may grow extremely fast with
dimension. Part 2 neither converts a fixed tolerance along growing
dimensions nor controls the norms of the rank factors. It uses just
one Jacobian, with no control of the values or second derivatives
required. Part 1 extends to countably many fixed possible executions
with the same resource bounds if their exact-success sets together
cover a positive-measure set. At least one execution then agrees on
positive measure. This observation gives no license for uncountably
many branches with advice depending on the input.

## The first derivative and its algebraic representation

At almost every input all the wire functions are differentiable by
[Rademacher's theorem](https://abel.math.harvard.edu/archive/212b_spring_05/handouts/Rademacher.pdf).
One need not differentiate a gate at the image of its predecessors.
Let H be their tuple and f the gate output. If D_B H vanishes on a
direction, the change of H along it is o(t), so local Lipschitz
continuity gives the same for f. Consequently

    D_B f = Σ_{e entering g} θ_e D_B H_e .                       (1)

Choose a fixed Borel solution rule, for instance the unique coefficients
in the first maximal independent sublist with all other entries zero.
These coefficients depend on A only through **ancestors of g**.
Indeed the predecessor derivatives and the derivative of f in B are
functions of just these inputs and B. One can compute them with
coordinate difference quotients approaching from within the domain.
Define the rule arbitrarily where these local derivatives fail.
Use the fixed coefficients at affine gates.

Starting with the rows of D_B B and D_B A = 0, induction in (1) gives

    D_B F = P(θ).

P is a polynomial with a coordinate for each output and B input. Its
entries are sums of path products. If e enters g then

    ∂P/∂θ_e = w_g v_eᵀ,                                         (2)

where v_e is the row of B coefficients at the tail, regarded as a
column, and w_g is the vector of downstream path sums from g to each
output. Each path contains e at most once, and on the paths containing
it the prefix and suffix can be chosen independently. This proves (2)
even with unrestricted fan-out, repeated edges and cancellations.

If F agrees with T on positive measure, their derivatives agree at
almost every point of that set. At a density point a nonzero
differential of their difference would exclude a cone of positive
relative volume. Hence it suffices to prove Part 2 with ε ≥ 0,
**including ε = 0**.

## Why locality on the A side needs an argument

A lift from T(A,·) to θ selected using the entire matrix A could assign
a nonlocal A dependence to every edge. Instead, take a finite Cartesian
grid of possible A entries, tying together the copies of θ that cannot
see the coordinate being varied. The grid is a proof device only.

Let p = dim A > 0 and choose an integer m > 2ph. Fix a B slice with
a fraction at least α of A values good, including differentiability
and (1). Such a slice exists by Fubini. For each of the p coordinates
sample m independent uniform values in its interval. Use x_{ij} for
the samples and a in {1,…,m}^p for a grid label. Write A_a for the
corresponding vector.

With probability at least β = α^(m^p), every grid point is good.
To see this, start with the indicator of a single good point and
duplicate each coordinate in turn. Conditional on all other samples,
the new product has conditional expectation equal to the m-th power
of the old conditional expectation. Jensen at each step proves the
claim. This argument uses independence of the sampled coordinates
without any independence assumption on the good points.

On those grids the following finite constraints have a real solution:

* One vector θ_a per label satisfies
  ‖P(θ_a) − T(A_a,·)‖_∞ ≤ ε.
* If two labels agree on the A ancestors of g, all θ_e entering g
  agree at these two labels.

This follows from the actual local choices in (1). Forget the actual
gate functions now. These constraints are polynomial in all the
samples, lifted weights, affine coefficients and ε. The feasible
sample set has volume fraction at least β. By semialgebraic choice
choose the weights as functions of samples and parameters on this
set. Uniformity in the parameters matters for Part 2.

## A bounded derivative error for the lift

We use the following elementary consequence of definable choice and
cell decomposition. On a fixed bounded open box let E be a member of
a fixed definable family of sets of volume fraction at least β. Let R
be a finite vector of functions in a fixed definable family on E, with
each entry bounded in absolute value by ε. Then there is an interior
point where R and any specified finite list of auxiliary definable
functions on E are differentiable, and

    max |∂_j R_i| ≤ C₀ ε.

Indeed one may discard lower-dimensional cells to get differentiability
on open pieces. On almost every line parallel to a coordinate axis,
each component on these pieces has a uniformly bounded number of
monotone C¹ intervals. Use cylindrical decomposition with that coordinate
last, adapted also to the sign of the corresponding partial derivative.
Each interval contributes at most 2ε to the integral of the absolute
derivative, even if a function jumps between intervals. Integrate over
the other coordinates and sum over components and directions. Divide
by the positive lower bound on the volume of E to find a point.
For ε = 0 the derivatives vanish throughout the open pieces.
See Coste, [*An Introduction to O-minimal Geometry*](https://perso.univ-rennes1.fr/michel.coste/polyens/OMIN.pdf),
§2.2 and Theorems 3.1, 6.6 and 6.7.

Apply this to all the grid errors P(θ_a) − T(A_a,·), with the chosen
weights as auxiliary functions. Varying constants in the original
graphs enter as parameters of this one semialgebraic family. No
definability of the locally Lipschitz gates was used for this step.
Part 3 follows by first applying the same integral estimate to the
value errors on their good sets, with only the B derivatives needed.
By Markov's inequality a fraction at least α/2 has all B derivative
errors at most C₁ ε. The fixed family is essential for that application.

## Recovering local A coefficients

Work at the chosen interior sample point. Fix i and a line of grid
labels that vary only in i. For the edges whose head lacks A_i as
ancestor, the chosen weights are shared across that line. In the
m-dimensional block of sample variables x_{i1},…,x_{im}, let P₀ be
the orthogonal projection onto the common kernel of the derivatives
of these shared weights. There are at most h of them. Thus

    Σ_j (1 − (P₀)_{jj}) ≤ h.

At most 2h indices on this line can have (P₀)_{jj} < 1/2. Taking
the union over all i and lines excludes at most 2ph m^(p−1) labels.
Choose one remaining label a, **the same for all coordinates**.
For coordinate i on the line through a, set j = a_i and take
the sample direction

    ξ_i = P₀ e_j / (P₀)_{jj}

in that block, zero elsewhere. Its norm is at most √2, it varies A_a
by exactly e_i, and it does not vary any weight at a gate lacking A_i
as an ancestor. The derivative of the residual in this direction has
absolute entries at most √(2m) C₀ ε.

Set u_e(i) = D_{ξ_i} (θ_a)_e. By (2) the resulting tensor

    Σ_{paid e} u_e ⊗ v_e ⊗ w_{head(e)}

has coefficient error at most √(2m) C₀ ε from T and satisfies all
three routing requirements. The common grid point ensures v_e and
w_g are unchanged when i varies. This proves the theorem.

## A shorter exact proof

For Part 1 alone one can avoid the grid and definable selection.
Let K be the countable field generated over the rationals by the
finitely many affine coefficients and coefficients of T. At almost
every input, simultaneously for every i, the value A_i is
transcendental over the field K_i generated by K, B, the other A
coordinates and those θ_e whose head lacks A_i as ancestor. Indeed
with all coordinates except A_i fixed, the indicated θ_e are fixed
by the local rule, and K_i has only countably many real algebraic
elements over it. The exceptional conditions are measurable by
enumerating polynomials with coefficients given by rational expressions
in the generators. Apply Fubini and choose such a point on the
positive-measure success set where (1) holds and D_B F = T(A,·).

There is a field derivation δ_i of the field generated by K, A, B and all θ_e
taking A_i to 1 and killing K_i. Extend A_i to a transcendence basis
over K_i, take formal differentiation on that rational function field
and extend through the remaining algebraic generators. For a simple
algebraic generator z with minimal polynomial P the relation forces
δ_i z = −(δ_i P)(z)/P′(z), differentiating only the coefficients in
the numerator. This defines the derivation on the quotient since it
kills the relation, and P′(z) ≠ 0 in characteristic zero. Different
coordinates may use different bases. Apply δ_i to the **numerical**
identity P(θ) = T(A,·), now using P for the path polynomial again.
Formula (2) gives the required terms with u_e(i) = δ_i θ_e.
This step applies no chain rule to the original gate functions.

## The mesh consequence

For n by n real matrix multiplication use the single input and output
ports of MESH_DEPTH. Time is T₀ hops. A gate at time t receives data
only along paths of length at most t and can send them onwards at most
T₀ − t hops. The extracted terms therefore meet the routing budgets
with u = t and v = T₀ − t. Delete zero terms. This justifies the
coefficient interface to [MeshDepth.lean](https://github.com/theisegoria/nine-fourths/blob/044cd6d1bffa1399103b4a9d8b751a89c5bbfe94/lean/core/MeshDepth.lean)
for exact evaluation. In the approximate case it suffices for the
following argument to use sums of sufficiently small coefficient error
(< 1). Every desired coefficient is then still nonzero.

For any raw ports A_ik and B_lj, both are within T₀ of the common sink
C_ij by using their respective required products with B_kj and A_il.
The two terms witnessing the two paths can differ. Thus the raw
ports are at distance at most 2T₀, including k ≠ l. Every live term
uses both input legs. Choose an A ancestor of one live site and a B
ancestor of another. Both ancestry distances are at most T₀. Hence

    diameter of all live gate sites ≤ 4T₀.

The constant is tight for the distance argument. Place two rows of A
at −T₀ and +T₀ on a line, and two columns of B at the same respective
positions. Place C₁₁ at −2T₀, C₂₂ at +2T₀ and both other sinks at
zero. On side two the classical products can all occur at their sinks
after T₀ communication steps, with bounded local storage and bandwidth.
This measures hops, with local arithmetic at each arrival. It gives no
claim of tight slot count.

For an ordinary integer mesh in dimension d the bounding box has at
most (4T₀+1)^d sites. In dimension three, with ordinary nearest-neighbor
distance, one can replace this by the size of the ℓ¹ ball of radius
R = 2T₀,

    V₃(R) = 1 + 2R + 2R(R+1)(2R+1)/3.

This is the classical Manhattan anticode bound, see
[Etzion, citing Ahlswede and Blinovsky pp. 30–41](https://arxiv.org/pdf/1103.3933#page=4).
Here is a direct proof in dimension three. Map (x,y,z) to the four
signed sums with an even number of minus signs. The map is injective,
the four outputs sum to zero and they all have the same parity. Each
lies in an integer interval containing at most 2R+1 values, because
a signed sum changes by at most ℓ¹ distance. Denote by m_{iπ} the
counts in interval i of parity π. Count zero-sum quadruples for each
parity by integrating the product of the four exponential sums over
the unit circle with normalized measure. Hölder bounds this by the
product of their L⁴ norms. An arithmetic progression of m terms has
fourth moment

    H(m) = m² + 2 Σ_{k=1}^{m−1} k² = (2m³+m)/3

by counting pairs of equal differences. Summing over the two parities
and applying Hölder again gives the upper bound

    ∏_i ( H(m_{i0}) + H(m_{i1}) )^(1/4)
       ≤ H(R+1) + H(R) = V₃(R).

This bound is attained for diameter 2R as a statement about subsets of
the lattice, by counting the ℓ¹ ball. A periodic mesh need not admit
these coordinates. The original 3T₀ radius bound applies there with
the appropriate metric ball size.

With b paid gates per site over the whole run, the real matrix rank
is at most qb times the indicated volume. Use real Euclidean border
rank instead in Part 2 or 3. Both ranks are at least n^ω for n ≥ 2
where ω denotes the exact real bilinear-rank exponent. For clarity,
the border bound follows even without converting limits to formal
degenerations. Fix n and take the k-th tensor powers of a convergent
sequence of rank-r approximants. They lie in the symmetric power of
a fixed D-dimensional tensor space. Their span has dimension at most
binomial(D+k−1,k), is closed, and contains the limit. A basis can be
chosen among the approximating powers, each of rank at most r^k.
Since the limit gives multiplication of side n^k, its exact rank
is at most binomial(D+k−1,k) r^k. Padding to these sizes and sending
k to infinity proves n^ω ≤ r.

At O(1) registers and operations per round per site, all n² A entries
must occupy a ball of radius 2T₀ about a B port. If q is bounded and
the number of paid gates per site is also O(n^λ) over the run, then

    n² ≲ (1+T₀)^d,
    n^ω ≲ (1+T₀)^d min(1+T₀,n^λ).

The upper constructions in MESH_DEPTH use only affine operations and
binary products. Thus the optimal infimal depth exponent remains

    max{ 2/d, ω/(d+1), (ω−λ)/d }

when allowing locally Lipschitz scalar gates of bounded arity q ≥ 2
and charging **all** non-affine gates. The lower bound for Part 2 or 3
requires the stated refinements for each n with fixed graph and budgets
at that n. If there are only finitely many graph choices at each n,
pass to a subsequence. For d = 3 and ω = 9/4 the dedicated exponent
is 3/4 and the fully reusable exponent 2/3. The rank exponent and any
identification of a cutoff with a physical clock are separate inputs.

## Why the Jacobian conclusion can stop at border rank

Even with two unary squares and otherwise affine operations on a
fixed graph, h = 2 in Part 2 need not imply exact rank at most two.
Use

    T(a,b) = (a₂ b₁ + a₁ b₂, a₁ b₁).

Its two output slices are the off-diagonal exchange matrix and the
first coordinate projector. Their linear combinations have determinant
minus the square of the coefficient of the exchange. Thus the slice
plane contains only one rank-one line. Two rank-one generators would
have to span that plane, an impossibility. The displayed formula gives
three terms, so the exact rank is three.

For t > 0 use the two values s = 0,t in

    G_s = (a₁ + s a₂ + t(b₁+s b₂))²/(2t),
    F_t = ((G_t−G_0)/t, G_0).

For the Jacobian in b, the second row is (a₁+t b₁,0). With
h_t = a₂ + t b₂, the first row is
(h_t, a₁ + t b₁ + t h_t). These converge uniformly on each fixed
box to D_b T. The values need not converge. In particular the last
output at b = 0 grows as a₁²/(2t). The mixed part alone gives a
two-term rank approximation with first coordinate error t a₂ b₂.
This distinguishes the exact and border conclusions at the same
number of paid incoming edges.

## What value accuracy alone permits

For each fixed n, on independent uniform entries in [0,1], arbitrary
smooth real gates can approximate the matrix product in every finite
L^p norm to arbitrary accuracy at depth O(n^(2/d)) with a fixed
graph, O(1) paid gates per site and bounded local storage. This uses
unbounded precision, steepness and description complexity.

Lay out one register per input entry on a cube of side O(n^(2/d))
and one output per designated site. Round each scalar to one of m
digits using a smooth staircase constant outside tiny neighborhoods
of the bin boundaries. Multiply by distinct powers of m and sum by
affine operations to obtain one real code. Reduce and broadcast along
each axis in turn. This costs O(n^(2/d)) steps with constant buffers.
At each output apply one unary smooth gate that on each integer code
returns the corresponding rounded matrix entry. Use pairwise disjoint
smooth bumps of height at most n at those integers, chosen constant
near each center. All outputs stay in [0,n].

Off the transitions, the error in each matrix product entry is at most 2n/m.
The union of the transitions can have arbitrarily small measure.
For example a total transition measure at most m^(−2) per input gives
a union bound 2n²/m². Yet D_B F vanishes off that union and cannot
approach T(A,·) on sets of fixed positive measure. The gate format
changes as m grows, violating the fixed-family hypothesis of Part 3.
This counterexample uses a fixed scalar graph and changing gate functions.
It claims no such cost for polynomial evaluation charged by arithmetic
operations. Allowing arbitrary discontinuous gates goes further. An
injection of two reals into one with coordinate decoders gives exact
gather and broadcast by concatenating bounded-arity codes on a bounded
degree spanning tree of depth O(n^(2/d)), then using one decoder per
output. These gates fall outside Part 1.

There is a complementary compactness test for value accuracy. Suppose
each gate is globally Lipschitz and the **sum of absolute path gains** to
each output stays bounded during refinement. Use the gate Lipschitz
constant in the sup norm as a bound per incoming edge and absolute
coefficients for affine edges. For an input set its gain to one.
For each other wire set its gain to the sum over incoming edges of
edge bound times predecessor gain. After subtracting the wire value
at a fixed base input, divide by its gain. A zero-gain wire is constant
and can be replaced by zero in these centered coordinates. Every
rescaled local map fixes zero and is 1-Lipschitz, since the normalized
incoming bounds sum to one. Their restrictions to a compact
box containing all normalized wire ranges in its interior admit a common uniformly
convergent subsequence by Arzelà–Ascoli. Affine wires remain affine.
The output offsets are bounded by success at even one input per
refinement and bounded output gains. Undo their rescaling with the
limiting constants. This yields a locally Lipschitz circuit with the
same graph, up to free affine boundary operations. The limit agrees
with T on a set of fraction at least α, by continuity from above of
measure applied to shrinking error thresholds. Hence Part 1 gives an
**exact** routed rank bound. When the rescaling used an input shift,
undo it locally at the input ports. Bounded output Lipschitz constants
alone do not supply the assumed path bound.

## Scope and checks

The [rational two-jet argument](RATIONAL_PRODUCT_FORM.md) and
[formal rational bilinearization](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/lean/mathlib/Unification/OmegaNetworks/RationalCircuit.lean#L235-L293)
give the related rank extraction for rational programs. The present
result tracks the gate location, assumes real inputs and obtains
local terms for general locally Lipschitz gates using only the first
wire derivatives. The approximate statement uses a separate finite
grid argument. The arguments in this note are written proofs. The
[mesh Lean module](https://github.com/theisegoria/nine-fourths/blob/044cd6d1bffa1399103b4a9d8b751a89c5bbfe94/lean/core/MeshDepth.lean) checks the exact coefficient and counting consequences
of routing under its own explicit hypotheses. No attribution of
historical priority is intended.

Run `python3 -B checks/verify_mesh_gates.py` from the repository root.
The rational tests check shared path sums, a singular gate image,
the sample kernel directions, a rank-three Jacobian limit, the lattice counts,
as well as the value counterexample on finite grids. They do not certify
the measure, definable selection or limiting steps.
