# Triangle recognition by the ranks of pairwise projections

Take three nonempty finite sets A,B,C in a torsion-free abelian group
and the support H of a+b+c=0. Every label must appear in a supported
triple. For prime frequencies this is the Haar support described in
[the neighborhood test](TRIANGLE_NEIGHBORHOODS.md).

Let P_AB have rows indexed by A, columns by B, and entry 1 if
−a−b belongs to C and 0 otherwise. Define P_BC and P_CA cyclically.
Let p,q,r be their **ordinary matrix ranks** over any field. These
are projections of support. In the square triangle each has rank n,
whereas flattening the tensor along a site gives rank n².

**Theorem.** We have

    |A| ≤ pr,    |B| ≤ pq,    |C| ≤ qr.

Thus pqr ≥ √(|A| |B| |C|). Equality holds exactly for rectangular
triangle wiring up to independent relabelings. In particular, for
three sets of size n²,

    p + q + r ≥ 3n

with equality exactly for
[`triangleWireTensor n`](../lean/mathlib/Unification/TripodRecord.lean#L132-L138)
up to independent relabelings. Apply AM–GM, observing that equality
in the product forces p=q=r=n in the square case. The input needs no edge indices.

## Proof

Choose a translation-invariant order on the finitely generated free
abelian group spanned by the sets. For a∈A write Sₐ=N_B(a), Tₐ=N_C(a)
for the two support neighborhoods. Since Tₐ=−a−Sₐ, the pair

    x = min Sₐ,    y = max Tₐ

determines a by x+y=−a. There are at most p distinct x, since rows
with distinct first nonzero positions are independent. Similarly
there are at most r distinct y by using the last nonzero positions
on P_CA transposed. This gives |A|≤pr. The two other bounds follow by
cycling. Reversing the order gives another pair of estimates.

Suppose pqr = √(|A| |B| |C|), so all three bounds hold with equality.
The pairs (x,y) fill the entire product of their value sets exactly
once, and likewise for (max Sₐ, min Tₐ). In particular the minima
of Sₐ have p distinct values, each attained r times, and the same
holds for its maxima.

**Endpoint lemma.** In a p-dimensional row space the set X of
possible first nonzero positions of all nonzero vectors has size
at most p by independence. Likewise the set X′ of last positions
has size at most p. Both sizes here equal p by the actual rows.
For x∈X let f(x) be the least possible last position for any vector
starting at x. This minimum is attained since only finitely many
positions are available. The map f is a bijection onto X′. Indeed if two
starts x₁<x₂ had the same optimal end, subtract a suitable multiple
of the second vector from the first to cancel that end. The divisor
is the nonzero end entry of the second vector in the chosen field.
This keeps the start x₁, contradicting its optimality.

Every actual Sₐ has max Sₐ ≥ f(min Sₐ). Each side lists every element
of X′ exactly r times as a varies. Summing their ordinal positions
shows equality for every row. By the same argument in the reverse
order on Tₐ there is a function g with min Tₐ = g(max Tₐ).

**Widths.** Thus f(x)−x = y−g(y) because Sₐ and Tₐ are reflections
of one another up to translation. All pairs (x,y) occur, so this
width is constant. In particular f is strictly increasing.
If two distinct rows start at the same x, subtract them. Both have
first entry 1 and last position f(x). Their difference starts later
but ends at or before f(x), contradicting strict increase and the
definition of f. Thus P_AB has just p distinct rows. The same
argument in every direction gives p,p,q,q,r,r distinct rows in the
six directed projections. Their product equals |A| |B| |C|, which
forces rectangular triangle wiring by the
[reconstruction proof](TRIANGLE_NEIGHBORHOODS.md#proof-and-reconstruction).
The components of each projected bipartite graph give the wire
labels. The frequencies become differences of vertex frequencies.

Conversely, for lists indexed by I×J, J×K, K×I with exact wires,
P_AB consists of |J| disjoint nonempty all-ones blocks and zeros
elsewhere. Its rank is |J| in every field. The other two ranks are
|K|, |I|, giving equality. This also covers singleton sets.

## Field dependence away from equality

For A={−2,−1,0}, B={−2,0,1}, C={0,1,2}, the C by A projection
in increasing order is

    0 1 1
    1 1 0
    1 0 1

with determinant −2. Its rank is 2 in characteristic two and 3
otherwise. Both products are strictly above the lower bound.
Counting endpoint positions without matrix ranks can also fail.
For A={−3,−2,0,1} and B=C={−2,−1,1,2}, every directed projection
has two possible minima and two possible maxima but there are nine
supported triples rather than eight. The proof above needs the bound
on the entire row space, including differences of rows.

This theorem detects a specified support structure and does not
derive a physical selection rule or a tensor rank exponent.

## Checks

Run `python3 -B checks/verify_triangle_projection_rank.py` from the
repository root alongside `checks/verify_triangle_neighborhoods.py`.
The checker compares exact ranks over the rationals and prime fields
with independent reconstruction from bipartite components. This is
a written theorem with finite regression tests.
