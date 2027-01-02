# Stability of the triangle from nearly minimal projected rows

Retain the [unindexed Haar support model](TRIANGLE_NEIGHBORHOODS.md).
All three frequency sets are active, with size n² for n≥1.
Let E be the sum of the six
directed row counts minus 6n. Let D be the minimum number of support
entries changed to become the balanced triangle, over independent
permutations of the three lists. Put F = max(0, |H| − n³).

For 0 ≤ E ≤ n/100 the bounds are

    |H| ≥ n³ − 13 E n²,
    F ≤ D ≤ 118 E n² + 13 F.

In particular if E=o(n), then D=o(n³) iff |H|=n³+o(n³).
This criterion is automatic when a single list has constant support
degree. The proof does not establish that F must be small in general.

## Pair counts and dominant component

Write p,q,r for the incidence ranks of the three projections. Their
pairwise products are ≥n² by the [rank result](TRIANGLE_PROJECTION_RANK.md).
Their sum is at least 3n and at most 3n + E/2. If the minimum, say p,
is below n then q,r ≥ n²/p ≥ 2n−p. Thus each rank is at least
n−E/2. Each rank is at most n+E/2 since the other two sum to
at least 2n by their product. Every directed count is at least
the corresponding rank. The six nonnegative gaps sum to at most E.
Thus all directed counts lie in [n−E,n+2E].

At A form a bipartite graph between the two kinds of neighborhood,
with an edge for each a realizing that pair. It is simple by the
[neighborhood reconstruction](TRIANGLE_NEIGHBORHOODS.md#proof-and-reconstruction).
At most (n+2E)²−n² ≤ 5En edges are missing in the full rectangle.
Some left vertex misses at most 6E right vertices, so has degree
at least n−7E. Its component contains ≥n−7E right vertices,
so each left vertex outside misses ≥n−7E right vertices, giving
≤6E outside left vertices. Thus this component has sides I,J with

    n−7E ≤ |I|, |J| ≤ n+2E,

and all other components together have ≤36E² edges, since each
side has ≤6E outside vertices. Label the
component's edges by Ω⊆I×J.

Starting at any B-neighborhood P in that component and propagating
N_C(a)=−a−N_B(a) along its paths, every B-neighborhood there is
a translate vⱼ+P and every C-neighborhood is −uᵢ−P. The shifts
are unique since finite sets have trivial translation stabilizer.
Consequently the labels in Ω have frequencies aᵢⱼ=uᵢ−vⱼ and
common degree d=|P|. For every (i,j)∈Ω and w∈−P all the triples

    (aᵢⱼ, vⱼ−w, w−uᵢ)

are in H.

## Why the unions cover nearly all labels

Consider the first element of each vⱼ+P in a translation-invariant
order. These |J| elements have distinct A-neighborhoods. Indeed
the first element of an earlier translate cannot belong to any
later translate, and the later translate occurs on some edge of Ω.
At most 9E reverse row types are unrepresented. Each such type
has at most n+2E elements since their C-neighborhoods must differ.
The union of our translates is a union of complete reverse types.
Thus it misses at most 10En elements of B. The same argument
applies at C.

In particular d ≥ (n²−10En)/(n+2E) ≥ n−12E. Multiplying by
|Ω|≥n²−36E² gives the stated lower bound. In the other direction,

    d ≤ (n³+F)/(n²−36E²) ≤ n+E+2F/n².

If A is regular, d≤n+2E without using F. Take the least a in A.
No two different b,b′ in its B-neighborhood have the same
C-neighborhood. Otherwise b′>b could be completed with −a−b,
requiring the smaller A label a+b−b′. This bounds d by the
B-to-C row count and gives F≤2En². Likewise for either other side.

## Editing to a triangle

The map from J×(−P) to B by (j,w)↦vⱼ−w has at most

    (n+2E)(n+E+2F/n²) − n² + 10En ≤ 14En + 3F/n

duplicates beyond one position per value. The same holds for
(−P)×I to C. Trim I,J,−P to at most n elements each, append
fresh unused indices up to n, and keep exactly one preimage per
represented value in each retained map. At A, keep all the retained Ω positions,
whose labels are already distinct. Extend the three partial injections
to bijections into A,B,C by filling unused positions arbitrarily.

The resulting triangle shares with H every triple from retained
indices whose three positions were kept. The number of missing
triples is at most

    (7E + 7E + 12E)n² + 5En² + 2n(14En+3F/n)
    = 59En² + 6F.

Here a padded index loses at most n² triples, a missing Ω position
at most n and a discarded duplicate at most n. The symmetric difference
is at most twice this bound plus F, proving the estimate. The lower
bound F≤D follows from the support sizes.

## Distance estimates for a family with small positive excess

Take any positive integers s,t with s²+t²=n² and use two disjoint
triangles of sides s,t. These are realized by independent radix
examples with an extra frequency coordinate. For the first triangle
use tags (0,0,0) on A,B,C respectively, and for the second (1,1,−2).
Only within-component triples have zero tag sum. The row excess is
E=6(s+t−n), and the support has size s³+t³. A relabeling
can always embed the larger triangle, say s≥t, by using the first s labels in each vertex set
then completing the three bijections. Thus

    n³−s³−t³ ≤ D ≤ n³−s³+t³.

Taking s=m²−1, t=2m, n=m²+1 for m→∞ gives E=12(m−1) and
D∼6m⁴, of order E²n. This example does not show that the linear
upper bound is sharp. It shows why a conclusion of exact wiring
from E=o(n) would fail even for F=0.

## Checks and limits

Run `python3 -B checks/verify_triangle_near_equality.py` from the
repository root with the neighborhood checker alongside it.
The script constructs a relabeling by the proof, compares support
sets directly on small inputs and checks larger arithmetic examples
without building their full tables. The small examples also exercise
the construction outside the theorem's small-excess regime, with
no general bound asserted there.

These are tests of a written argument. Neither a mechanism minimizing
the row count nor a general upper bound for |H| is assumed to follow
from Haar averaging.
