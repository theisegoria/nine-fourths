# Recovering the triangle from unindexed character lists

[Nine Fourths #415](https://github.com/todd866/nine-fourths/issues/415)
asks where the three wires come from. Here is one sufficient and
necessary condition on the **pairwise projections** of Haar support.
The input consists of three frequency lists, with no pair labels,
partition into prime blocks, or prescribed support size.

Let A, B, C be finite nonempty sets in a torsion-free abelian group.
Frequencies must be distinct within each list. The same frequency
may occur in different lists. Use the support

    H = {(a,b,c) in A × B × C  |  a + b + c = 0}.

For characters of the prime torus, frequencies are finitely supported
integer vectors on primes. By [primeChar_add](../lean/mathlib/Unification/PrimeDuality.lean#L97)
and [integral_primeChar](../lean/mathlib/Unification/PrimeCollapse.lean#L123)
the Haar mean of the product of the three characters is exactly 1 on H
and 0 elsewhere. Assume **activity** throughout, meaning each frequency
participates in at least one supported triple.

For each ordered pair of lists X,Y project H onto X × Y. Write N_Y(x)
for the set of neighbors of x and r_XY for the number of **distinct
rows** N_Y(x) as x ranges over X. These counts do not use any ordering
of the input.

**Theorem.** The six directed counts satisfy

    r_AB r_AC r_BA r_BC r_CA r_CB ≥ |A| |B| |C|.

Equality holds exactly when one can label the three lists bijectively as

    A = {aᵢⱼ},   B = {bⱼₖ},   C = {cₖᵢ}

on full Cartesian products I × J, J × K, K × I so that the supported
triples are precisely (aᵢⱼ,bⱼₖ,cₖᵢ). In fact, at equality the frequencies
themselves take the form

    aᵢⱼ = uᵢ − vⱼ,    bⱼₖ = vⱼ − wₖ,    cₖᵢ = wₖ − uᵢ.

When all three lists have size n², the sum of the six counts is at
least 6n by AM–GM. Equality is equivalent to
[`triangleWireTensor n`](../lean/mathlib/Unification/TripodRecord.lean#L132-L138)
up to independent relabelings. Indeed the product sizes force
|I| = |J| = |K| = n, and that triangle has n distinct rows in
each projection. This includes n = 1.

## Proof and reconstruction

Use a translation-invariant total order on the subgroup generated
by the three lists. It exists since a finitely generated torsion-free
abelian group is free abelian, so one can take lexicographic order.
A nonempty finite set has no nonzero translation stabilizer, as seen
from its minimum.

For each a we have N_C(a) = −a − N_B(a). The pair of neighborhoods
therefore determines a. Hence r_AB r_AC ≥ |A|. Apply the same
argument to B and C and multiply. Equality makes all three pair maps
bijective. In particular **each list has constant support degree**.
For example every B-neighborhood at A co-occurs with every
C-neighborhood there, and the two sizes agree wherever they co-occur.
The size is the support degree because a,b determine c.

Index the distinct B-neighborhoods at A by j and call them Sⱼ, and
the C-neighborhoods at A by i and call them Tᵢ. There is a unique
aᵢⱼ for each pair, with

    Tᵢ = −aᵢⱼ − Sⱼ.

Fix anchors i₀,j₀. Put P = Sⱼ₀. Comparing at i₀ gives Sⱼ = vⱼ + P
where vⱼ = aᵢ₀ⱼ₀ − aᵢ₀ⱼ. Comparing at j₀ gives Tᵢ = −uᵢ − P
where uᵢ = aᵢⱼ₀. The trivial stabilizer of −P gives aᵢⱼ = uᵢ − vⱼ.

The translates Sⱼ cover B by activity. The support degree of b is
|I| times the number of Sⱼ containing it, by the full array of aᵢⱼ.
That number is constant by regularity at B. The smallest element of
B occurs in only one translate, the one with the smallest vⱼ, since
the vⱼ are distinct. So the translates are disjoint. The same argument
at C makes the Tᵢ disjoint.

Enumerate P as {−wₖ}. Then bⱼₖ = vⱼ − wₖ and cₖᵢ = wₖ − uᵢ give
bijections. The neighbors of aᵢⱼ in B are precisely the bⱼₖ, and each
has unique completion −aᵢⱼ − bⱼₖ = cₖᵢ. This recovers the entire support.
Conversely, in a fully wired array the projections from A have |J| and
|I| distinct rows, whose product is |A|, and likewise at B and C.

In particular the wires can be identified from the projections alone.
The A,B projection is a disjoint union of complete bipartite graphs
indexed by j. Its components recover J, and the other two projections
recover K and I. With these labels fixed, two frequency factorizations
differ only by a common translation, since equality of all differences
across the three lists makes the shifts equal at all vertices.

## Scope and failure cases

* Equality can be attained without disjoint prime blocks. At any n ≥ 1
  use integer multiples of one prime coordinate with uᵢ = i, vⱼ = nj,
  wₖ = n²k, the indices running from 0 to n−1. The sums i + nj + n²k
  are unique by radix expansion, so cancellation gives exactly the wires.
* Without activity, take each list to be {0,1,2,3} in the integers.
  Only (0,0,0) survives. Every projection has two row types, meeting
  the numerical equality for n = 2. With torsion, take each list to
  be the whole cyclic group of order four. All frequencies are active
  but every count is 1 and even the lower bound fails.
* Tightness at just one list need not suffice. In ℤ² put Q = {0,…,5},
  R = {0,3,6} and take

      A = (−Q) × (−Q),   B = (Q+R) × R,   C = (−R) × (Q−R).

  All three lists have size 36. For a = (−j,−i) all completions are
  b = (j+x,y), c = (−x,i−y) with x,y in R, as one sees first from
  the first coordinate of c and the second of b. All labels are active,
  and r_AB = r_AC = 6. Yet there are 36 · 9 = 324 supported triples,
  exceeding the balanced triangle's 216.
* For a different sufficient test in the balanced case, assume only
  r_AB = r_AC = n and |H| = n³ in addition to the standing assumptions.
  Then the proof at A still gives the full array and common neighborhood
  size |P| = n. Each union of n translates covers n² elements so must
  already be disjoint. This replaces regularity at B and C.

Thus minimal projected diversity forces the wiring in this model. A
dynamical reason that the lists are active and attain the minimum
remains an additional requirement. No growth law or physical mechanism
is deduced from Haar averaging alone.

## Reproduction

Run `python3 -B checks/verify_triangle_neighborhoods.py` from the repo
root. The standard-library checker compares the equality criterion to
a separate reconstruction from bipartite components, tests the
frequency differences, enumerates small integer sets, and checks
the examples. These are exact finite checks of a written proof.
