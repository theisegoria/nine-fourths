# Certifying all triangle entries from exact means

For the observable in [Workshop #7](https://github.com/todd866/workshop/issues/7),
testing the matched means does not test the off-wire zeros. The two costs
add, even if each query can depend on earlier answers.

Let the three vertex sets have positive sizes a, b, c. On one probability
space take arbitrary measurable circle-valued edge arrays A, B, C. One
query returns the exact complex number

    E[A(i,j) B(j′,k) C(k′,i′)].

The target is 1 when i = i′, j = j′ and k = k′, and 0 otherwise. At
a = b = c = n this is
[`triangleWireTensor`](../lean/mathlib/Unification/TripodRecord.lean#L132-L138).
Define

    K = abc − (a−1)(b−1)(c−1)
    h(s) = 1 + s(s−1)
    L = (h(a) h(b) h(c) − 1) / 2.

**The minimum worst-case number of queries for an exact decision is K + L.**
At n = 2 this is 7 + 13 = 20 of 64 entries. At n = 3 it is 19 + 171 = 190
of 729. With all matched means promised correct, the answer is L.

More precisely, a set of tests forces the whole tensor exactly when both
of the following hold.

1. The matched rows defined below generate the integer lattice ℤ^K.
2. The off-wire tests meet each of the L difference classes defined below.

The proof is self-contained. The [earlier Lean module](https://github.com/theisegoria/nine-fourths/blob/488fa6fb3b2fe4656e022c6a0cb2be83d48c5d3a/contrib/workshop/lean/mathlib/Unification/TrianglePhases.lean)
checks the square matched frame and factorization. The classification and
total count here are written results.

## Matched rows

Write D(i,j,k) = A(i,j) B(j,k) C(k,i). A matched mean of 1 forces
D = 1 almost surely since E|D−1|² = 2 − 2 Re E D. There are only
finitely many triples, so all such equalities hold on a common full set.

Choose an anchor 0 in each vertex set. The K triples with at least one
zero give coordinates f for D. Every assignment of phases to these
coordinates is possible. For example take

    A(i,j) = f(i,j,0)
    B(j,k) = f(0,j,k) / f(0,j,0)
    C(k,i) = f(i,0,k) f(0,0,0) / (f(i,0,0) f(0,0,k)).

For any original edge arrays the same product identity holds by cancellation,

    D(i,j,k) = f(i,j,0) f(0,j,k) f(i,0,k) f(0,0,0)
               / (f(i,0,0) f(0,j,0) f(0,0,k)).

The exponents on the right, adding repeated positions, form the matched
row. Anchor rows are coordinate vectors. If the tested rows generate ℤ^K,
integer products and inverses recover every coordinate as 1 almost surely.

Conversely, if the generated subgroup is proper, its nonzero finitely
generated abelian quotient admits a nontrivial character into the circle.
Indeed a free summand can map onto the signs and a nontrivial cyclic
summand onto roots of unity. Use the images of the coordinate vectors as
f in the construction above. All queried matched products are 1 but some
anchor product differs. To pass **every** off-wire test too, multiply
A, B, C respectively by

    uᵢ / vⱼ,    vⱼ / wₖ,    wₖ / uᵢ

using independent uniform cube roots for every vertex label. This keeps
all matched products unchanged. Every other product contains at least
one uncancelled independent factor of mean zero.

In particular K rows are necessary and the anchor frame attains K.
Full rational rank alone is insufficient. For n = 3 encode a triple
as the three digits ijk. Test all matched triples except

    002  011  020  100  111  122  201  210.

The resulting 19 rows have absolute determinant 2. Setting exactly the
five anchor phases 002, 020, 100, 201, 210 to −1 and the others to 1
passes those rows while seven matched products fail.

## Off-wire classes

When all D equal 1 almost surely the arrays factor as the displayed
vertex ratios. Take uᵢ = 1/C(0,i), vⱼ = B(j,0), wₖ = C(k,0) u₀.
The equations D(i,j,0) = D(0,j,k) = D(i,0,k) = 1 give the three
factorizations, in that order.

Each product then has exponent vector

    d = (eᵢ − eᵢ′, eⱼ′ − eⱼ, eₖ′ − eₖ)

in separate vertex blocks, with e denoting coordinate vectors. A block
of size s has h(s) possibilities since all equal pairs give zero. Apart
from the matched vector 0, each class {d,−d} has size two. The two
orientations give conjugate means. One test per class therefore suffices.

To see necessity, let {d,−d} be a missed class. Choose a uniform vector
x in the hyperplane d·x = 0 over the field of three elements and use
vertex phases exp(2πi xᵣ/3) for the ratios. The mean for vector e is 1
if e lies in the span of d modulo 3, and 0 otherwise. In the second case
a translation inside the hyperplane multiplies the mean by a nontrivial
cube root. Each exponent coordinate lies in {−1,0,1}, so reduction
modulo 3 identifies no two such vectors and that span contains exactly
0, d, −d among the possible vectors. Thus all matched tests and all
other classes pass. This finite witness works even for a missing
class containing just one nonzero vertex block.

## Adaptivity and random decisions

On the correct transcript, realized for example by independent uniform
vertex phases, a deterministic adaptive tester must take a sufficient
set. Otherwise one of the preceding incorrect inputs gives exactly
that transcript and hence the same decision. The upper bound is fixed
in advance. Zero-error randomization cannot help either. There are
finitely many insufficient sets, so fix one witness for each. Almost
every random seed is correct simultaneously on this finite family and
the correct input, and must make at least K + L queries there on the
correct input.

Under the promise that all matched means are correct, suppose L > 0 and
at most m ≤ L exact queries are allowed. The minimum worst-case two-sided
error probability is

    (L − m) / (2L − m).

Indeed if the correct transcript is rejected with probability q, on
each accepting seed at least L − m of the L single-class witnesses
also pass. Some witness is accepted with probability at least
(1−q)(1−m/L). Balance this against q. For equality, test m distinct
uniformly chosen classes, reject any failure and otherwise reject
with the balancing probability q. Every incorrect input has at least
one failing class. With perfect acceptance required on the target, the
same argument gives worst miss probability 1−m/L.

These counts concern individual exact entries. A sample, a linear
combination of entries or a model with prescribed independent vertex
families is a different observation rule. The indexing and unit modulus
are hypotheses. No fold dynamics or tensor rank exponent follows from
the query count.

## Reproduction

Run `python3 -B checks/verify_triangle_entry_tests.py` from the repository
root. The standard-library checker expands the rows against edge variables,
counts rectangular difference classes, verifies the determinant and sign
witness, and averages actual edge products over ternary hyperplanes at
size two. It also checks the randomized counting identity for all budgets
at that size. These finite checks illustrate the proof above.
