# Sharp stability for triangle phases

This extends the [anchored recovery proof](https://github.com/theisegoria/nine-fourths/blob/488fa6fb3b2fe4656e022c6a0cb2be83d48c5d3a/contrib/workshop/lean/mathlib/Unification/TrianglePhases.lean#L76-L100)
for [#415](https://github.com/todd866/nine-fourths/issues/415). The target is
[triangleWireTensor](https://github.com/todd866/workshop/blob/dd89ff7b1537c5123b92a3b954649188736da953/lean/mathlib/Unification/TripodRecord.lean#L132-L138).
This is a written proof. Run `python3 -B checks/verify_triangle_stability.py`
from the Workshop root for independent exact checks.

## Two sharp bounds

Take measurable unit complex arrays A, B, C on the same probability space.
Write D(i,j,k) = A(i,j) B(j,k) C(k,i). Fix one anchor o. Suppose every D
with at least one index o satisfies Re E D ≥ 1 − ε, with 0 ≤ ε ≤ 2.
Put α = arccos(1 − ε). No independence is required.

* Every matched triple satisfies
  **1 − Re E D ≤ 1 − cos(min(7α, π)) ≤ 49ε**.
  The first bound is attained at every ε for n ≥ 2.
* Reconstruct vertex phases below. If the expected joint product ratio
  for a particular off-wire entry has modulus at most η in [0,1], the
  actual entry has modulus at most **cos(max(0, arccos η − 7α))**.
  In particular, orthogonal joint products give **sin(min(7α, π/2))**.
  The bound for each η is attained at every ε for n ≥ 2. At η = 0
  the example has all joint products orthogonal.

These are population means under a common law. They require no specific
flow or time window. The deficit measures the real part. A phase of
constant modulus one can have a nonzero deficit.

## Proof

For unit phase functions use the angle
d(F,G) = arccos Re E(F conjugate(G)). This is the unit-sphere angle
in real L², modulo equality almost everywhere. For angles a and b to
a common unit vector, projecting onto that vector and applying
Cauchy–Schwarz to the two remainders bounds the mutual inner product
below by cos a cos b − sin a sin b. This proves the triangle inequality
when a+b ≤ π, and otherwise it is automatic. Multiplication by the same
phase and simultaneous conjugation are isometries. Thus angles to 1
add as an upper bound for a product, including inverse factors.

The alternating product around each cube cancels edge by edge. In detail,

    D(i,j,k) = D(i,j,o) D(o,j,k) D(i,o,k) D(o,o,o)
               / (D(o,j,o) D(i,o,o) D(o,o,k)).

This gives the first angular bound. Also
‖D−1‖₂² = 2(1−Re E D). Telescoping the seven factors and using the
L² triangle inequality gives the linear bound 49ε for the deficit.
Equivalently the sharp envelope is ≤ 49ε by the same chord inequality
for seven equal angles capped at π.

Use the original recovery formulas

    u(i) = 1/C(o,i),   v(j) = B(j,o),   w(k) = C(k,o) u(o).

Divide each observed edge by its reconstructed quotient. Direct cancellation gives

    A(i,s) / (u(i)/v(s)) = D(i,s,o),
    B(j,t) / (v(j)/w(t)) = D(o,j,t) / D(o,j,o),
    C(k,r) / (w(k)/u(r)) = D(r,o,k) D(o,o,o) / (D(r,o,o) D(o,o,k)).

Consequently the product F on these three edges is within angle 7α of
G = u(i)v(j)w(k) / (u(r)v(s)w(t)). For a unit constant z in the direction
of E F (arbitrary if zero), d(G,z) ≥ arccos η while d(F,z) = arccos |E F|.
The reverse triangle inequality gives the second bound. Each of the seven
angles may instead be bounded separately for unequal errors, cancelling
repeated factors first.

## Equality examples

Write x, y, z for the indicators that i, j, k differ from o.
Let σ be a fair sign and q = exp(i σ θ). Take

    a(i,j) = q^(1 − 2x − 2y + 4xy),
    b(j,k) = q^(−2z + 4yz),
    c(k,i) = q^(4zx).

The exponent of abc is 1, −1, 1, 7 as the number of nonanchor labels
runs from zero to three. Thus all tested means are cos θ. Taking
θ = min(α, π/7) attains the first bound. As θ tends to zero the deficit
ratio tends to 49. This example also works if the hypothesis is strengthened
to |1 − E D| ≤ ε.

For the second example take labels 0 (anchor) and 1. Put β = arccos η
and θ = min(α, β/7). Take another independent fair sign τ. Multiply
a,b,c by U(i)/V(j), V(j)/W(k), W(k)/U(i), respectively, where

    U(0) = τ exp(−i σ β),    U(1) = 1,
    V(0) = 1,                V(1) = τ.

Take all remaining U, V and W to be independent fair signs independent
of σ and τ. The matched products are unchanged. Since c(0,i) = b(j,0)
= c(k,0) = 1, reconstruction gives U,V,W up to the common pointwise
factor 1/W(0). This cancels in joint ratios.

Among the four U(i)V(j) products on these two labels, the values are
τ exp(−i σ β), exp(−i σ β), 1 and τ. For distinct pairs, the mean
of their ratio is zero or cos β. A differing extra label or a differing W
index gives zero by an independent sign. With equal extra labels the
common factors cancel, and distinct remaining single labels are
orthogonal. Thus every off-diagonal joint correlation has magnitude
at most η, including exact orthogonality when η = 0.

Use edges (0,0), (1,1), (1,1). Their residual exponents are 1, 2 and 4.
The joint ratio is exp(−i σ β), so the observed product has mean
cos(β − 7θ). This attains the stated bound, including the plateau at 1.
Hence a uniform linear bound in ε for off-wire leakage is impossible
even with exact orthogonality of the reconstructed products. Without
orthogonality, constant edges already give leakage one at zero error.

The geometry of the three edge arrays is assumed throughout. No tensor
rank or physical scaling law follows from the stability estimates alone.
