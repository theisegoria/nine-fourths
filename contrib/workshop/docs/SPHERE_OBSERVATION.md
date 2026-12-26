# Recovering spherical vorticity without observing its initial value

For [#202](https://github.com/todd866/nine-fourths/issues/202) use the
[Hoppe–Yau convention](https://github.com/todd866/workshop/blob/dd89ff7b1537c5123b92a3b954649188736da953/note/note.tex#L92-L114).
Given successive matrix derivatives W′ through W⁽ʳ⁾ at one time,
the following orders suffice to recover a generic traceless
skew-Hermitian state uniquely among **all** states. In particular no
initial angular momentum measurement is needed.

| N | Sufficient order r | Evidence |
|---|---:|---|
| 4 | 4 | exact rational rank |
| 5–8 | 3 | exact rational rank |
| every N ≥ 5 | 7 | uniform argument below |

These are upper bounds. Generic means outside a proper algebraic
subset of states. The reconstruction also works after complexification.
At N = 3 velocity and acceleration generically recover spin alone,
and even a complete velocity history cannot recover the whole state.
At N = 2 the field vanishes.

## Linear reconstruction

Write Q(W) = [L⁻¹W,W], J(Y)H = [L⁻¹Y,H]+[L⁻¹H,Y] and Wₖ = W⁽ᵏ⁾.
The [torus observation identity](TORUS_OBSERVATION.md) extends to

    J(Wₖ) W = Wₖ₊₁ − ½ Σ_{i=1,…,k−1} binom(k,i) J(Wᵢ) Wₖ₋ᵢ.

This is Leibniz applied to W′ = ½ J(W)W. Stack the equations for
1 ≤ k < r and solve for W. Verify consistency, including Q(W) = W₁.
Full column rank gives uniqueness even if a competing state is
exceptional. Each single block misses the three spin directions in
its **output** by angular momentum conservation. Stacking can still
determine every input component. The stacked minors are polynomials
in W, so one complex full-rank example suffices for generic rank on
the real form, which is Zariski dense.

## Why seven derivatives suffice for all N ≥ 5

Use the [spin decomposition](SPHERE_INVERSION.md#all-sizes-one-harmonic-or-two-evaluations).
Let Z = S₃, E = S₊, F = S₋ and C = (N²−1)/4. In degree ℓ the
eigenvalue of L is λℓ = ℓ(ℓ+1), and a vector of weight m satisfies
[Z,H] = mH. The linearization T = J(Z) acts there by
m(1/2 − 1/λℓ). Choose X to be the sum of six nonzero weight vectors,

* E², F², ZE+EZ, ZF+FZ in degree two,
* E³, F³ in degree three.

The degrees follow by lowering the highest weights E² and E³ and
taking adjoints. The six eigenvalues are ±2/3, ±1/3, ±5/4.
Since Z is steady, starting at Z+tX gives Wₖ = t TᵏX + O(t²)
for k ≥ 1 by the derivative recursion. The six vectors TᵏX for
1 ≤ k ≤ 6 span the six chosen lines together, by Vandermonde
and nonzero eigenvalues. It suffices to show the six J blocks on
these lines have trivial joint kernel. Indeed after dividing each
observed block by t the limiting stack then has full column rank,
which persists for sufficiently small nonzero t.

For H of degree two, J(H)D = [H,(1/6 − L⁻¹)D]. A matrix commuting
with all four displayed quadrupoles is scalar. To see this use

    2[E²,F²] + [ZE+EZ,ZF+FZ] = (8C−6) Z.

On a magnetic entry m the first commutator before doubling is
8Cm−8m³−4m and the second is −8Cm+16m³+2m, by the ladder rule.
Thus a common commutant is diagonal. Commuting with E² makes
its entries constant along each parity class, and ZE+EZ has
a nonzero adjacent entry joining the classes. Tracelessness now
forces (1/6 − L⁻¹)D = 0, so D has degree two.

On this degree the two remaining equations require [E³,D] = [F³,D] = 0.
Separate D by weights, since each commutator shifts all weights by
the same amount. The zero weight is spanned by Z²−(C/3)I.
Its commutator with E³ is nonzero since the differences
(m+3)²−m² cannot vanish on both of the first two starting levels.
For weight one, [E³,ZE+EZ] = −6E⁴ ≠ 0. For weight two, [F³,E²]
acts nontrivially on the highest vector. E²F³ raises its nonzero
lowered image while F³E² kills it. Adjoints cover negative weights.
This proves injectivity. The N ≥ 5 restriction matters for E⁴.

## Small cases and reproducibility

Run `python3 -B checks/verify_sphere_observation.py` with SymPy.
In increasing magnetic order the rational ladder has raising entries
one and lowering entries (j+1)(N−1−j). This is a diagonal similarity.
The complex witness has entries ((17j+31k+7jk+11)³ mod 101)−50
with trace removed from the last diagonal entry. The checker uses
all matrix coordinates except that entry, which tracelessness fixes.
At sizes 5–8 the first two blocks already have ranks 24, 35, 48, 63.
It also checks the six weight blocks and the reconstruction identities
through order seven against direct differentiation of the commutator.

At N = 4 the first three blocks together have rank 15. In fact
velocity and acceleration already determine spin generically.
Project the acceleration onto degree three by applying (L−2I)(L−6I)
up to a nonzero constant. The projected J(W₁) has rank three and
its rows span the spin functionals at the witness. For every state
it sees spin alone by the [size-four equations](SPHERE_INVERSION.md#every-reduced-real-target-at-size-four),
since W₁ has no spin. The checker also verifies rank 15 for the stack
of J(W), J(W₁) and spin functionals at that witness. This gives
generic local recovery from velocity and acceleration by differentiating
the observations and using the recovered spin. The fourth-order
statement above gives generic uniqueness without a locality restriction.

At N = 3 write W = A+B in degrees one and two. Then A is constant
and B′ = [A,B]/3. The map J(W₁) sees only A and attains rank three
in the check. But adding any constant degree-two matrix commuting
with A changes no derivative. For nonzero real spin such a direction
is the zonal line about its axis, and at zero spin every state is
steady. In particular generic spin recovery does not imply generic
state recovery at this size.
