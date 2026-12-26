# Recovering spherical vorticity without observing its initial value

For [#202](https://github.com/todd866/nine-fourths/issues/202) use the
[Hoppe–Yau convention](https://github.com/todd866/workshop/blob/dd89ff7b1537c5123b92a3b954649188736da953/note/note.tex#L92-L114).
Given successive matrix derivatives W′ through W⁽ʳ⁾ at one time,
the following orders suffice to recover a generic traceless
skew-Hermitian state uniquely among **all** states. In particular no
initial angular momentum measurement is needed.

| N | Sufficient order r | Evidence |
|---|---:|---|
| 4 | 2 | spin recovery and one linear parameter |
| 5–32 | 2 | linear conservation certificates |
| every N ≥ 5 | 3 | uniform argument and an exact N = 6 check |

Order two is minimal wherever shown. Order three is an upper bound.
Generic means outside a proper algebraic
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

## Two derivatives are enough and necessary at sizes 4 through 32

Write Y = W′, A = W″. Every candidate X must satisfy

    J(Y)X = A,    Q(X) = Y.

These conditions also suffice for the specified derivatives by starting
the equation at X. One derivative cannot suffice generically since
Q(W) = Q(−W). In fact at a regular point of the [reduced spherical
map](SPHERE_INVERSION.md) the velocity fibre has local dimension three.

### Size four

Let P = (L−2I)(L−6I), a nonzero multiple of projection onto degree
three. The [size-four equations](SPHERE_INVERSION.md#every-reduced-real-target-at-size-four)
give P Q(X) = P J(S)X where S is the degree-one component of X.
Indeed only the interaction of degrees one and three contributes.
Since Y has zero spin, P J(Y)X depends on S alone. At the rational
witness below this last map has rank three. Thus P A determines
S uniquely on a nonempty Zariski open set.

With S known the constraints fixing spin, J(Y)X = A and
P J(S)X = P Y are all linear. The checker stacks the spin rows,
J(Y) and P J(W) at the witness. This gives the same row space as
using P J(S), since the difference depends only on the spin of
the variation. Its rank is 14. For any state the stack has a
nonzero kernel vector of degree two. On this five-dimensional
space only J(Y) contributes, acting by a scalar times commutation
with the degree-three part of Y. This preserves degree two and
is skew for the nondegenerate trace pairing, hence singular in
odd dimension. Thus generically the rank is exactly 14 and the
remaining affine line has direction D of degree two.

Since Q(D) = 0, on this line Q(X₀+tD) = Q(X₀)+t J(X₀)D.
The slope is independent of the base point on the line and is
nonzero at the witness, hence generically nonzero. Solve for t
using any nonzero slope entry and check the remaining entries.
This excludes all competing states, even outside the generic set.

### Linear recovery using conservation at sizes 5 through 32

Let R = L⁻¹ and pair matrices by ⟨X,Z⟩ = tr(XZ). For real
skew-Hermitian matrices this is the negative Hilbert–Schmidt
pairing. The inverse Laplacian is self-adjoint for this pairing.
Cyclicity gives ⟨X,Q(X)⟩ = ⟨RX,Q(X)⟩ = 0, the enstrophy
and energy conservation identities up to normalization. Differentiate
the first identity along the motion. Thus any candidate satisfies
the following system, **linear in the unknown X**.

    J(Y) X = A,
    ⟨Y,X⟩ = 0,
    ⟨RY,X⟩ = 0,
    ⟨A,X⟩ = −⟨Y,Y⟩.

Differentiating the second identity gives the optional check
⟨RA,X⟩ = −⟨RY,Y⟩. No initial energy, enstrophy or spin data
are required. When the displayed system has full column rank,
solve and verify Q(X) = Y, rejecting inconsistent data. The
three scalar rows are the minimum number that could complete
J(Y), because its image misses the three spin directions.

Run `python3 -B checks/verify_sphere_conservation.py` with NumPy.
For each N from 5 through 32 the checker certifies rank N²−1
at the same rational ladder witness formula given below. It works
modulo the prime 1009 and explicitly checks L on every inverse
basis column. The only denominators before inversion are powers
of two. Invertibility modulo 1009 makes the inverse entries valid
reductions too. All matrix products use signed 64-bit integers
with reduction between operations. The largest dense product
length is at most 1024 with reduced factors at most 1008 in
absolute value, and the seed cube is below 2000³. The checker
also verifies the right hand sides against the original state.
A nonzero maximal minor after reduction is nonzero over the
rationals. As the rows depend polynomially on W, this proves
generic uniqueness among all states at each listed size.

At size four this particular system cannot be injective.
For spin-free Y the degree-three output of J(Y) has rank at most
three as above, and degree two has dimension five. Thus even
adding all four scalar rows gives rank at most twelve. This
explains the separate size-four construction. For N > 32 the
linear test remains sufficient whenever it passes. The argument
does not assume it generically passes there.

### Independent quadratic check at sizes five through nine

At each witness J(Y) has nullity three, the minimum permitted by
the spin constraints. Solve the acceleration equation, writing
X = X₀ + Σ tᵢ Dᵢ for a kernel basis D₁,D₂,D₃. Form nine columns

    J(X₀)Dᵢ  (1 ≤ i ≤ 3),    J(Dᵢ)Dⱼ  (1 ≤ i ≤ j ≤ 3).

The velocity equation is linear in nine unknowns with right hand
side Y−Q(X₀). The unknowns are tᵢ, tᵢ²/2 on the diagonal and
tᵢtⱼ off the diagonal. The checker finds rank nine at each size.
Therefore even the relaxed linear system has at most one solution.
For arbitrary data check the products and the original equations
before accepting a candidate.

Changing the affine base adds combinations of quadratic columns
to the linear columns. A change of kernel basis acts invertibly on
both the linear and symmetric-square coordinates. Hence the rank
test is intrinsic. On a chart where a fixed maximal minor of J(Y)
is nonzero one may use rational elimination to choose the basis and
take X₀ = W for proving generic rank. The nonzero nine-column minor
at the witness then stays nonzero on a nonempty Zariski open set
after clearing denominators. The same argument handles the size-four
line direction. The witness need not be a real state since the real
form is Zariski dense. These certificates do not establish the
nine-column rank for untested larger sizes.

## Three derivatives for every N ≥ 5

We show the stack of J(W₁) and J(W₂) has full column rank
generically. The third derivative supplies the second right hand
side. N = 6 is checked directly below. Work over the complex numbers
for all other N ≥ 5. Use the [spin decomposition](SPHERE_INVERSION.md#all-sizes-one-harmonic-or-two-evaluations)
and write Z,E,F for S₃,S₊,S₋. Put

    A = E²,    B = ZF+FZ,    C = [F,[F,E³]].

These have (degree, weight) (2,2), (2,−1), (3,1) by the ladder rule.
On them T = J(Z) has respective eigenvalues p = 2/3, q = −1/3,
s = 5/12. Choose X in their span with TX = A+B+δC.
At W = Z+tX the first two derivatives divided by t tend to TX
and T²X as t tends to zero, since Z is steady. Taking invertible
linear combinations of these two limits reduces the problem to
injectivity of the stack

    J(A)+δαJ(C),    J(B)+δβJ(C),

where α = (s−q)/(p−q) and β = (p−s)/(p−q) are both nonzero.
It suffices to get full rank for some δ, then take t small and
nonzero.

### Common commutant

In the rational ladder basis E raises by one with coefficient one
and B lowers level j with coefficient bⱼ = j(N−j)(2j−N).
The bottom vector e₀ is cyclic for A,B since BA e₀ = b₂ e₁
and A advances by two. A commuting matrix is therefore determined
by its value on e₀, which must lie in ker B. For odd N this is
just the bottom line. For even N = 2h there is also eₕ, but the
image must be an eigenvector of B²A with eigenvalue b₁b₂.
The eigenvalue difference at h is

    bₕ₊₁ bₕ₊₂ − b₁ b₂ = −24h(h−1)(h−2)(h−3),

nonzero for h ≥ 4. This proves the common commutant is scalar.

Consequently the unperturbed stack has kernel exactly the degree-two
space. Indeed J(A)D = [A,(1/6−L⁻¹)D] and likewise for B, and the
matrix in the second slot is traceless.

### Lifting the five kernel directions

Suppose a degree-two D has first-order image in the range of the
unperturbed stack. Since J(C)D = −[C,D]/12, there exists a single
matrix R such that

    [A,R] = α[C,D],    [B,R] = β[C,D]

after absorbing a common nonzero scalar. Thus for k = 1,2,3,

    tr((A+uB)ᵏ [C,D]) = 0

as a polynomial in u. Indeed multiplying by α+uβ gives the trace
against [A+uB,R], which vanishes by cyclicity.

Use the ordered basis A, ZE+EZ, 3Z²−(N²−1)I/4, B, F².
Write Pⱼ = N ∏_{i=1}^j (N²−i²), and put

    a = P₄(N²−36)/77,    b = 4P₄/105,    c = −6P₃/35,

where P₄(N²−36) denotes a product. The three trace rows are

    (0,     0,    uc,    0,       0)
    (0,     u²b,  0,     0,      −2ub)
    (u³a,   0,    0,    −u²a,     0).

All three constants are nonzero in the stated range excluding six,
so coefficient comparison gives D = 0. Hence the perturbation maps
the old kernel injectively modulo the old range. Choosing a basis
complementary to the kernel and dividing the five kernel columns
by δ gives independent columns in the limit. This proves the claim.

**Exact polynomial certificate.** Only weight-zero words contribute
to the trace, so the number of B factors, and hence the power of u,
is forced by 2k−3·(#B)+1+weight(D) = 0. The checker tests the
coefficients at u = 1 and N = 2 through 14. This proves the identities
because every trace has degree at most 12 in N. In fact each word
has length at most 2k+5 in spin generators, counting the scalar
Casimir term as length two. A closed ladder path has equally many
raises and lowers. Each lower gives a quadratic factor j(N−j)
at a shifted level, each Z a linear factor and each raise a unit.
The same product automatically vanishes for paths leaving the
ladder since a closed path then lowers from 0 or N. Summing over
initial levels 0 through N−1 increases total degree by at most one
by the power sum formula. The checker also tests u = 2 separately.

## Independent seven-derivative argument for N ≥ 5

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
