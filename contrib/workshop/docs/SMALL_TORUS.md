# The first two torus sizes have a scaling symmetry

For [Nine Fourths #202](https://github.com/todd866/nine-fourths/issues/202),
the maximum Jacobian ranks of both [torus fields](https://github.com/todd866/workshop/blob/dd89ff7b1537c5123b92a3b954649188736da953/note/note.tex#L114-L125)
at N = 2 and 3 are **2 and 7**, respectively, over both the reals and
the complex numbers. This supplies upper bounds for the first two
[finite certificates](https://github.com/theisegoria/nine-fourths/blob/83dcbe6d42dd3b5b1c79ddced65077a25ac87def/contrib/workshop/docs/FIELD_JACOBIAN.md).
The size-three complex image closure is an irreducible hypersurface
despite the image spanning the whole space. Both the real and complex
images omit smooth limit points. The last section decides attainability at
every smooth point.

## Two eigenvalues

Use the full traceless space, with real form consisting of skew-Hermitian
matrices. Group the nonconstant clock-shift modes into X (exactly one
index nonzero) and Y (both nonzero). Each group is stable under adjoint.
For these sizes the eigenvalues are λ and 2λ. The centred symbol has
λ = 1, and the double commutator has λ = 4 at size two and 3 at size
three. In stream coordinates P = X + Y, W = LP,

    Q(W) = [P,LP] = λ[X,Y].

Thus (tX,Y/t) preserves the field for any nonzero real t, or complex t
after complexification. Every nonzero attained target has infinitely
many preimages. At nonzero P the tangent (X,−Y) is a nonzero kernel
vector. At zero the derivative is zero. This proves the upper bound
N² − 2 everywhere since the input change L is invertible. At maximal
rank the constant rank theorem makes this scaling orbit locally the
entire fibre. This gives no global uniqueness modulo scaling.

At size two take X = i(aU+bV), Y = cUV with real a,b,c. The matrices
U,V anticommute and square to I, giving Q = 2λic(aV−bU). The image
is exactly the plane spanned by iU and iV. A nonzero target determines
a and b for each c ≠ 0, giving exactly one scaling orbit. Zero requires
c = 0 or a = b = 0. The same formulas work with complex coefficients.

## Size three

Let q be the primitive cube root from the note and use
T(a,b) = q^(ab) U^a V^b. Then T(a,b)* = T(−a,−b).
For an axial label p and a mixed label r, direct multiplication gives

    [iT(p),iT(r)] = (q − q²) sign(det(p,r)) T(p+r),

where the sign is +1 for residue 1 and −1 for residue 2 modulo three.
Order the axial labels as (1,0),(2,0),(0,1),(0,2) and the mixed ones
as (1,1),(2,2),(1,2),(2,1). Use coefficients (a,A,b,B) and (c,C,d,D)
in the iT basis, with capitals conjugates on the real form. After
dividing out λ(q − q²) and using T as output basis the coordinates are

    Bc−bd, bC−BD, aD−Ac, Ad−aC,
    Bd−AD, bD−ad, AC−bc, ac−BC.

At (1,1,2,2,3,3,4,4) the Jacobian minor deleting the first row and
column is −489. This is a real point. The independent-coordinate
calculation gives the complexified real derivative, so both ranks are
seven. The characteristic-zero Jacobian criterion gives dimension
seven for the complex image closure. It is irreducible as the closure
of a polynomial image of affine space. Every coordinate occurs alone
by switching on just one cross term over the complex numbers. Thus
there is no linear obstruction even on the real form, since any such
identity would extend polynomially to the complexification.

## A nonlinear real obstruction

Consider real targets with just the first conjugate pair (z,conj z)
possibly nonzero in the displayed normalization. They are attainable
**exactly when Re(z³) = 0**. In particular z = 1 is impossible.

For z ≠ 0, equations five and eight give
(|a|−|b|)|d| = (|a|−|b|)|c| = 0. Both shells are nonzero,
so |a| = |b| > 0. Now coordinate three gives |c| = |d| > 0.
This last equality requires the extra vanishing of coordinate three.
More precisely D = Ac/a, hence d = aC/A. Coordinate eight
gives B = ac/C. Substitution into coordinate five forces a³ = A³.
Therefore z = a(c²/C − C²/c) is a times a pure imaginary number,
as required.

Conversely write z = i h a for h real and a a cube root of unity.
These three real lines exhaust Re(z³) = 0. Set c = −i h/2,
b = −A and d = aC/A, taking capitals as conjugates. Substitution
gives exactly the desired target, including zero. No classification of
all other real targets is asserted.

Run `python3 -B checks/verify_small_torus.py` with SymPy from the
Workshop root. The script checks the bracket signs by matrix
multiplication, the exact minor, the shell symbols and the inverse.
This is a written proof with finite and symbolic checks.

## Degree and generic inverse at size three

Over the complex numbers the image closure has **degree 11**. On a
nonempty Zariski open subset of the hypersurface, every target has
exactly one scaling orbit of preimages. This holds on the corresponding
real open subset as well. The following argument uses the eight
bilinear forms above, written together as F(x,y) with x and y the
four coefficients in each shell. Work in the normalized output
coordinates throughout.

### Recovering the directions

For a covector z define the four by four matrix M(z) by
xᵀ M(z) y = zᵀ F(x,y). All transposes are ordinary, with no complex
conjugation. At any preimage of a smooth target, its normal z kills
the derivative, so

    M(z)y = 0,     M(z)ᵀx = 0.

Generically M(z) has rank three. To check this without assuming that a
particular target is smooth, use the input (1,2,3,4,5,6,7,8). The
Jacobian minor deleting row and column one is −21063. A generator of
the left kernel is (3009,1889,2257,1405,2395,3363,3435,2783).
The leading order-three minor of M is −45171222016. Thus rank three
holds for the Jacobian normal on a nonempty open subset of inputs
(the normal there is given by cofactors). This open set meets the
preimage of the smooth locus by irreducibility and dominance onto the
closure. At those points the two notions of normal agree. Consequently
the rank-three condition holds on a dense open subset of smooth targets.

Each kernel now supplies a unique line. Take nonzero vectors x₀,y₀
on them and evaluate F. Where this is nonzero it is proportional to
the target. Indeed the proportionality minors vanish on a dense image
and hence throughout the kernel charts, using cofactors to choose the
vectors. Nonvanishing is an open condition and holds at generic attained
points. One scalar division then gives a preimage. Any other preimage
differs by reciprocal scaling, including possibly distant preimages.

On the real form the smooth normal line is invariant under the induced
real structure, as are both kernel lines. Choose fixed vectors on them
by adding a vector to its real-structure conjugate, multiplying by i
first if the sum vanishes. The proportionality scalar is real. The open
set meets the real image because the real input form is Zariski dense.
This reasoning does not assert that every real point of the closure
is attained.

### Nine base points

Projectivizing gives a rational map from P³ × P³ to P⁷. Its base
points are precisely the pairs of nonzero shell directions with F = 0.
All eight coordinates of such a pair are nonzero. In each output the
two monomials must have identical support indicators. Substituting
zero or one for each coordinate according to its support therefore
gives another zero. The 15 × 15 nonempty support pairs leave only
the full pair, as checked exhaustively in the script.

Scale a = c = 1 independently. Equations 3, 4, 6 and 1 force

    A = D,    C = Dd,    b = d/D,    B = d²/D.

Equations 7 and 8 then give D³ = d³ = 1. Conversely these choices
solve all equations. This gives nine distinct simple points. Indeed
the four substitutions have unit pivots locally, and the remaining
two cube equations have nonzero derivatives there. These six equations
already cut out reduced points, so adding the others cannot thicken them.

### Counting and computing

Intersect with six general hyperplanes of P⁷. Their pullbacks are six
hyperplane sections of the Segre embedding of P³ × P³. They have a
finite common zero set. Away from the base points the general line
in P⁷ misses the exceptional target set of dimension at most five, and
the kernel construction gives a regular inverse on the remaining open
set. At each base point six general linear combinations of the forms
have independent differentials by the preceding calculation.

The total intersection length is 20, the coefficient of H₁³H₂³ in
(H₁+H₂)⁶ in the product of projective spaces. Each base point costs
one. The remaining 11 count the degree since the map is generically
one-to-one and the general line meets the smooth locus transversely.
Equivalently the projective image is birational to P³ × P³.

### An explicit equation and inverse check

The companion script gives the polynomial in `equation()` and returns
its value and gradient in `evaluate(target)`. Use the eight normalized
output coordinates displayed above, with zero-based indices in the code.
For example, from the Workshop root run

```sh
PYTHONPATH=checks python3 -B -c 'from verify_small_torus import evaluate
print(evaluate([1,1,2,2,3,3,4,4])[0])'
```

The result 768320 rules out this real-form target, even over the complex
numbers. Conversely the whole first conjugate plane lies in the singular
locus. Every monomial contains at least four factors from the last six
coordinates, so both the polynomial and its gradient vanish there.
Yet the real image in this plane is only three lines. In particular
the real-form target (1,1,0,0,0,0,0,0) passes the polynomial test and
fails the real attainability test.

Each of 97 integer coefficients applies to the distinct images of one
degree-11 monomial under the permutations of mode labels generated by
(i,j) ↦ (j,i) and (i,j) ↦ (i+j,i−j) modulo three. The first representative
00000005577 denotes coordinate 0 to the seventh power times the squares
of coordinates 5 and 7. There are 1,448 distinct monomials after expansion.
For each, the test substitutes the eight bilinear forms over the integers.
All 11,952 coefficient slots reached cancel exactly. This proves vanishing
identically, independently of how the coefficients were found. Since
the closure is an irreducible degree-11 hypersurface, a nonzero homogeneous
polynomial of degree 11 vanishing on it is its equation up to scale.

At the witness above the target is (−1,−14,−2,8,12,17,−3,−19).
The evaluated gradient equals −1038086756 times the displayed normal.
This independently verifies smoothness there and makes the two-kernel
inverse executable without access to the input Jacobian.

### How to find the coefficients

One approach is a finite rational linear system. Index columns by degree-11 monomials in eight target
variables. Substitute the eight displayed forms, expanding in rows
indexed by bidegree (11,11) monomials in x,y. The resulting matrix
has 364² rows and 31824 columns. Its kernel is one-dimensional because
the prime ideal of an irreducible hypersurface is generated by its
degree-11 equation. Any generator gives the coefficients. Its gradient
at a smooth target supplies z above. I avoided that full matrix. For discovery I kept monomials with label
sum zero modulo three, grouped them by the two permutations above and
tested invariant sums. The resulting 242 columns evaluated on 252
sample images modulo 1000003 had rank 241. Small signed representatives
of a rescaled null vector gave the table. Neither completeness of this
symmetry search nor a probabilistic identity test is needed for the
integer certificate.

There is also a certificate for testing a particular nonzero target
without computing that polynomial. In each of four charts xⱼ = 1
solve the eight equations F(x,y) = target in the seven remaining
variables. Over the complex numbers the target is missed exactly when
all four ideals contain 1, by the Nullstellensatz. This last test
checks actual attainability, including exceptional targets. Complex
solutions alone do not decide real attainability.

## Smooth targets can be missed

Let e = (1,1,1,1) and let L be the six-dimensional space where the
first four coordinates sum to zero and the last four sum to zero.
For each character χ of (Z/3)², let Dχ multiply each coordinate with
label p by χ(p). Use the same convention on inputs and outputs.

**Closure formula.** Over C the hypersurface above is the union of the
actual image with the nine spaces Dχ L. On the real form the Euclidean
closure of the real image is the union of that image with the real
parts (fixed loci) of these spaces. The unions need not be disjoint.
In particular a complex point on the hypersurface outside all nine
spaces always has a complex preimage. The real statement concerns
limits of real outputs, without assuming that every real zero is such
a limit.

Indeed F commutes with Dχ by addition of labels. These actions preserve
the real form since χ(−p) is the conjugate of χ(p). The nine translates
of (e,e) give all projective base points. They are distinct since a
character constant on the axial labels must be trivial. The derivative
at (e,e) has image L by the two coordinate sums and rank six. Thus
the nine translated spaces are exactly the derivative images there.

For a base pair b and any direction h, bilinearity gives

    F(b + t h) / t = dF_b(h) + t F(h).

Division by t can be absorbed into the first shell. Hence every
derivative value is a limit. For fixed real-form values choose h fixed
by averaging it with its real-structure conjugate, and take real t.

Conversely take a convergent sequence of nonzero outputs with nonzero
limit. Pass to a subsequence on which both projective input directions
converge by compactness. If the limiting pair is not a base point,
continuity gives the limiting output direction, and one rescaling
recovers the target. Otherwise use smooth local representatives in
projective charts around that base pair. In the real case work throughout
in real bases of the fixed spaces. The chart derivative is injective
since only the two radial directions were killed. In local coordinates
u centred at the pair the output is J u + O(‖u‖²), with ‖J u‖ bounded
below by a positive multiple of ‖u‖. Passing to a convergent subsequence
of u/‖u‖ shows the limiting direction belongs to the derivative image.
Zero is attained. Over C this Euclidean closure equals the hypersurface
since the image contains a nonempty Zariski open subset of it, dense
also in the complex topology.

**Explicit missed point.** In normalized coordinates take

    T = (1+i, 1−i, −1, −1, 1, 1, −1+2i, −1−2i).

This lies in L. An explicit real-form direction at (e,e) is

    h = (−6−2i, −6+2i, −4i, 4i, 6−3i, 6+3i, −i, i) / 6.

The derivative gives T. The displayed limit identity therefore supplies
actual real outputs tending to T. Yet the equation has gradient
−3456 (1,1,1,1,2,2,2,2) there. For this normal after removing −3456,
M has leading three-row, three-column determinant −9 and both kernels
spanned by e. Differentiating the polynomial identity at any proposed
preimage forces both shells onto these lines. Their product under F
is zero, contradicting T ≠ 0. Independently, the script computes the
unit ideal in all four charts over Q(i).

## Exact test on the smooth locus

**Theorem.** At any zero of the degree-11 equation with nonzero
gradient, the target is attained over C exactly when it lies outside
all nine spaces Dχ L. For a real-form target satisfying the same
hypotheses, this also decides real attainability. To test membership
in Dχ L, multiply each coordinate by the inverse character at its
label and check whether both four-coordinate sums vanish. No rank
condition on M is needed.

For exact Gaussian rational inputs the checker implements this test.
From the Workshop root the following returns `smooth: missed`.

```sh
PYTHONPATH=checks python3 -B -c 'from sympy import I
from verify_small_torus import classify
print(classify([1+I,1-I,-1,-1,1,1,-1+2*I,-1-2*I]))'
```

The test groups each block by character exponent modulo three. The
three sums must agree because a primitive cube root has minimal
polynomial X² + X + 1 over Q(i). Either sign convention enumerates
the same nine characters. In fact a nontrivial character and its
inverse give identical membership tests over Q(i), so a point there
on either space lies on both.

**Local calculation.** By character symmetry consider L. Work in the
chart a = c = 1 centred at (e,e). Write h = (0,A,b,B,0,C,d,D) for
the displacement, J for the derivative on this chart, and H for the
implicit polynomial. The target in affine coordinates is Jh + F(h).
The linear map J identifies the six chart coordinates with L. The
minor in output rows 1,2,3,5,6,7 in that order is 9. The two block
sums of F(h) are respectively

    R = Ad − BD + Cb − bd,
    S = AC − AD − BC + Bd + Db.

These quadrics are coprime over C. For instance R is a bilinear
form of matrix rank three in (A,b,B) and (C,d,D), hence irreducible
(a factorization would be a product of linear forms in separate
blocks), and S is not proportional to R.

Since H vanishes on L, its gradient at Jh has constant blocks
(U,U,U,U,V,V,V,V), with U,V polynomials in h. Differentiate
H(Jh + t F(h)) = 0 at t = 0 to obtain U R + V S = 0 identically.
Coprimality in the polynomial ring gives U = W S and V = −W R
for some polynomial W. Thus at every smooth target Jh at least one
of R,S is nonzero. This implication uses the polynomial identity
before specialization.

**Why another preimage cannot exist.** Blow up the nine simple base
points of P³ × P³. In each chart at a base point, write the displacement
as t h with one component of h normalized to 1. Cancelling t gives
the regular projective map

    (t,h) ↦ [Jh + t F(h)].

Here J is injective, so the exceptional divisor maps isomorphically
to P(L) or its character translate. The resulting morphism onto the
projective hypersurface is proper by projectivity and birational by
the generic inverse above. At a smooth target on P(L), the five
direction derivatives span the tangent of P(L). The t derivative is
transverse to P(L) because F(h) has a nonzero block sum. Consequently
the exceptional point is isolated in its fibre by the inverse function
theorem between smooth six-dimensional varieties.

Restrict the morphism to the inverse image of the smooth target locus.
A proper birational morphism to a normal variety has connected fibres
(Zariski's connectedness theorem, or Stein factorization followed by
finite birationality over a normal base). Smoothness gives normality
here. The isolated point is therefore the whole fibre set-theoretically.
No ordinary preimage is possible. In particular intersections of two
distinct exceptional spaces are singular on the hypersurface. Outside
the nine spaces the complex conclusion follows from the closure formula.

**Real descent.** The generic inverse already gives real preimages
on a nonempty Zariski open set of real-form points. Every smooth
real-form point is a Euclidean limit of these points. Indeed in real
coordinates the hypersurface has a real equation up to scalar, by
conjugation invariance. A real implicit-function chart at a smooth
point complexifies to a holomorphic chart. A polynomial vanishing on
a real neighbourhood there vanishes on the complex chart by analytic
continuation and hence on the irreducible hypersurface. Thus no proper
algebraic exception can contain such a neighbourhood. The real closure
formula now supplies real preimages off the nine spaces. On them even
complex preimages were excluded.

**Checks and boundary.** The script checks the chart calculation and
three smooth real-form examples on L with normal matrix ranks 1, 2
and 3. Independent elimination gives the unit ideal in each of the
twelve charts across these examples. These checks illustrate the proof.
They do not formalize the geometric theorems it uses. The criterion
does not classify singular targets.

## Deciding singular fibres

For a normalized real-form target with Gaussian rational entries,
`fibre_status` returns a pair of booleans for existence over C and
on the real form, in that order. It applies to smooth and singular
targets alike. The fast classifier above remains independent of Z3.
Run the extra checks with SymPy 1.14.0 and z3-solver 4.13.3.0:

```sh
PYTHONPATH=checks python3 -B -c 'from verify_small_torus import singular_checks
singular_checks()'
```

Write each lowercase input as x + i y and its capital as x − i y.
The eight real and imaginary parts of the four odd-numbered outputs
give rational polynomials in eight real variables. Complexifying
these variables recovers the original complex problem by an invertible
linear change on both sides. In particular no conjugation constraint
on complex solutions survives this change.

Zero is immediate. Otherwise one of the first four real coordinates
is nonzero, so reciprocal scaling makes that coordinate 1. The same
four charts cover the complexified problem using complex scaling.
In each chart a Gröbner basis over Q preserves the zero set over both
fields. The unit ideal excludes the chart entirely. Any proper ideal
gives a complex solution by the Nullstellensatz. For real existence
the checker clears denominators and submits polynomial equalities
to Z3's quantifier-free nonlinear real arithmetic solver. An unknown
result raises an error. Cost can vary substantially by target.

For (z,conj z,w,conj w,0,0,0,0) the table of monomials uses at least
four mixed factors in every term, so this whole plane is singular.
The checker distinguishes three possibilities on it:

* (1,2) has four unit ideals.
* (1,0) admits a complex preimage but fails the three-line real test.
* (i,2i) has the real solution a = 1, b = −1, c = −3i/2, d = −i/2.

In the last example the mixed magnitudes differ. An earlier version
incorrectly inferred their equality from the mixed output equations
alone. The first-pair proof above now identifies the additional equation
that gives equality. These computational decisions use exact arithmetic,
without a Lean certificate or a uniform bound on solver time.

## A singular slice with an open interval and an isolated slope

For real r consider the normalized target (1,1,r,r,0,0,0,0).
Homogeneity covers every nonzero real first coefficient by dividing
both axial coefficients by the first. The tests are

* **Real image:** 1/2 < r < 2 or r = −1.
* **Complex image:** all r except 1/2 and 2.

Outside r = 0,−1, each attainable target has exactly four reciprocal
scaling orbits over the field in question. In particular the real image
on this slice is not closed. Every point on it is singular on the
degree-11 hypersurface, including the two missing endpoints.

**Proof.** Write the four lowercase inputs as x+iy, h+it, u+iv, p+iq
with capitals obtained by changing the sign of i. The eight parameters
are real for real attainability and independent complex numbers for
complex attainability. Call the four pairs of output components in the
same convention (Rⱼ,Iⱼ), j = 1,…,4. Direct substitution gives

    R₁ = h(u−p) + t(v+q),     I₁ = h(v−q) − t(u+p),
    R₂ = x(p−u) + y(q−v),     I₂ = y(u+p) − x(v+q),
    R₃ = (h−x)p + (y+t)q,     I₃ = (x+h)q + (y−t)p,
    R₄ = (x−h)u + (t−y)v,     I₄ = −(x+h)v − (y+t)u.

The identity xR₁ + hR₂ + tI₂ + yI₁ = 0 gives x = −rh.
At r = 0 the three-line test excludes real solutions. A complex
witness in parameter order is (0,0,1,−i,1/4,i/4,−1/4,i/4).
At r = −1 take (1,0,1,0,1,0,0,0).

Now exclude both special slopes. If x = 0 then h = 0 and
t(v+q) = 1, y(q−v) = r. In particular y,t are nonzero. The last
two real output components R₃,R₄ require (y+t)q = (t−y)v = 0.
If q is nonzero then y = −t and v = 0. Otherwise v is nonzero
and y = t. Both give r = −1, a contradiction.

Thus normalize x = 1 by reciprocal scaling, so h = −1/r.
With S = u+p the first four equations give exactly

    u−p = r(ytS−1),    v = (y−rt)S/2,    q = (y+rt)S/2.

Now R₃ + R₄ = (r+1)(2ytS−1), forcing S = 1/(2yt).
Put Y = ry²+r−2 and T = r²t²−2r+1. Multiplication by 4rty
takes (R₃,I₃,R₄,I₄) to

    (T + Y, rtY−yT, −T−Y, rtY+yT).

Thus Y = T = 0, and conversely those two equalities suffice.
Equivalently

    y² = (2−r)/r,      t² = (2r−1)/r².

Both must be nonzero. Both must also be positive over the reals.
This proves the tests. Each of the four independent sign choices
determines exactly one normalized input by the displayed formulas,
which proves the orbit count.

For rational r, `axial_status(r)` returns the complex and real
decisions without Z3. The default script verifies polynomial identities
and the two special witnesses. The optional `singular_checks()` compares
ten slopes with the separate chart solver, including both endpoints.

## Sharp approximation with bounded inputs

How close can F get to a missed point if the inputs cannot grow
arbitrarily large? Use Euclidean norms on the **eight normalized
coefficients**, counting both members of each pair. Let

    E_T(R) = min ‖F(x,y) − T‖  subject to  ‖x‖² + ‖y‖² ≤ R².

Here x,y are the two shells of the stream input P. The output may
move in all eight coordinates. The same leading equivalents hold
whether we allow complex inputs or restrict to the real form:

| Target T | E_T(R) as R tends to infinity |
| --- | --- |
| Smooth missed point (1+i,1−i,−1,−1,1,1,−1+2i,−1−2i) | ∼ (16√5/3) R⁻² |
| Axial slope 2 | ∼ (64/3) R⁻⁴ |
| Axial slope 1/2 | ∼ (8/3) R⁻⁴ |

These are finite-dimensional inverse estimates. A bound on vorticity
W instead of P would weight the two shells differently.

**Local expansion.** All three targets are missed even over C and are
limits of real outputs by the results above. Any sequence approaching
one must have ‖x‖ ‖y‖ tending to infinity. Otherwise reciprocal scaling
balances the two norms on a bounded subsequence, giving a preimage by
compactness. Pass to converging projective directions. Their limit is
a base pair, and the closure argument forces T to belong to its
derivative space.

Apply a unitary character change taking that base pair to (e,e),
and write Z for the transformed target. Then Z lies in L. Divide each
transformed shell by its coordinate mean, calling the resulting pair
(e,e)+d. Here d lies in L and tends to zero. Write t for the reciprocal
of the product of the two means. It tends to zero and can be complex.
With J the derivative at (e,e), the transformed output is

    (Jd + F(d))/t,      |t| ≥ 8/R².

Indeed each normalized shell has norm at least 2 by orthogonality,
so the product of the original norms is at least 4/|t| and at most
R²/2. Let Π project orthogonally onto L by removing block means,
N = I−Π, and G be the inverse of J on L extended by zero on its
orthogonal complement. The two radial directions span the kernel,
so GJ = JG = Π. Define

    h = GZ,    k = −G F(h),    B = F(h+k) − F(h) − F(k).

The following table gives the two block sums σ of the indicated
vectors. Character indices (a,b) multiply label (i,j) by q^(ai+bj).
The script checks all nine possibilities for each target.

| Target | Changes with Z in L | σ(F(h)) | σ(B) when needed |
| --- | --- | --- | --- |
| Smooth example | (0,0) | (8/3,−4/3) | — |
| Slope 2 | (0,±1) | (0,0) | (2/3,0) |
| Slope 1/2 | (±1,0) | (0,0) | (1/12,0) |

**Upper bound.** Choose d = t h + t² k − t³ G B for positive real t.
All operations preserve the real form. The transformed output minus Z
is t N F(h) + t² N B + O(t³). Undo the character change and multiply
each normalized shell by 1/√t. The squared input norm is
(8 + ‖d‖²)/t = 8/t + O(t), so t = (8/R²)(1 + R⁻²) is feasible
for large R. Since ‖N v‖ = ‖σ(v)‖/2, this yields the stated constants.

**Matching lower bound.** Take minimizers along any sequence R → ∞
and pass to a base pair as above. Write ε for the transformed output
error vector and m for the leading order in t (1 or 2). The upper
bound and |t| ≥ 8/R² give ‖ε‖ = O(|t|ᵐ). Applying G yields

    d = t h + t G ε − G F(d).

As d tends to zero, the quadratic term can be absorbed in the norm
estimate, giving d = O(|t|), hence d = t h + O(|t|²). For m = 2
substitution once more gives d = t h + t² k + O(|t|³).
Consequently N ε = N F(d)/t has leading term t N F(h) for m = 1
and t² N B for m = 2, with remainder O(|t|ᵐ⁺¹). The norm of this
projection bounds the error below. Every allowed base direction in
each row gives the same nonzero leading norm. Using |t| ≥ 8/R²
therefore proves the matching lower bound on every such subsequence.

## Finite rule for every missed limit target at size three

Fix either the complex problem or the real form. Assume T belongs
to the closure of the corresponding image but is **not attained**
in that problem. Keep the norm and notation of the preceding section.
For each character change taking T to Z in L, compute the following
vectors. In a vector d write x(d), y(d) for its two blocks.

    d₁ = GZ
    bₙ = sum over j = 1,…,n−1 of F(x(dⱼ), y(dₙ₋ⱼ))
    dₙ = −G bₙ       (n ≥ 2).

Stop at the first n with N bₙ nonzero. Record m = n−1 and
c = ‖N bₙ‖. This always stops by **n = 4** under the stated
hypotheses. Select the largest m across the eligible characters and
then the smallest c at that order. The sharp equivalent is

    E_T(R) ∼ c (8/R²)ᵐ.

This is a bound on the number of coefficient steps per character.
All three orders occur, as witnessed by the examples here. The rule
still requires the initial test of nonattainment. With algebraic data these steps use exact field
operations and comparisons of squared norms.

**Analytic branch.** In the mean-one chart solve the six equations

    Jd + Π F(d) = t Z,     d in L.

Here F(d) abbreviates F(x(d),y(d)). The analytic implicit function
theorem gives a unique small solution d(t) through zero, since J on
L is invertible. Its Taylor coefficients are exactly the recurrence.
For real-form data the solution preserves the real structure at real t
by uniqueness. The normal residual N F(d(t)) cannot vanish identically:
otherwise every small positive t gives an exact preimage after undoing
the character and scaling by 1/√t. This also excludes identical
vanishing on the complexified branch in the real problem.

**Sharp cutoff.** We show that if N b₂, N b₃ and N b₄ all vanish
then the target is attained. Parametrize h = d₁ in L by

    (a+ib, a−ib, −a+ic, −a−ic, d+ie, d−ie, −d+ig, −d−ig).

These six local parameters are real on the real form and independent
over C on the complexification. The following six linear subspaces
of L have a useful property:

    A: a = b = c = 0             B: d = e = g = 0
    C: d = c = 0, g = e          D: d = b = 0, g = −e
    E: a = g = 0, b = c          F₀: a = e = 0, b = −c.

For each subspace V and every h in V, F(h) belongs to L and
−G F(h) belongs to V. The script verifies these polynomial identities
by substitution and projection against a basis of the annihilator
of V. Thus if d₁ belongs to V, the equation

    d(t) + G F(d(t)) = t d₁

can be solved inside V by the implicit function theorem at zero
(the derivative is the identity). The normal residual vanishes
identically there. Hence Z, and so T, is attained. This construction
works over the reals as well, since the parameters and equations
respect the real form.

To see that these subspaces exhaust the simultaneous zeros, use
σ for the two block sums. Put P = b(e−g) − c(e+g). Direct expansion
gives σ(b₂) = (−8ad−2P, 8ad−2P), forcing ad = P = 0.

* If a ≠ 0 then d = 0. Write U = b(e−g) + c(e+g), V = e²−g².
  Then 3σ(b₃) = 4a(U−V, −2U−V), forcing U = V = 0. Either
  e = g = 0 (B), or g = e ≠ 0 and c = 0 (C), or g = −e ≠ 0
  and b = 0 (D).
* If d ≠ 0 then a = 0. Write W = b²−c², Z₀ = b(e+g) − c(e−g).
  Now 3σ(b₃) = 4d(W−2Z₀, W+Z₀), forcing W = Z₀ = 0.
  Thus b = c = 0 (A), or b = c ≠ 0 and g = 0 (E), or b = −c ≠ 0
  and e = 0 (F₀).
* Suppose a = d = 0. If b = c = 0 we are in A. Otherwise P = 0
  gives (e,g) = r(b+c,b−c) for some scalar r, including when
  b+c = 0. The recurrence gives

      3σ(b₄) = −4bcr(b−c)(b+c) ((r−1)(2r−1), (r+1)(2r+1)).

  The two factors in the ordered pair have no common root. Thus
  r = 0 (B), c = 0 (C), b = 0 (D), b = c (E) or b = −c (F₀).

This proves the cutoff without the earlier coarser intersection
bound of 20. Vanishing through order four suffices for attainment
in this chart. An attained point might also have preimages elsewhere,
so a nonzero coefficient alone does not certify nonattainment.

**Sharpness.** For the upper bound take the selected branch d(t)
and the same feasible positive t as before. Its full residual after
rescaling is N F(d(t))/t. For the lower bound pass along minimizers
to a limiting base pair, as before. In its chart the actual displacement
d satisfies

    Jd + Π F(d) = t Z + t Π ε.

The local analytic inverse has bounded derivative, so
‖d−d(t)‖ = O(|t| ‖ε‖). Both displacements are O(|t|). Bilinearity
therefore gives N ε = N F(d(t))/t + O(|t| ‖ε‖).
Thus (1 + O(|t|)) ‖ε‖ bounds the branch residual norm from above.
The constraint |t| ≥ 8/R² gives the asserted lower bound: smaller
orders decay more slowly and at the selected order no branch has
a smaller constant. This handles ties and arbitrary tangential errors.

**A third rate.** For T = (−i,i,3i,−3i,4i,−4i,−8i,8i), only the
identity character gives block sums zero. All four complex input
charts have unit ideal. The recurrence gives σ(b₂) = σ(b₃) = (0,0)
and σ(b₄) = (0,−48), hence c = 24. For both problems

    E_T(R) ∼ 12288 R⁻⁶.

The default script checks these eliminations, the character tests,
and the leading coefficients both by convolution and by direct
substitution of truncated paths. The script also verifies the cutoff identities symbolically.
The case split and minimization argument are written proofs.
