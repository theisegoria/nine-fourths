# The first two torus sizes have a scaling symmetry

For [Nine Fourths #202](https://github.com/todd866/nine-fourths/issues/202),
the maximum Jacobian ranks of both [torus fields](https://github.com/todd866/workshop/blob/dd89ff7b1537c5123b92a3b954649188736da953/note/note.tex#L114-L125)
at N = 2 and 3 are **2 and 7**, respectively, over both the reals and
the complex numbers. This supplies upper bounds for the first two
[finite certificates](https://github.com/theisegoria/nine-fourths/blob/83dcbe6d42dd3b5b1c79ddced65077a25ac87def/contrib/workshop/docs/FIELD_JACOBIAN.md).
The size-three complex image closure is an irreducible hypersurface
despite the image spanning the whole space. Both the real and complex
images omit smooth limit points. The last section locates the missing
points and gives an explicit example.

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

For z ≠ 0, vanishing of the last four coordinates forces
|a||d| = |b||c| and |a||c| = |b||d|. Both shells must be nonzero,
so summing gives |a| = |b| > 0 and then |c| = |d| > 0.
Coordinate three gives D = Ac/a, hence d = aC/A. Coordinate eight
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

In fact a nonempty Zariski open subset of L is missed. The gradient
is normal to L throughout L since the equation vanishes there. Thus
it is constant within each block of four coordinates at any given
point, and M kills e on both sides. The same minor stays nonzero on
an open set containing T, so the argument applies there and transports
by the nine characters. This proves generic failure on each exceptional
space even at smooth points. It does not decide every intersection or
singular fibre.
