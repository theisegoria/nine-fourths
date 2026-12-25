# The first two torus sizes have a scaling symmetry

For [Nine Fourths #202](https://github.com/todd866/nine-fourths/issues/202),
the maximum Jacobian ranks of both [torus fields](https://github.com/todd866/workshop/blob/dd89ff7b1537c5123b92a3b954649188736da953/note/note.tex#L114-L125)
at N = 2 and 3 are **2 and 7**, respectively, over both the reals and
the complex numbers. This supplies upper bounds for the first two
[finite certificates](https://github.com/theisegoria/nine-fourths/blob/83dcbe6d42dd3b5b1c79ddced65077a25ac87def/contrib/workshop/docs/FIELD_JACOBIAN.md).
The size-three complex image closure is an irreducible hypersurface
despite the image spanning the whole space.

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
