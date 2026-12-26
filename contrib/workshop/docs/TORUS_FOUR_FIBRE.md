# Exact rank and nonunique inversion for the N = 4 torus

For [issue #202](https://github.com/todd866/nine-fourths/issues/202), take
$N=4$ and the [double-commutator convention](https://github.com/todd866/workshop/blob/dd89ff7b1537c5123b92a3b954649188736da953/note/note.tex#L115-L124).
The maximum differential rank is **14** on both $\mathfrak{su}(4)$ and
$\mathfrak{sl}_4(\mathbb C)$. Every attainable real target has a whole
affine line of preimages. This resolves the rank-14 ambiguity in the [small-size
calculation](FIELD_JACOBIAN.md) for this operator.

## A direction invisible to the field

Take $U=\operatorname{diag}(1,i,-1,-i)$, $Ve_j=e_{j+1\bmod4}$ and
$L(X)=[U,[U^*,X]]+[V,[V^*,X]]$. The basis $E_{ab}=U^aV^b$ diagonalizes
$L$ with eigenvalues $s(a)+s(b)$, where $s=(0,2,4,2)$. Only the identity
has eigenvalue zero. On the traceless space write $W=LP$ and
$F(P)=Q(LP)=[P,LP]$. This invertible input change preserves differential rank.

Set $J=U^2V^2$. It is a traceless Hermitian involution with two eigenspaces
of dimension two. Conjugation by $J$ multiplies $E_{ab}$ by $(-1)^{a+b}$.
Among the even modes only $I,J$ have eigenvalues different from 4.
Consequently the block diagonal matrices with **each** block traceless
in a $J$-eigenbasis are exactly the eigenvalue-4 space. Indeed the two
trace conditions remove the $I,J$ coefficients by trace orthogonality.

For any skew-Hermitian traceless $P$, let $D=(L-4I)P$ and
$R=(D-JDJ)/2$. The even part of $D$ is a multiple of $J$, and
$R$ has blocks $\left(\begin{smallmatrix}0&B\\-B^*&0\end{smallmatrix}\right)$.
Take any singular value decomposition $B=S\Sigma T^*$ and put
$Z=\operatorname{diag}(i,-i)$,
$H=\operatorname{diag}(SZS^*,TZT^*)$ in the same block basis.
This is nonzero even at zero or repeated singular values. Both blocks
are traceless, so $LH=4H$. Since $Z$ commutes with $\Sigma$, $H$ commutes
with $R$ and hence with $D$. For every real $t$,

$$F(P+tH)=[P+tH,D]=F(P).$$

Thus $W+4tH$ is an affine line in the vorticity fibre. In particular the
Jacobian has a kernel everywhere on the real form. Its determinant is a
polynomial in real basis coordinates, so vanishing on all real tuples
implies vanishing also on the complexification.

## Sharpness by a real certificate

Take the following skew-Hermitian stream in the original clock basis.

$
P=\begin{pmatrix}
2i&1+2i&2&-1\\
-1+2i&-2i&1&0\\
-2&-1&2i&1+2i\\
1&0&-1+2i&-2i
\end{pmatrix}.
$

Use the first three imaginary diagonal entries followed by real and imaginary
parts of each strictly upper entry in lexicographic order. In these coordinates
$DF_P(H)=[H,LP]+[P,LH]$ has leading order-14 minor **3298534883328**.
The script also checks all 15 columns by exact central differences with the
independent cyclic stencil, and computes the rank after multiplying by
$L^{-1}$ on the right. For this witness the simpler direction
$i(R^2-\operatorname{tr}(R^2)I/4)$ is nonzero. Its block traces vanish
because $BB^*$ and $B^*B$ have equal trace. The SVD argument above covers
the cases where that formula vanishes.

Run from the root with Python 3 and SymPy using
`python3 checks/verify_torus_four_fibre.py`.

The nonzero minor and determinant identity give generic rank 14.
By the characteristic-zero Jacobian criterion the complex image closure
has dimension 14, so the map is not dominant. The real image has measure
zero by Sard's theorem. The argument uses the eigenvalue
coincidence specific to this operator at this size. The centred Fourier
symbol already separates $(1,1)$ and $(0,2)$, so that argument does not
apply to it.

## The entire generic fibre consists of two parallel lines

Work in the 15 real coordinates above and extend the coordinate
polynomials to complex inputs. Let Y be the complex image closure.
It is an irreducible hypersurface, since the source is irreducible
and the dimension is 14. It is a cone by homogeneity. For a nonzero
smooth y in Y take a nonzero covector z normal to Y at y, for instance
the gradient of a reduced defining equation. Write

    B_z(u,v) = z(DF_u(v)),    K_z = ker B_z.

The form is symmetric by quadratic polarization. **Every** preimage
u of y lies in K_z, even if DF_u has deficient rank. Indeed differentiating
the defining equation composed with F gives z DF_u = 0.

On a nonempty Zariski open subset of Y the following hold:

1. B_z has rank 13.
2. On its two-dimensional kernel, F has the form F(v) = y ℓ(v)²
   for some nonzero complex linear functional ℓ.

Thus the complete complex stream fibre is the disjoint union of the
parallel affine lines ℓ = 1 and ℓ = −1 in K_z. Apply L to recover the
vorticity fibre. The normal and kernel are needed only up to scaling
of the normal. No implicit equation of Y is computed here.

### Why these are generic statements

For a variable stream u use the polynomial direction h(u) given
above by the traceless part of iR². The identities

    DF_u(h(u)) = 0,    F(h(u)) = 0

hold over the complexification by polynomial continuation from the
real form. In particular F(u+t h(u)) = F(u) identically. Where DF_u
has rank 14 its left kernel is a unique projective covector z(u).
For smooth output it equals the target normal. Differentiating the
first identity with respect to u in direction v and applying z(u)
gives B_z(v,h(u)) = 0. Also u is in K_z by symmetry. These vectors
are independent whenever F(u) and h(u) are nonzero.

For the displayed stream P the checker finds a left null covector

    (3,4,3,0,2,4,0,0,2,0,2,−4,−2,0,2).

The leading order-13 minor of B_z is −59373627899904. Both F(P)
and h(P) are nonzero. These are open conditions: on the rank-14
chart one can use a nonzero row of the adjugate for z(u).
Hence generically on the source K_z is exactly span(u,h(u)), and

    F(a u + b h(u)) = a² F(u).

The image of this dense open source set contains a dense open subset
of Y by constructibility. Intersect it with the smooth locus. This
proves both claims and the whole-fibre description, since every other
preimage must be in the same normal kernel. The minor certificate
does not require or establish smoothness of F(P).

### Testing real attainability

In fact one may use **any** nonzero smooth y in Y with rank B_z = 13
and F nonzero on K_z. To see this extension, work locally where a
fixed order-13 minor is nonzero. Rank cannot exceed 13 on the smooth
locus because the larger minors vanish generically, using a polynomial
gradient for z. Solve by the chosen minor for a regular local basis
of K_z. On a chart with yⱼ nonzero, the identities

    yⱼ F(v) = Fⱼ(v) y,    det(binary quadratic form Fⱼ on K_z) = 0

extend from the dense open set by clearing denominators and comparing
coefficients in that basis. The nonzero form Fⱼ/yⱼ therefore has
rank one and is a square over the complex numbers.

For real y choose a real normal and real kernel basis. Pick any real
v in K_z with F(v) nonzero. Set c = Fⱼ(v)/yⱼ. Then:

* If c > 0, take ±v/√c and add arbitrary real multiples of the
  radical of the binary form. These are all real solutions.
* If c < 0 there is no real solution. A real rank-one quadratic
  form takes only one nonzero sign.

The same normal kernel works at −y since Y is a cone. Exactly one
of y and −y is attained over the reals on this locus. Both signs
occur because real streams are Zariski dense in the complex source.
Thus the real obstruction persists on a relatively open smooth
patch of the real hypersurface. The test assumes membership and
smoothness in Y and access to its normal. It does not decide singular
targets or the remaining exceptional locus.

## An explicit ray with no normal or smoothness assumption

Take exactly the displayed P, set T = F(P) and use the nonzero
direction H = i(R²−tr(R²)I/4) computed there. Then the **whole**
complex fibre over T is

    (P + ℂ H) ∪ (−P + ℂ H).

Consequently, on the real line of targets s T with s nonzero,
precisely the positive half is attained by real streams. Multiply
the two lines by √s over the complex numbers. For s negative their
odd parts are nonzero imaginary multiples of a real vector, ruling
out real points. For s positive take the two real lines with real
parameters. This gives a specific missed target −T even though iP
is a complex preimage. Zero is attained separately.

### First solve the even output

Split by conjugation with J. Write a general stream as X + Y + Z + t iJ
with odd shells X,Y of weights 2,6 and Z in the even weight-4 space.
Use pair(w,M) = wM − (wM)* and set

    X = pair(a+ib,U) + pair(c+id,V),
    Y = pair(e+if,UV²) + pair(g+ih,U²V).

These are real coordinates before complexification. Extend the real
coordinate formulas linearly, so conjugation in pair changes the
sign of i without conjugating the variables. The eight directions
form a basis of the odd space by their distinct pairs of Fourier
supports and independent real and imaginary coefficients.

The even output is 4[X,Y] because Z commutes with J. Equating it to
the even part of T gives, by entry comparison,

    ch−dg = 1,    ah = cf,    ag = df,
    af = be = dg,    bh−ce = 1,    bg−de = −1.

The first equation makes the two equations in a,f nonsingular.
Thus a = f = 0, be = dg = 0 and ch = 1. Normalize c to one by
reciprocal rescaling of X,Y. If d = 0 then bg = −1, e = 0 and
b = 1. If g = 0 then de = 1, b = 0 and e = −1. The complete list
of normalized tuples in alphabetical order is therefore

    I    (0,1,1, 0, 0,0,−1,1)
    II   (0,0,1,−1,−1,0, 0,1).

### Then solve the odd output

For either normalized pair X₀,Y₀ write X = r X₀ and Y = Y₀/r
with r nonzero. Put v = 1/r². Dividing the odd output by r gives
the linear operator on the seven even variables

    A(v)(Z,t) = [Z,−2X₀+2vY₀] + t[iJ,−6X₀−2vY₀].

Its rank is at most six for every complex v. Indeed the first six
columns have a nontrivial kernel by the block SVD argument applied
to the odd matrix −2X₀+2vY₀ for real v, hence by polynomial
continuation also for complex v. Adjoin the odd part of T as a last
column. The omitted factor 1/r does not affect consistency.

Use the coordinate basis above, projecting basis elements numbered
0,3,4,6,7,8 onto weight 4 by sending M to
(M+JMJ)/2 − tr(JM)J/4, followed by iJ. The checker verifies the
following order-seven minors of the augmented matrix, using zero-based
indices and columns 0,1,2,3,4,6,7 throughout.

| Pair | Rows | Minor |
|---|---|---|
| I | 0,1,3,4,5,8,11 | −16384 v³ |
| II | 0,1,3,4,5,7,8 | −49152 v³(v−1) |

Thus only II with v = 1 survives. Its odd stream is exactly the odd
part of P up to sign. At v = 1 the rank is six, so for each sign the
remaining solutions form a single line. The known lines through P
and −P already supply both. No implicit hypersurface equation or
genericity assumption enters this calculation.

## All odd outputs above the same even target

Keep the even part of T fixed and let the eight odd coordinates o vary
freely. Use rows 0,1,3,4,5,7,8,11 of the original coordinate system
in that order, now numbered 0 through 7. They give an isomorphism on
the odd space, checked by projecting the original basis. This section
classifies the entire affine slice, including its exceptional fibres.

For each of I and II form the column (p₁,p₂,q₁,q₂) by multiplying o
by the corresponding matrix below. Write p and q for the two pairs.

    I     1  0 −1 −2  0  1 −2  2
          0 −1 −1  0  0 −1  0  0
          0  0 −1 −1  0 −1  1  0
          1  0  0  0  0  0  0  1

    II    0  0  3  3  0 −3  3  0
          0 −1  3  3 −1 −3  3  0
          0  2  2 −1 −1  2  1  0
          0  2  2 −2 −1  2  0  1

**Decision rule.** Accept a branch precisely when p + v q = 0 for
some v > 0 over the reals, or some v ≠ 0 over the complex numbers.
For q nonzero use any nonzero component to solve for v and check both
equations. If q vanishes, all allowed v work when p vanishes and none
otherwise. Take the union of the two branches. Each admissible v gives
two affine lines by choosing r = ±1/√v and solving A(v)(Z,t) = o/r
in the selected rows. Distinct choices give disjoint lines because
the odd input determines the normalized branch and r.

Indeed the first two rows plus v times the last two annihilate the
selected A(v) identically. They remain independent since each displayed
matrix has row rank four. In columns 0,1,2,3,4,6 of the selected A(v),
the following minors certify rank at least six for all nonzero v.

| Pair | Renumbered rows | Minor |
|---|---|---|
| I | 0,1,3,4,6,7 | 2048 v² |
| II | 0,1,2,3,5,6 | 1024 v⁴ |

This proves sufficiency as well as necessity without implicitization.

### Closure and a missed limit

Within this slice, each branch has complex closure det[p q] = 0.
For the real Euclidean closure impose also p·q ≤ 0. Indeed the only
additional cases are p = 0 or q = 0. For the first take p = −εq,
and for the second q = −εp with ε positive tending to zero. Lift these
perturbations by a linear right inverse of the rank-four matrix.
The complex Euclidean and Zariski closures agree here by the same
approximation and the polynomial equation. Closure of the union is
the union of these two closures.

Take o* = (0,1,0,0,0,0,0,0). In I the pairs are (0,−1) and (0,0).
In II they are (0,−1) and (2,2). Neither works, even over the complex
numbers. But for any positive v the odd target

    o(v) = o* + (1,1,−1,1,0,0,0,0)/v

passes I at that v. Thus the **full** real and complex field images
are not Euclidean closed. In particular the missed target is approached
by real field values while its even part stays fixed.

### Sharp input growth on this slice

For a real attainable target at small Euclidean odd-coordinate distance
δ from o*, branch II is excluded by its nonzero determinant at o*.
In I, |p₂| stays bounded below and |q₂| ≤ √2 δ, so v is at least
a positive constant times 1/δ. The weight-six input Y₀/r alone
therefore forces stream norm at least a constant times δ^(−1/2)
by orthogonality. Conversely on the path above δ = 2/v. With
r = 1/√v take the six Z coordinates and t equal to √v times

    (1/(8v²), (3v−2)/(4v²), 1/(2v), (2v²+2v−1)/(8v²),
     (v+2)/(4v²), 0, −1/(16v²)).

The checker verifies this path by direct substitution in the cyclic
stencil. Its stream norm is O(√v), matching the lower bound.
Applying L changes the norm by factors between two and eight.
This rate concerns approximation with the even output held fixed.
