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

The polynomial identities in the unrestricted approximation proof below
give a = f = 0, be = dg = 0 and ch = 1. Normalize c to one by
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

## Allowing errors in the whole target changes the exponent

Let T* have the even part of T and odd coordinates o* from the missed
limit above. For **either real or complex streams**, the least input
norm giving output error at most ε from T* is Θ(ε^(−1/4)) as ε tends
to zero. Equivalently the best error with norm at most R is Θ(R⁻⁴)
as R tends to infinity. This holds for stream or vorticity and any
fixed norms. We give both bounds since the preceding slice estimate
alone does not control changes of the even output.

### Controlling possible cancellations

Suppose the lower bound fails. Take streams of norm m with output
error at most ε tending to zero and ε m⁴ tending to zero. Necessarily
m tends to infinity by compactness on bounded sets and nonattainment.
Use the seven residuals from the even entry comparison, in order

    ch−dg−1, ah−cf, ag−df, af−dg, be−dg, bh−ce−1, bg−de+1.

Each is O(ε) by the checked linear comparison of equations. The
explicit matrix of polynomial multipliers in the checker gives
the column (a, b−c−d, f, e+g+h) from this residual column by exact
multiplication. Its entries have degree at most three. Thus each
of the four expressions is O(ε m³), even before normalization.

In particular af tends to zero, so dg and be tend to zero and ch
tends to one. Replacing b by c+d and e by −g−h in be makes an
error O(ε m⁴) tending to zero. Therefore cg+dh tends to −1 while
(cg)(dh) tends to zero. Both products are bounded by the quadratic
formula. Normalize c to one by reciprocal scaling of the shells.
Now h = ch in terms of the original coordinates, g is the original
cg, and the new d is the original dh divided by ch. These are bounded.
The four linear expressions after scaling still tend to zero since
both original |c| and 1/|c| are O(m). All normalized coordinates
are therefore bounded.

Every accumulation point solves the exact normalized system and is
I or II. In the order (a,b,d,e,f,g,h) the Jacobian determinants of
the seven residuals with c fixed at one are 1 and −1 at I and II.
By the inverse function theorem the normalized tuple is within O(ε)
of one of the two, since the residuals are unchanged by scaling.

### Lower bound

Write m for the stream norm and r for the original value of c.
The two odd shells are r and 1/r times their normalized values,
each normalized norm bounded below, so |r|+1/|r| = O(m).
Replace the normalized pair by its exact limiting branch, keeping
r and the even input unchanged. The odd output changes by O(ε m²)
since it is bilinear in odd and even inputs. Its new value thus
lies within O(ε m²) of o*, as m is bounded below.

On branch II this distance is bounded below by a positive constant
by the determinant obstruction. On branch I apply the second row
of p + v q with v = 1/r². Its value at o* is −1, and its norm is
O(1+|v|) = O(m²). Therefore 1 ≤ O(ε m⁴) on I, and the same bound
follows on II. This contradicts ε m⁴ tending to zero. The estimates use absolute values and also apply
to complex coordinates.

### A matching real path

Use branch I, write E(z) for the even stream in the seven coordinates
of A(v), and set W = pair(1,UV²). For positive s take

    X₀/s + s Y₀ + W/s³ + E(s z₀ + z₁/s + z₂/s³),

    4 z₀ = (0,−1,−1,1,−1,1,0),
    4 z₁ = (−1,0,−2,1,0,0,0),
   16 z₂ = (−2,4,0,0,4,0,−1).

The even error is 4[X₀,W]/s⁴, nonzero. The cyclic stencil check
expands the full output as T* plus terms of orders s⁻⁴ and s⁻⁶.
Thus a stream of norm O(s) achieves error O(s⁻⁴). The change in
the even output is essential for this improvement.

## A quartic test for generic even outputs

We now let all seven even coordinates vary. This yields a direct
test without the normal to the full image. Use the coordinates

    (D,U,W,A,B,M,N) = (ch−dg, ah−cf, ag−df, af−dg, be−dg, bh−ce, bg−de).

Here U and N are scalars. The seven expressions are coordinates on
the output 4[X,Y] by the linear span check above. For a generic
complex even target there are **eight** odd input pairs (X,Y)
modulo reciprocal scaling. Some open sets of real even targets have
none over the reals. We give explicit nonvanishing conditions below.
Failure of a condition calls for separate analysis.

### Elimination

Assume D,U are nonzero. To exclude c = 0 normalize d to one in
that case. Then g = −D, ah = U and h is nonzero. With z = 1/h,
the two equations

    D u² z² + u w z + k − D = 0

for (u,w,k) = (U,W,A) and (M,N,B) would have a common root, by
substitution. Require their resultant to be nonzero.

Now normalize c to one. Write t = d, s = g−th. Then h = D+tg,
and W−tU = as, N−tM = bs. Assume MW−NU ≠ 0, ruling out s = 0.
For either triple put x = (w−tu)/s. This gives a or b respectively,
with f = ah−U and e = bh−M. The two remaining equations are

    k = D x² − u x + t(x²−1)g.

At t = ±1 we have s = −tD. Require that the two rows
(k−D x²+u x, t(x²−1)) have nonzero determinant at each sign,
excluding these cases. Otherwise g = (s+tD)/(1−t²). Clearing
denominators gives one quadratic in t per triple,

    H(u,w,k) = (D u² − u w s + (k−D)s²)t²
              + (−2D u w + (u²+w²)s − s³)t
              + D w² − u w s − k s².

Write these quadratics as F and G, with coefficients F₂,F₁,F₀
and G₂,G₁,G₀. Their resultant in t factors as

    Res(F,G) = (s²−D²) R(s²),

where R is quartic with leading coefficient −(A−B)² and constant
−D²(MW−NU)⁴. The checker expands this identity symbolically. The
removed factor comes from t = ±1 after clearing denominators.
To exclude other solutions at s = ±D, require that after dividing
both specialized polynomials by t+s/D their resultant is nonzero
at each sign.

Require A ≠ B, R squarefree, R(D²) ≠ 0 and R(s²) coprime to

    (F₂G₁−G₂F₁) F(1) F(−1),

where F(±1) substitutes for t. At each of the eight distinct roots
of R(s²) the quadratics have a common finite root since their leading
coefficients cannot both vanish. It is unique and equals

    t = (G₂F₀−F₂G₀)/(F₂G₁−G₂F₁).

It avoids ±1. The formulas above therefore recover eight distinct
normalized solutions and exhaust them. For real data retain exactly
the real s, equivalently both square roots of each positive root of R.

### An open obstruction to real inversion

All conditions hold at (8,3,17,13,9,2,1), as checked over the rationals.
There

    R(z) = −16z⁴ − 103z³ − 66947z² − 2359255z − 59105344.

All coefficients remain strictly negative in a real neighbourhood.
Hence every even target there excludes **all** real streams, whatever
odd output is requested. At odd output zero each is attained over
the complex numbers by simply setting the even input to zero. This
separates the real and complex images already in the even projection.
The example also proves the stated nonvanishing conditions define
a nonempty Zariski open set.

### Finishing the full-target test

For each recovered pair use the earlier eight-row A(v), now with
that normalized pair, and append the desired odd column o. Test
rank A(v) = rank [A(v) | o] at some v > 0 over the reals or v ≠ 0
over the complex numbers. This covers rank drops too. For exact
algebraic data the test is finite. Find the roots of all nonzero
minor polynomials of both matrices, test each allowed root, then
test one allowed point outside their union where both ranks are
constant. Recover the two choices of r from v and solve the linear
system with right side o/r as above. The next section simplifies the generic test and implements
the rank comparison for rational pencils.

## Eight quartic components over a generic even output

For a generic fixed complex even output the Zariski closure of the
attainable odd outputs in the eight odd coordinates has **degree 32**.
It is the union of eight distinct irreducible quartic hypersurfaces.
This is a degree in the odd variables with the even output fixed.
It makes no assertion about the total degree in all fifteen variables.

### Two quadratic tests on one normalized branch

Write the selected eight rows of A(v) as C + v D, using D locally
for a matrix. For generic normalized shell data the matrix has rank
six at every finite complex v and D also has rank six. The upper
bound follows from the earlier SVD argument and polynomial continuation
in all shell coordinates. For the lower bound the checker uses the
normalized tuple (1,2,1,3,5,6,7,8). Two order-six minors have degree
six and nonzero resultant, an open condition.

Seek polynomial left relations with rows l₀ + v l₁ + v² l₂. The
linear map on 24 coefficients sends them to the four rows

    l₀ C,    l₀ D + l₁ C,    l₁ D + l₂ C,    l₂ D.

It has rank at most 22. Indeed the polynomial right kernel vector
given by the traceless part of i(−2X₀+2vY₀)², in weight-four
coordinates with final coordinate zero, has degree at most two.
It commutes with the odd matrix and lies in weight four by the equal
block trace argument. Generically it is nonzero. Multiplying any
output row polynomial of degree at most three by this vector gives
zero. Check
that the three coefficient vectors of the right kernel polynomial
are independent at the displayed tuple. This open condition makes
the multiplication map onto all scalar polynomials of degree at
most five, since constant row combinations give 1,v,v² and shifts
by up to three give every remaining monomial.

At that same tuple the checker obtains rank 22 and the two left
relations have six independent coefficient rows. These properties
persist on an open set by choosing a pivot minor and solving for
a local basis. The six independent rows imply the two relations
remain independent at every v, including infinity after homogenizing.
Thus the odd target o is consistent precisely when the two scalar
quadratics obtained by applying the relations to o have a common
finite nonzero root. For real normalized data and real streams the
root must be positive. This test includes identically zero quadratics.

### Degree and distinctness

The six coefficients of the two quadratics can be assigned arbitrarily
by varying o. Their homogeneous resultant is an irreducible quartic
in these coordinates. Indeed pairs with a common projective root
are parametrized by a shared linear factor and two linear cofactors,
so the resultant locus is irreducible. The resultant has degree two
in each polynomial, and vanishes simply at a pair with exactly one
common simple root and otherwise distinct roots, by the product
formula. The extra two free coordinates preserve irreducibility.
Restricting the shared root to finite nonzero values leaves a dense
subset, so this is exactly the branch closure.

The normalized shell data with c = 1 form an irreducible affine
seven-space, mapping dominantly and generically eight-to-one to the
even outputs by the earlier elimination. Each failed open condition
above has image closure of dimension at most six. Thus all eight
branches pass simultaneously for generic even data. They cannot
generically share a quartic component. Indeed the exceptional set
in the full image closure where the generic two-line fibre theorem
does not apply has dimension at most 13. Over a generic even output
its fibre has dimension at most six by the fibre dimension theorem
(discard nondominating components). Each branch closure lies in the
full image closure and has dimension seven. If two coincided, their
dense constructible attained subsets would overlap on a dense open
subset there, giving at least four distinct lines through the inverse
construction, contradicting the two-line theorem. This proves the
degree claim.

### Exact rank test including exceptional pencils

For rational polynomial matrices the checker provides
`odd_reachable(pencil, target, v, real=True)`. It takes the selected
matrix and a rational target column for one branch. It uses Smith
normal form over ℚ[v], whose invertible row and column operations
remain invertible at every specialization. Equal generic ranks of
the matrix and its augmentation give consistency away from finitely
many scales. Otherwise the generic ranks differ by one. At each
allowed scale the augmented rank drops by exactly one more than
the original rank if consistent, and by the same amount otherwise.
Thus compare the total drops by summing distinct allowed root counts
of each nonzero Smith factor separately. Ignore zero roots and use
positive real roots or all nonzero complex roots as requested.
Repeated factors within one diagonal entry count once per root.

The checker uses SymPy 1.14.0 for the Smith and root counts. The
generic quadratic proof also applies to algebraic branches. The
next section extends the calculation to all branches on a checked chart.

## Running the full decision on rational targets

With SymPy 1.14.0, from the Workshop root run

```sh
cd checks
python3 -B - <<'PY'
from verify_torus_four_fibre import decide_torus
even = [-13, 2, -11, -15, -11, 11, -1]
odd = [80, 96, 180, -48, -96, -12, -8, 48]
print(decide_torus(even, odd))                        # (True, True)
print(decide_torus([-z for z in even], [-z for z in odd]))  # (False, True)
print(decide_torus(even, range(8)))                   # (False, False)
PY
```

The pair reports real then complex attainability. Supply seven exact
rationals in (D,U,W,A,B,M,N) order as defined in the quartic test,
then the eight odd output coordinates in the order used for the
slice. These are output coordinates, with the factor four already
accounted for in the even convention. In the example the stream is
X + Y + i(U² + 2J) with shell tuple (1,2,1,3,5,6,7,8) and U here
the clock matrix. The checker computes its odd output independently
using the cyclic stencil.

**Scope.** The solver covers every nonzero rational even output
with finitely many complex odd-shell pairs modulo reciprocal scaling.
This includes empty fibres. Zero even output and all seven
coordinate axes are also decided by default for rational odd targets.
Other positive-dimensional normalized fibres raise ValueError by
default. An optional fallback is described below. Floating-point
entries always raise ValueError.
An exception leaves reachability undecided. The result decides
existence and does not list the input lines.

**Four disjoint charts.** For a nonzero even output X cannot vanish
since the output is 4[X,Y]. Normalize the first nonzero coordinate
in the order c,a,b,d to one, fixing all earlier ones to zero.
Rescale Y reciprocally. Each orbit occurs exactly once. The odd
test is unchanged since the scale r still ranges over all nonzero
values in the chosen field.

**Removing multiplicities and separating points.** For each nonempty
finite chart first try a lexicographic Gröbner basis with a linear
form s last. If the basis expresses every coordinate as a polynomial
in s, the squarefree part of the final univariate equation lists
all distinct points. Otherwise use elimination with each coordinate
last in turn, adjoining the squarefree part of its univariate equation.
This preserves the points and removes nilpotents. Over the algebraic
closure the separate squarefree equations define a finite product of
fields by the Chinese remainder theorem, and further quotienting
only discards factors.

For the resulting reduced system try s = Σ kʲ xⱼ for consecutive
integers k starting at two, with j starting at zero. Each pair of
distinct points collides for only finitely many k. For a separating
choice, interpolation gives every coordinate as a polynomial in s
with rational coefficients by Galois invariance. The reduced lex basis
therefore has the required form, so the search terminates.

**Regression example.** The even tuple (−28,16,−10,−16,−13,24,1)
has seven normalized points with c = 1 and one with c = 0, a = 1.
For odd output (80,96,208,−28,−144,16,−28,96) only the latter
chart succeeds. The checker also generates this output directly
from the shell tuple (2,3,0,4,5,6,7,8) plus i(U²+2J).

**Algebraic branches.** Factor the squarefree eliminant over ℚ.
For each irreducible factor work once in the field obtained by adjoining
a root, evaluating all seven coordinate polynomials there. Each embedding
gives one normalized pair. Build the odd pencil by linear combination of
eight derivative matrices in the real coordinate basis. This avoids
applying complex conjugation to the algebraic parameters.

The Smith rank test above works unchanged over the resulting number
field. For the complex decision the degrees of squarefree factors
after removing zero are invariant under embedding. For the real
decision count positive roots separately at each real embedding with
Sturm's theorem. For signs, represent each nonzero field element by
a rational polynomial of degree less than the defining irreducible
factor. It cannot vanish at the isolated root. Refine the isolating
interval until the representative has no root there, then read its
sign at an endpoint. A real scale and a real branch must occur at the
**same** embedding. The standard checker includes two conjugate roots
of s²−2 with different positive-root counts, as well as the examples
above and the rational obstruction with a degree-eight eliminant.

## Every real purely odd target is attained

For the size-four double commutator, every skew-Hermitian odd target
O has a real stream with **Y = 0**. Thus no search of the zero-even
fibre is needed. The same real target is of course also attainable
in the complexification. We do not address arbitrary complex targets
in this argument.

### Range for a fixed weight-two stream

Take P = X + Z + t iJ. Its output is [X,2Z+6t iJ] since Z commutes
with J. The second argument ranges over all traceless even matrices
in the real form. With inner product −tr(AB), the orthogonal
complement of this range in the odd space consists exactly of
odd matrices commuting with X, by trace cyclicity and parity.

For X with distinct eigenvalues its complex centralizer consists
of polynomials of degree at most three in X, by interpolation.
Odd parity keeps just X and X³. Their real span is the skew-Hermitian
part. It therefore suffices to choose a simple-spectrum X orthogonal
to O in both powers, then solve the even linear system.

In the pair coordinates used above let X have coefficients (a,b,c,d)
and O have coefficients (A,B,C,D,E,F,G,H) in the two odd shells.
The eight real basis directions are orthogonal of squared norm eight.
The first orthogonality condition is

    L = Aa+Bb+Cc+Dd = 0.

On this hyperplane the cubic condition reduces to

    K = Aab² + Bba² + Ccd² + Ddc² + Eacd + Fbcd + Gabc + Habd = 0.

Indeed −tr(X³O)/32 equals K − (a²+b²+c²+d²)L by direct expansion.

### Avoiding repeated eigenvalues

Parity and skew-Hermiticity give eigenvalues ±iσ₁, ±iσ₂ with σⱼ
nonnegative. Directly,

    det X = 16(a²b²+c²d²),
    tr(X⁴) − tr(X²)²/4 = (σ₁²−σ₂²)²
      = 16((a²−b²)² + (c²−d²)² + 2(a²+b²)(c²+d²)).

Hence the forbidden set is the union of the four planes obtained
by setting one of a,b and one of c,d to zero, and the four lines
a = ±b with c = d = 0 or c = ±d with a = b = 0.

If ker L contains none of those planes, all forbidden intersections
are at most lines inside a space of dimension at least three.
Choose a two-plane in ker L avoiding those lines except at zero
(a generic plane works). On its unit circle K has a zero by continuity
and oddness. Equivalently one can solve a real homogeneous binary
cubic there. If L is identically zero simply take (1,2,0,0).

Otherwise the support of L is contained in one coordinate from each
pair. Permute within the pairs and interchange the pairs as needed,
renaming the four squarefree cubic coefficients accordingly. These
permutations preserve the forbidden set and the form of K. For just
one nonzero coefficient, say A, take (0,0,1,2). For two nonzero
coefficients write L = Aa + Cc. Set a = 1 and c = −A/C.
Dividing K by a gives

    A(b²−d²) + c(E+bF)d + Gbc + Hbd = 0.

Choose a positive b large enough that A b² + Gbc has the sign of A.
The polynomial in d then changes sign between zero and large positive
d. Both pairs are nonzero and ab is nonzero, so any such root gives
simple spectrum.

The checker verifies the trace and spectral identities symbolically
and solves sample even systems by exact linear algebra, checking each
result with the cyclic stencil.

## An exact linear test on the U axis

Fix (D,U,W,A,B,M,N) = (0,u,0,0,0,0,0) with u nonzero. For **every**
odd target, six affine systems in two unknowns suffice over ℝ or ℂ.
The default checker uses this test for rational coordinates.

Divide Y by u to solve the even equations at unit U. By reciprocal
scaling normalize c to one when possible, otherwise a to one since
ah−cf = 1. The two reduced lex bases in a through h after substitution
are reproduced by `axis_checks`

    c=1       a, bg, d, e, f+1, h
    c=0, a=1  b, de, f, g, h−1.

Restore u and let r be the original nonzero pivot. Write P_a through
P_h for the matrices in `odd_blocks`. Dividing the pencil by r leaves
its range unchanged. Put v = u/r² and let w be the one extra shell
coordinate divided by r. The products bg and de above give exactly

    P_c − v P_f + w P_b       P_c − v P_f + w P_g
    P_a + v P_h + w P_d       P_a + v P_h + w P_e.

Any such parameters lift by choosing r² = u/v. Thus require uv > 0
over ℝ or v ≠ 0 over ℂ. Separate w ≠ 0 from the two shared cases w = 0.

For each pencil in reading order followed by the two shared cases,
`axis_constraints` lists the linear forms on the odd target that must
vanish. The checker multiplies their coefficient matrices by the
pencils symbolically and checks independent rows via nonzero minors.
The matching pencil minors are

    −1024 v²w, 1024 v⁴w, 1024 vw, 1024 v⁴w, −64 v², −128 v⁴.

Hence the ranks are exactly six off the shared cases and five on
them. The forms span the entire left kernel, proving sufficiency too.
For fixed target the forms are affine in v,w. Discard inconsistent
systems and those forcing a forbidden zero. A nonconstant affine v
can take either sign on the real solution space even after excluding
a proper hyperplane w = 0. Otherwise check its fixed sign directly.

At u = 1, (2,−1,3,1,5,1,−1,4) passes on the third pencil with
(v,w) = (1/2,1). For (0,0,1,1,0,0,1,1) only the first pencil works,
at (−1,2), giving complex attainment only. For (0,0,1,1,1,1,1,0)
neither field works. The second pencil would accept (2,0) if the
rank drop were ignored. These conclusions concern this size-four
torus operator and these coordinates.

## Transport and algebraic witnesses on other axes

Conjugation by the clock or shift commutes with L and preserves
commutators. It therefore preserves reachability in both directions,
also after complexification. The clock sends W to U, while the shift
sends M,N to −U,−W and interchanges A,B with a sign change. Here each
letter denotes a unit output axis. Apply the same conjugation to the
odd target. The signed permutations in `clock_odd` and `shift_odd`
are checked on the eight modes, the even images on the corresponding
commutators, and equivariance of L on all fifteen basis elements.
This gives the full U-axis decision on W,M,N as well.

**Partial result on A and B.** For any nonzero real A with other even
entries zero, all odd targets of the following form are attainable
over ℝ, with x,y,z arbitrary and j either sign

    (x,0,y,jy,0,z,−jz,0).

The shift transports the result to B. This is a sufficient condition.
In particular the first odd coordinate alone can be prescribed.

Take v to be a root of 2v⁶−v⁴−28v²−9 in (2,51/25) or its negative
interval. Each contains one root by exact root counting. Set

    t = j(−2v⁵+3v³+29v)/12,
    (a,b,c,d,e,f,g,h) = λ(t,1,1,j,v,vt,jv,v).

The even tuple has only A = λ²v(t²−1) possibly nonzero. Modulo the
sextic, v(t²−1) equals v(2v⁴+v²−33)/12, of the same sign as v since
|v| > 2. Choose the matching root and a real λ by taking a square
root. The nonzero overall factor λ does not affect the odd range.

To check the range, retain columns 0,1,2,3,4,6 of the odd pencil at
λ = 1. The first six rows have determinant coprime to the sextic.
For each of the three displayed target generators append it as a
column. Both seven-row determinants using the first six rows vanish
modulo the sextic. Thus solving on the first six rows satisfies both
remaining rows. These exact checks in `algebraic_axis_checks` establish
the whole subspace for each sign by linearity. They give no exclusion
outside these subspaces.

## A two-variable criterion for A, B and D

The shift sends B to −A. Conjugation by the unitary Fourier matrix
with entries i^(kl)/2 for indices 0 through 3 sends D to −A and
commutes with L. The checker verifies this and the odd transformation
`fourier_odd` on bases. Thus take A nonzero with other even outputs
zero, and write the odd target as (p,q,r,s,k,l,m,n).

**When c = 0**, af = A gives a,f nonzero, hence h = 0. Now dg = 0
and ag = df force d = g = 0. Also be = 0. Divide the pencil by a
and put v = f/a. Write t for b/a or e/a respectively. The two cases
give the following necessary relations by direct left multiplication

    p = 0,   t(3q+vn) = −2vk
    k = 0,   t(vn−q)  =  2vp.

Both pencils have a six-row minor 2048v(t²−v²−1)². Away from its
zeros the two independent equations suffice. If q or n is nonzero,
take v of the sign of A avoiding the finitely many denominator and
minor zeros. Indeed substitution for t cannot give t² = v²+1
identically, since v²+1 has simple complex roots. If both vanish,
p and k must vanish too and t is free. Thus this chart works exactly
when at least one of p,k vanishes and either (q,n) is nonzero or
both p,k vanish. This also decides complex existence on this chart.

**When c ≠ 0**, divide all eight shell coordinates by c. Then h = dg,
f = ah and h(a²−1) = A/c² ≠ 0. From e = bh, be = h and bg = de
we obtain b² = 1, g = dh and d² = 1. Hence the divided coordinates are

    (t,i,1,j,iv,tv,jv,v),    i,j independently ±1.

Conversely these give precisely the required even components after
rescaling when A v(t²−1) is positive over ℝ or nonzero over ℂ.

For each sign pair form the odd pencil P at these coordinates. All
seven-row determinants vanish identically. Take columns 0,1,2,3,4,6
and divide their 28 maximal minors by the polynomial gcd. The reduced
minors cannot vanish simultaneously off t² = 1, by the unit ideal
check adjoining z(t²−1)−1. They represent the range even at zeros of
the gcd. Indeed wedging the reduced six-vector with **each** column
gives zero identically by cancellation in the polynomial ring.
To see that P itself still has rank six, the alternative columns
0,1,3,4,5,6 supply a second set of minors.
The two gcds up to constants are

    (t−i)(v²+2jv−1),    (t+i)(v²−2jv−1).

They cannot both vanish here. The checker also verifies that the
two unreduced sets together generate the unit ideal off t² = 1. Thus wedging the reduced vector with
the target gives eight polynomial equations in just t,v that are
necessary and sufficient together with the scale condition.

For finite solution sets `signed_points` removes roots with zero
scale and refines real isolating intervals until the sign is constant.

### Curves and isolated points

The following completes the decision for every rational target on
these axes using SymPy alone. It gives no uniform runtime bound.

If all equations vanish identically, take any t away from ±1 and
choose v of the required sign. Otherwise take the gcd over ℚ[t,v]
of the nonzero equations. Their common zeros are the union of the
gcd curves and the common zeros after dividing out the full gcd.
The latter set is finite, possibly empty. A shared complex curve
would give a common irreducible divisor over the algebraic closure
and hence a rational divisor by taking its distinct monic conjugates.
Use the finite test above on this remainder.

For each distinct irreducible gcd factor f, discard it if it divides
v(t²−1). Every other factor has a complex point off those three lines,
since containment would force f to divide a power of their product.
If f depends only on t, any real root works by choosing v freely.
Otherwise project to the t-axis. Cut at every real zero of

    (t²−1) lc_v(f) f(t,0) Res_v(f, ∂f/∂v).

This polynomial is nonzero by the exclusions, irreducibility and
characteristic zero. On each open interval between cuts, including
the unbounded intervals, degree stays fixed and no root can collide
or cross zero. Count real roots of the required sign in v at one
rational sample by exact isolation. Any admissible real solution
over a cut with nonzero v-derivative continues to a neighboring
interval by the implicit function theorem and strict positivity.
All remaining candidates, including isolated real points, lie in
the finite intersection f = ∂f/∂v = 0. Check these by the same finite
test. This argument needs neither smoothness nor genericity.

For example, (1,1,0,0,1,0,0,−1) leaves an entire forbidden line
t = −i in each sign chart. The default test gives complex-only
attainment for A positive and real attainment for A negative.
As a cross-check, adjoining zv(t²−1) = 1 before elimination gives
no positive real z in any chart. At (i,j,t,v) = (1,−1,2,−1) the
pencil and its augmentation both have rank six and v(t²−1) = −3.

**A sign-sensitive example.** Take (1,0,0,0,1,0,0,0). The first
chart fails. Independent elimination with both sets of unreduced
minors and zv(t²−1) = 1 gives, for each sign pair,

    v⁸ + 4v⁷ − 8v⁶ − 4v⁵ − 26v⁴ + 44v³ − 8v² − 12v + 9 = 0,
    72t = ij(2v⁷ + 11v⁶ − 4v⁵ − 32v⁴ − 64v³ + 19v² + 134v − 66).

The triangular basis fixes z as well. All four real roots have
v(t²−1) negative by exact isolation. Thus negative A is attainable
over ℝ, positive A only over ℂ. This concerns the size-four operator.

## Optional exact fallback for nonzero families

For rational targets with a positive-dimensional normalized even fibre,
use `decide_torus(even, odd, families=True)`. The ordinary finite
and zero-even cases and the axis certificates keep their existing paths. For a reproducible
fallback test install `z3-solver==4.13.4.0` alongside SymPy 1.14.0 in
a disposable environment, then run from the root

```sh
python3 -B checks/verify_torus_four_fibre.py --families
```

For example, the even tuple (0,1,0,0,0,0,0) admits c = 1, f = −1
and arbitrary b with all remaining coordinates zero. The checker
decides this family with odd coordinates (0,1,2,3,4,5,6,7), and
also tests a target generated directly from a real stream.

Outside the axis reductions the fallback works in the original fifteen real coordinates. It keeps
the seven even equations and forms the eight odd equations by summing
the eight derivative blocks weighted by a through h, then multiplying
by the seven even input coordinates. There is no scale variable.
The pure odd and pure even inputs produce no odd output, so this
bilinear cross term is the entire odd output.

For efficiency, split reducible polynomials in a reduced Gröbner
basis of the even equations. Each child adjoins one distinct factor,
and the union preserves exactly the parent solution set over either
field. Repeated powers can be removed. Each proper factor has smaller
leading monomial than its parent and that monomial divides the parent's.
It cannot be in the current leading ideal by minimality of a reduced
basis. Thus every split strictly enlarges the ideal. Noetherianity
and finite branching give termination of this preprocessing.

Z3 checks each resulting real polynomial system in QF_NRA with exact
rational coefficients. A real solution answers both questions. For
a real-infeasible branch, a Gröbner basis over ℚ tests whether the
full ideal contains 1. By the Nullstellensatz a proper ideal has
a complex solution. The checker cross-checks the earlier missed limit
against this separate route.

**Resource limits.** The default `timeout_ms=10000` applies per Z3
call. Set it to zero for no Z3 timeout. An unresolved branch raises
TimeoutError unless another branch supplies a real solution. Missing
Z3 raises RuntimeError. Gröbner computations have no internal time
limit and can be expensive. Use a process limit for a hard budget.
A timeout is inconclusive. This is an existence test, without a
certificate of the solver internals or a uniform runtime bound.
