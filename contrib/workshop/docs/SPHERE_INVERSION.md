# The spherical field is dominant in the spin complement

For the [Hoppe–Yau convention](https://github.com/todd866/workshop/blob/dd89ff7b1537c5123b92a3b954649188736da953/note/note.tex#L105-L114) and every
$N\ge 2$, the maximum real and complex differential rank of
$Q(W)=[L^{-1}W,W]$ is $N^2-4$. In particular the complex image is Zariski
dense in the annihilator of the three spin generators. The real image
contains a relatively open set there. This answers the reduced dominance
question in [#202](https://github.com/todd866/nine-fourths/issues/202).
The proof below is an argument over characteristic zero. The accompanying
exact calculations test it at finite sizes.

Set $F(P)=Q(LP)=[P,LP]$ on traceless matrices. The change of input is
invertible. The [three angular momentum constraints](FIELD_JACOBIAN.md)
give the upper bound. For the lower bound we construct real points using
Hermitian $X$ and stream $P=iX$, so $F(P)=-[X,LX]$. Work with the commutator
$[X,LX]$ and allow complex variations. At a real
point this computes the complexification of the real derivative.

## A path of vectors

In increasing magnetic order set $r=N-1$ and $d_j=(j+1)(r-j)$ for
$0\le j<r$, with missing boundary terms zero. The spin ladder entries are
$\sqrt{d_j}$. Encode a traceless tridiagonal $X$ by $r$ triples
$v_j=(a_j,b_j,c_j)$ where

$$
a_j=X_{j+1,j+1}-X_{jj},\quad
b_j=X_{j+1,j}/\sqrt{d_j},\quad c_j=X_{j,j+1}/\sqrt{d_j}.
$$

This is a linear isomorphism. The diagonal differences determine the
diagonal up to a constant which the trace fixes. The three sequences
transform under $L$ by the same operator

$$
(Bu)_j=2d_j u_j-d_{j-1}u_{j-1}-d_{j+1}u_{j+1}.
$$

Indeed the diagonal of $LX$ is $d_{j-1}a_{j-1}-d_j a_j$ at vertex $j$.
Taking its forward difference gives $Ba$. Substitution in the two first
off-diagonals gives $Bb,Bc$ since $2s(s+1)-2m_jm_{j+1}=2d_j$.

For sequences $u,w$ put $D_j(u,w)=u_j(Bw)_j-w_j(Bu)_j$. Writing
$Y=[X,LX]$, direct multiplication gives

$$
Y_{j+1,j}/\sqrt{d_j}=D_j(a,b),\quad
Y_{j,j+1}/\sqrt{d_j}=-D_j(a,c),\quad
Y_{jj}=d_{j-1}D_{j-1}(b,c)-d_jD_j(b,c).
$$

These three output bands therefore recover the three $D$ sequences,
using prefix sums on the diagonal. In turn, with
$e_j=u_jw_{j+1}-w_ju_{j+1}$,

$$
d_jD_j(u,w)=d_{j-1}d_j e_{j-1}-d_jd_{j+1}e_j .
$$

Prefix sums recover every $e_j$ since the interior weights are nonzero.
Thus on tridiagonal inputs the three low bands are an injective linear
image of the $r-1$ exterior products $v_j\wedge v_{j+1}$.

## Rank of the exterior products

Take $r\ge 2$. Suppose consecutive pairs are independent and consecutive
triples form bases. A variation in the kernel satisfies

$$
\dot v_j\wedge v_{j+1}+v_j\wedge\dot v_{j+1}=0 .
$$

Wedging with either endpoint shows that both variations belong to the
plane of that edge. Each interior variation therefore belongs to the
intersection of its two planes, the line through its own vector. Each
endpoint may also move along its sole neighbour. Substitution leaves
just $\alpha_j+\alpha_{j+1}=0$ on the coefficients along the original vectors. There
are three free scalars, one alternating coefficient and two endpoint
coefficients, including when $r=2$. Hence the rank is $3(r-1)$.
For $r=1$ the map has no outputs and again has rank $3(r-1)$.

## Restoring the other bands

Choose $a_j=1$, $b_j=j+\mathrm{i}j^2$, $c_j=j-\mathrm{i}j^2$ with $\mathrm{i}^2=-1$.
The triples come from an invertible coordinate change of $(1,j,j^2)$, so
the independence tests follow from Vandermonde determinants. For real
$t$ let $X_t=S_3+tT$ where $T$ contains just these two off-diagonals.
This is Hermitian.

For $t\ne0$ precompose the derivative at $X_t$ with scaling the two
first off-diagonal input bands by $t$. Divide the output diagonal by
$t^2$ and both first bands by $t$. Keep all other coordinates unchanged.
These invertible changes preserve rank. Split inputs and outputs into
low bands (offsets $0,\pm1$) and high bands ($|j-k|\ge2$).

* The low-to-low block is exactly the preceding tridiagonal derivative
  at the unscaled triples, by the displayed formulas.
* The low-to-high block tends to zero. The only high output of a
  tridiagonal input has offset $\pm2$ and is quadratic in the first
  bands.
* The high-to-low block stays bounded and has a limit. The Laplacian
  preserves offsets. Commuting with a first band changes an offset
  by one and contributes a factor $t$, so no high input can reach
  the diagonal and a first-band output is divisible by $t$.
* The high-to-high block tends to $[S_3,(L-2I)H]$ on high inputs $H$,
  since $LS_3=2S_3$. It is invertible. On offset $k$ the commutator
  with $S_3$ is multiplication by $k$. In the Hilbert–Schmidt inner
  product $\langle H,LH\rangle=\sum_a\|[S_a,H]\|^2\ge4\|H\|^2$
  on the high bands, using the $S_3$ term alone.

The limiting block triangular matrix has rank
$3(N-2)+(N-1)(N-2)=N^2-4$. A witnessing minor remains nonzero for all
sufficiently small nonzero real $t$. In fact the scaled entries are
polynomials, so there are only finitely many possible exceptional $t$.
For $N=2$ the target is zero and $L=2I$ on traceless matrices.

The submersion theorem now gives a real open set in the spin complement
and complex dominance. Maximal rank holds off a proper algebraic set.
At a maximal-rank point the local fibre has dimension three. No orbit,
spectrum or angular momentum was fixed in the input. This reasoning
alone does not give a real inverse at an arbitrary reduced target.

## Why the imaginary part matters

As a check, replace $b_j,c_j$ by $j,j$. Now the unscaled triples span
one plane for $N\ge3$. The projected derivative on tridiagonal inputs
has rank $2r-1$. In-plane variations prescribe the $r-1$ oriented area
variations successively along the path, since no vector is zero.
The $r$ transverse coordinates map injectively into the other two
exterior-product components. Vanishing on an edge would force both
transverse coefficients to be zero by independence of its endpoints.
The same limit argument gives rank at least $N(N-1)-1$ for small
nonzero $t$.

This is sharp even among **all** real symmetric $X$ in this magnetic
basis, with the derivative still allowed every traceless variation.
Transposition commutes with $L$ by the ladder formula. A symmetric
variation therefore gives a skew-symmetric output. That space loses
one dimension to the skew-symmetric spin generator $S_+-S_-$ by
trace orthogonality. Skew-symmetric variations have dimension
$N(N-1)/2$ to start with. Adding gives at most $N(N-1)-1$,
a loss of $N-3$ compared with the unrestricted maximum for $N\ge3$.
The restriction here is on $X$ at the evaluation point. General
physical streams $iX$ allow complex Hermitian $X$.

At $N=3$ the planar example at $t=1$ has rank four and at $t=1/2$
it has rank five. Thus full rank of the scaled limit alone would not
justify setting $t=1$.

## Every reduced real target at size three

Use the [Cartesian spin-one identity](https://github.com/todd866/workshop/blob/dd89ff7b1537c5123b92a3b954649188736da953/note/note.tex#L932-L934)
$Q(W)=[W,W^{\mathsf T}]/6$. The spin algebra is the real skew-symmetric
part of $\mathfrak{su}(3)$, so a reduced target is $iC$ with $C$ real
symmetric traceless. Choose an orthonormal basis in which $C$ has zero
diagonal. Indeed a unit vector giving zero quadratic value exists
between the extreme eigenvectors by continuity. The compression to its
orthogonal plane is again traceless, so repeat there. The last diagonal
entry is then zero.

In this basis fix any distinct real $\beta_j$ summing to zero and put
$B=\operatorname{diag}(\beta_j)$. Set $A_{jj}=0$ and
$A_{jk}=3C_{jk}/(\beta_k-\beta_j)$ for $j\ne k$. Then $A$ is real
skew-symmetric. Transforming back by the same real orthogonal change,

$$
W=A+iB\in\mathfrak{su}(3),\qquad Q(W)=i[A,B]/3=iC .
$$

This includes zero and gives infinitely many preimages by varying the
spectrum of $B$.

## Every reduced real target at size four

**Theorem.** For the spin-3/2 sphere the real image is exactly the
orthogonal complement of the three spin generators. Every target there
has preimages with arbitrarily large spin component. No input spectrum
or angular momentum is prescribed.

Use traceless Hermitian coordinates and the real bracket
$\{X,Y\}=i[X,Y]$. Write $P=i(A+B+C)$ with degrees 1, 2, 3 respectively.
The target is $i(U+V)$ of degrees 2 and 3. The equation becomes

    U = {4A − 6C, B},       V = 10 {A,C}.

Indeed the spin decomposition of the Hermitian matrices has one copy
of each degree 0 through 3 (Clebsch–Gordan for spin 3/2 with its dual).
The Laplacian eigenvalues are 0, 2, 6, 12. Time reversal Θ acts by
complex conjugation followed by $|m\rangle\mapsto(-1)^{3/2-m}|-m\rangle$.
It squares to −I and negates the three spins. Its conjugation on
Hermitian matrices commutes with rotations and acts by parity of
degree. To see the signs, with Z a unit-axis spin the four zonal
representatives are

    I, Z, Q(Z) = 4Z² − 5I, H(Z) = 20Z³ − 41Z.

At the vertical axis these span the four diagonal eigenspaces by
direct substitution in L. Their rotation orbits span the respective
irreducibles. The bracket of odd and even is even because Θ conjugates
i to −i. The bracket with a spin preserves degree. Expanding [P,LP]
now gives the two equations with the indicated signs.

**Choosing an axis.** Put $Z=n\cdot S$ for a unit vector n. The real
functions $u(n)=\mathrm{tr}(U Q(Z))$ and $v(n)=\mathrm{tr}(V H(Z))$
are spherical harmonics of degrees 2 and 3 respectively, nonzero when
their defining matrices are nonzero. Indeed these maps intertwine
rotations, are injective by the orbit spans, and the rotation Casimir
on the unit sphere is the negative spherical Laplacian.

Suppose U,V are both nonzero. There is a regular zero of v with u > 0.
Take a connected component Ω of u > 0. If v had a fixed sign there,
choose its sign to make it nonnegative. Green's identity would give

    −6 ∫Ω uv = ∫∂Ω (u ∂νv − v ∂νu) ≥ 0,

which is impossible since v cannot vanish on an open set. The boundary
is piecewise smooth: u is a traceless quadratic form, with singular
zeros only at the two kernel directions in the rank-two case. There
it factors into two real linear forms. The normal derivative of u
is nonpositive on the smooth boundary. Thus v changes sign inside Ω.
A zero there can be chosen regular. In local normal coordinates the
first nonzero Taylor term at a critical zero is homogeneous harmonic
by the eigenfunction equation. It has simple angular zeros on the unit
circle (a sine or cosine with phase). Dividing by the leading radial
power and applying the implicit function theorem gives nearby regular
zeros. Analyticity excludes infinite order.

Fix this axis and use its magnetic basis. Since v = 0 the diagonal
of V vanishes. The map $\{Z,\cdot\}$ on degree 3 has only the zonal
kernel, so solve $10\{Z,C_0\}=V$ with zero diagonal. Moreover
$(C_0)_{01}\ne0$ in zero-based increasing magnetic order. Indeed the
two tangent derivatives of v pair V with the rotations of H(Z) by
the two transverse spins. These matrices have only first bands.
The degree-three weight-one line over C is generated by
$[S_+,H(Z)]$, with nonzero outer adjacent entry since the first two
diagonal values of H are −6 and 18. Thus regularity forces a nonzero
outer adjacent entry of V and division by the magnetic gap preserves it.

**Solving the remaining scalar equation.** Take

    A = s Z,    C = C₀/s + s k H(Z),    D = (4A − 6C)/s
      = 4Z − 6k H(Z) − 6δ C₀,    δ = 1/s².

The degree-three equation holds for all positive s and real k. Enforce
$\mathrm{tr}(U D^2)=0$. At δ = 0 the traceless part of D² is
$-4(9k+1)(36k-1)Q(Z)$, by its diagonal entries. Hence k = 1/36
is a simple root since u > 0. The implicit function theorem supplies
a real root k(δ) for every sufficiently small positive δ. At δ = 0
this branch starts at D = diag(−5,−5,5,5). Therefore the derivative
of $(D^2)_{01}$ along the branch is $60(C_0)_{01}\ne0$.
In particular D² is nonscalar for all sufficiently large s.

**Linear solve.** For any odd Hermitian D with D² nonscalar the map
$B\mapsto\{D,B\}$ on degree 2 has rank four. Its kernel is spanned
by the traceless part of D². Indeed Θ pairs opposite eigenvalues of D.
There are two distinct absolute eigenvalues, each giving a two-dimensional
Θ-stable eigenspace of D². This includes a possible zero pair.
A commuting even Hermitian matrix preserves each plane and is scalar
there: every eigenvector and its orthogonal Θ partner share an eigenvalue.
Conversely both plane projections commute with D. Imposing trace zero
leaves precisely the claimed line. The map is skew-adjoint in the trace
inner product, so our scalar equation is exactly solvability of
$s\{D,B\}=U$. Adding any kernel vector to B preserves both equations.

If U = 0, take any zero of the odd function v, solve for C₀ as above,
and use B = 0, k = 0. If V = 0 and U is nonzero, choose an axis with
u = 0 by the zero mean of the harmonic. Use C = 0 and D = 4Z, whose
square is nonscalar, and apply the same linear solve. This completes
the construction. In every case $W=LP$ is the requested input.

The test below uses both scalar roots for two transverse choices of C₀
and checks the original commutator in the ladder basis. It also checks
a scale at which the scalar equation has no real root. The argument
does not assert that arbitrary scales work or decide sizes above four.

## All sizes: one harmonic or two evaluations

For every size, a reduced real target in any one harmonic degree is
attained by a single evaluation. For an arbitrary reduced real target
**two evaluations suffice in sum**, with prescribed perpendicular spin
directions. Their spin amplitudes can be fixed uniformly on a target
ball. The second statement leaves open whether one evaluation always
suffices above size four.

Use Hermitian **vorticity** coordinates: write W = iX and Q(W) = i q(X),
so q(X) = {L⁻¹X,X} with the bracket above. Let H denote the traceless
spin complement, and take unnormalized Hilbert–Schmidt norms throughout,
using the square sum on pairs. In particular a spin matrix is not
normalized to unit matrix norm. The standard Clebsch–Gordan decomposition
for spin (N−1)/2 times its dual gives one copy of each degree ℓ from
0 to N−1. On H the degrees start at 2, with L eigenvalues λ = ℓ(ℓ+1).
For a unit axis n put Z = n·S and Jₙ = {Z,·}. On degree ℓ the
skew-adjoint Jₙ has complex weights im for integers −ℓ ≤ m ≤ ℓ,
each once. These conventions agree with the ladder formula above.

### One degree

Given a target T in degree ℓ ≥ 2, choose a unit zonal vector in that
degree for the vertical axis. Rotate it to axis n and pair with T.
This real continuous function on the sphere is well defined because
the stabilizer fixes the zonal line pointwise. It has mean zero since
the averaged vector is rotation invariant in a nontrivial irreducible.
Choose a zero. Then T is orthogonal to ker Jₙ within the degree.
For any s > 0 solve

    s β Jₙ h = T,       β = 1/2 − 1/λ,

taking h orthogonal to the kernel. This gives ‖h‖ ≤ ‖T‖/(sβ) and
q(sZ+h) = T exactly: the self-bracket of h vanishes since L⁻¹h = h/λ.
The same remains true after adding a zonal vector of this degree to h.

### A bounded two-evaluation construction

Let S₁,S₂,S₃ be spins about an orthonormal frame. For T in H and
s > 0 with s² ≥ 12‖T‖, there exist h₁,h₂ in H such that

    q(sS₁+h₁) + q(sS₂+h₂) = T,
    ‖(h₁,h₂)‖ ≤ 3√2 ‖T‖/s.

In particular, spin directions and amplitudes are set before solving
for the corrections. For N = 2 the assertion is trivial. For N ≥ 3
let A = I/2 − L⁻¹ on H and write Jⱼ for the three spin actions.
The left side is s D h + B(h), where

    D h = J₁ A h₁ + J₂ A h₂,       B(h) = q(h₁) + q(h₂).

Both terms lie in H by spin invariance and the angular momentum
constraints. On degree ℓ and magnetic weight m about axis three,

    D D* = A² (L + J₃²) = β²(λ − m²) I.

Indeed A commutes with the actions, and L = −Σ Jⱼ². The least
eigenvalue is 2/9, attained for ℓ = 2, |m| = 2, since β increases
and λ − m² ≥ ℓ. Thus R = D* (D D*)⁻¹ is a right inverse with
sharp operator norm a = 3/√2. The formula also specifies its action
using only harmonic multipliers and spin actions.

By ‖L⁻¹‖ ≤ 1/6 on H and the elementary product bound for the
Hilbert–Schmidt norm, ‖B(h)‖ ≤ ‖h‖²/3. Expanding differences and
using Cauchy–Schwarz across the pair gives

    ‖B(h) − B(k)‖ ≤ (‖h‖ + ‖k‖) ‖h−k‖ / 3.

Iterate h ↦ R(T−B(h))/s from zero. On the closed ball of radius
ρ = 2a‖T‖/s the Lipschitz bound is 2aρ/(3s) = 6‖T‖/s² ≤ 1/2.
The first iterate has norm at most ρ/2, hence the ball maps to itself.
Contraction gives the claimed exact solution. After j iterations
the distance to this fixed point is at most 2^(−j)ρ. This is an
iteration estimate, with no assertion of finite exact termination,
uniqueness outside the chosen right-inverse construction, or a cost
bound for the harmonic transforms. The two inputs generally differ.
Adding the two outputs does not implement a single field evaluation.

The checker tests both constructions on highest weights through size
eight. At size five it independently builds the full linear operator
on matrix units, checks the right-inverse identity on the entire
21-dimensional complement and verifies two strictly decreasing nonzero
residuals for a mixed degree-two and degree-three target.

## One evaluation for a mixed-degree subspace at every size

In the magnetic basis, **every real skew-symmetric matrix orthogonal
to the spin generators** occurs as Q(W) with W purely imaginary
symmetric. This gives a linear target space of real dimension
N(N−1)/2 − 1, allowing arbitrary mixtures of degrees. Conjugating
both sides by the spin representation gives the same result in
any rotated frame. No assertion about coverage by the union of
these frames is needed.

Use the preceding Hermitian vorticity coordinates. Write Z = S₃.
Within H let K consist of imaginary skew-symmetric Hermitian matrices,
E of real symmetric matrices with zero diagonal, and D of real
diagonal matrices. The physical targets above are iT for T in K.
The spaces K and E both have dimension N(N−1)/2 − 1, since only
S₂ imposes an orthogonality condition on the first and only S₁ on
the second. D has dimension N−2 by trace and Z orthogonality.

**Linear inverse.** L preserves transpose and offsets. Its inverse
on H preserves K, E and D as well. The map

    M = J₃ (I/2 − L⁻¹) : E → K

is invertible. Indeed J₃ maps E into K and its absolute magnetic gaps
are at least one off the diagonal. The other factor has eigenvalues
at least 1/3. Thus ‖M⁻¹‖ ≤ 3, with equality for N ≥ 3 on the
degree-two first band (take S₁Z + ZS₁ in E). Explicitly divide entry
(j,k) of the target by i(j−k) off the diagonal and invert I/2 − L⁻¹
on the result. J₃ kills D.

**Prescribed spin and free diagonal.** Let s > 0 and ‖T‖ ≤ s²/24.
For every d in D with ‖d‖ ≤ s/8 there is a unique h in E+D with
diagonal d and ‖h‖ ≤ s/4 satisfying

    q(sZ + h) = T.

Indeed q(h) lies in K because the commutator of real symmetric
matrices is real skew-symmetric and angular momentum is conserved.
The equation is s M(h−d) + q(h) = T. On the ball of radius s/4
iterate

    h ↦ d + M⁻¹(T − q(h))/s.

The Lipschitz constant is at most 1/2 by the earlier bilinear estimate.
The image lies in the ball since the two summands are orthogonal:
their norms are at most s/8 and 3(s²/24 + s²/48)/s = 3s/16,
and √13/16 < 1/4. This proves existence and uniqueness in the
specified ball. In particular the spin projection of W stays equal
to i s Z across an (N−2)-parameter family with distinct diagonals.
At d = 0 the solution satisfies ‖h‖ ≤ 6‖T‖/s by summing the
geometric error bound from the zero start.

The derivative in E alone is an isomorphism to K at each such
solution: composing with (sM)⁻¹ gives identity plus an operator
of norm at most 1/2. Thus at fixed spin the local symmetric fibre
is an analytic graph over D, by the implicit function theorem.
This rank statement concerns the symmetric restriction. The earlier
transpose rank bound still applies to the full derivative.

The size-five test checks the linear inverse on a basis of K, equality
in the norm bound, and three strict decreases in the full residual
at each of two diagonal choices for the same mixed target. The finite
iterates have nonzero residual. Exact existence follows from contraction.

## Holding all three angular momenta fixed

The preceding symmetric construction restricts both inputs and targets.
Here we allow **every variation orthogonal to spin** and measure rank
against the entire spin complement. Fix the projection of X onto the
spin space, writing X = A + H₀ in Hermitian **stream** coordinates
P = iX. Since L acts as 2 on spin, this is equivalent to fixing the
three angular momenta of W = LP. No other invariants are fixed.

For **real** prescribed spin the exact maximum ranks are:

| N | Zero spin | Any nonzero spin | Target dimension |
| --- | ---: | ---: | ---: |
| 2 | 0 | 0 | 0 |
| 3 | 0 | 4 | 5 |
| 4 | 5 | 11 | 12 |
| N ≥ 5 | N²−4 | N²−4 | N²−4 |

The last row follows from exact certificates at sizes five and six
and the general proof below for N ≥ 7. It implies a real open set
with local analytic inverses and complex dominance after complexifying
each fixed real slice. Global surjectivity does not follow.

**Upper bounds at small sizes.** At size three H₀ has degree two
only. In Hermitian output coordinates the field is 4{A,H₀}.
A nonzero spin has one zonal kernel direction and rank four.
At size four use the equations for U,V above. At A = 0 only U
remains. For fixed nonzero A, V = 10{A,C} varies in a six-dimensional
subspace of degree three. Adding the five possible dimensions of U
gives at most eleven. The witnesses below attain both bounds.

**Certificates through size ten.** In the rational ladder basis used earlier, put
Z = 2S₃ and use the raising matrix with subdiagonal entries one.
Start from the Hermitian seed with diagonal j³ and lower entries
(j+1)²+k+i(k+1)² for j > k, indexing from zero. Complete the upper
triangle by the metric in the script. Project out I, Z and the two
ladder matrices by trace pairing. Denote the result by X₀. The two
test points are X₀ and X₀+Z.

For every matrix unit H stack the entries of

    [H,LX] + [X,LH]

with tr(H), tr(ZH), tr(S₊H), tr(S₋H). Subtract four from the rank
of this stack to get the derivative rank on the constraint kernel,
by rank-nullity. The four functionals are independent. The sign of
the stream field does not affect rank. This calculation complexifies
a real derivative at a physical point: Hermitian variations span
the complex matrix space over C and the constraint kernel is the
complexification of the real spin complement.

The script reduces the Gaussian rational entries modulo 1009 with
i mapped to 469, checking the square relation and inverting each
denominator. A nonzero minor remains evidence of a nonzero minor in
characteristic zero. These lower bounds meet the upper bounds, so
there is no inference from a vanishing modular minor. For sizes three
through five the script also checks every column by central differences
and recomputes rank over characteristic zero. Rotating and scaling
X₀+Z gives every prescribed nonzero spin since the field is equivariant
and homogeneous quadratic. The fixed-spin variation space is preserved.

### Why the fixed-spin maximum persists for every N ≥ 5

The independent exact certificates above cover N = 5 and 6.
For N ≥ 7 we construct a zero-spin real stream with invertible reduced
derivative.
Use the tridiagonal coordinates above, writing each Hermitian triple
in real coordinates (aⱼ, Re bⱼ, Im bⱼ). The zero-spin condition is

    Σ dⱼ vⱼ = 0.

Indeed pairing the diagonal with S₃ gives half the weighted sum of
its differences by telescoping. Pairing the first bands with the
two transverse spins gives the other two constraints. The same
condition applies to variations.

**Low bands.** On this linear space take generic triples. Every
consecutive triple is a basis: any three vectors can be prescribed
since r = N−1 ≥ 6 leaves a fourth to satisfy the relation. On the
three-dimensional kernel of the low-band derivative described earlier,
the derivative of the weighted sum has columns

    Σ (−1)ʲ dⱼ vⱼ,      d₀ v₁,      dᵣ₋₁ vᵣ₋₂.

They too are generically independent. Modulo the weighted-sum row,
the alternating row and the two coordinate rows at 1 and r−2 are
independent because indices 0 and 3 remain and have opposite
parities. This step would fail for N = 6, where indices 1 and 3
are selected and all remaining indices are even.
Thus one can map these three independent classes to a basis by choosing
the three rows of the matrix of triples. Consequently the constrained
low block is square and invertible.

**High bands.** It suffices to show that each positive offset k ≥ 2
has determinant not identically zero as a polynomial on the space of
traceless zero-spin real diagonals D. The negative offsets follow by
adjoint. Write ΔD for the vector of differences Dⱼ₊ₖ − Dⱼ and Lₖ
for L on that band. The limiting block is

    Mₖ(D) = diag(ΔD) Lₖ − diag(Δ(LD)).

Use D₀ = S₃² with its scalar part removed. Then LD₀ = 6D₀ and
ΔD₀ = k(2mⱼ+k). In the ordinary orthonormal magnetic basis Lₖ is
self-adjoint with one eigenvalue ℓ(ℓ+1) for each k ≤ ℓ < N.
This follows from the weight decomposition above. Thus Lₖ−6I is
invertible for k > 2. For k = 2 it has one-dimensional kernel
generated by the entries of S₊², all nonzero.

If ΔD₀ has a zero, it occurs at exactly one row p, joining magnetic
values −k/2 and k/2. The block has corank one with left kernel the
p-th coordinate. For k > 2 a right kernel vector is
w = (Lₖ−6I)⁻¹ eₚ, with wₚ > 0 by positivity. For k = 2 take the
S₊² vector w: deleting row p does not lower the rank of Lₖ−6I
because its unique left relation has nonzero p-th coefficient.

Perturb by an allowed diagonal D₁ with ΔD₁ at p zero but
Δ(LD₁) at p nonzero. Such a perturbation exists when the difference
of the two diagonal coordinate vectors, denoted u, satisfies
Lu outside span(u,S₃,I). To check this, restrict to the positive
magnetic values. Both u and Lu are odd under m ↦ −m. Away from
k/2 the entries of Lu are supported on the adjacent positive
values only, and at least one is nonzero by the ladder formula
(for k = 2 the central value is zero and the outer neighbour exists).
If any other positive value remains, equality with a multiple of
S₃ off the support of u is impossible. With at least four positive
values this always applies. For N = 7 only k = 4 needs a further
check: taking u positive at 2, the entries of Lu at 1 and 3 are
−10 and −6, not proportional to 1 and 3. Thus one can take D₁
to be the nonzero orthogonal projection of Lu onto the complement
of span(u,S₃,I), by self-adjointness. Then the p-th component of Mₖ(D₁)w is
nonzero. This lifts the simple rank defect by the determinant
derivative formula.

When there is no zero row only k = 2 still needs work, and N is
even. Take D₁ given by

    p(m) = m⁴ − (3N²−13)m²/14

with its scalar part removed. It is spin-orthogonal by parity and
LD₁ = 20D₁ by the ladder formula. The left kernel vector is now
diag(ΔD₀)⁻¹ w. Pairing it with M₂(D₁)w gives −14 times

    Σ dⱼ dⱼ₊₁ (p(mⱼ+2)−p(mⱼ))/(4(mⱼ+1))
      = −N(N²−16)(N²−4)(N²−1)/210,

where j runs from 0 to N−3. The checker verifies the polynomial sum.
This is nonzero for even N ≥ 6.

**Combination.** The projection from the constrained triples onto
the allowed diagonals is onto. The finitely many nonvanishing
polynomial conditions therefore hold simultaneously over the reals.
Scale the first bands by t as in the earlier limit proof. Both
the stream and variation scaling preserve the zero-spin constraint.
The same block triangular limit now has invertible diagonal blocks
on the constrained spaces. Small nonzero t gives the desired X₀.
At any prescribed spin A the derivative at A + rX₀ divided by r
converges to that at X₀ as r tends to infinity. Hence every such
slice has full maximum rank.

**A common open set of directions at large amplitude.** For each
N ≥ 5, let f be the Hermitian output map in stream
coordinates and T₀ = f(X₀). This is nonzero by homogeneity and
invertibility on the zero-spin slice. The parameterized inverse
function theorem applied to

    (A,H₀) ↦ (A, f(A+H₀))

at (0,X₀) supplies neighbourhoods of 0 and T₀ whose product admits
an analytic inverse branch. For any fixed A and sufficiently large
positive r, solve there for (A/r,T), then multiply the resulting
stream by r. This reaches **every** r²T in the indicated neighbourhood
of directions at the originally prescribed spin. The lower threshold
on r is uniform for A in any bounded set. Two distinct branches
exist after shrinking neighbourhoods, by using X₀ and −X₀ separately.
They need not be negatives at nonzero spin. This argument controls
an open cone at large radius, without prescribing an arbitrary direction.

## Certified local inverses with explicit radii

For N ≥ 5 write V for the traceless Hermitian spin complement and
f(X) = i[X,LX], so F(iX) = i f(X). Use the physical Hilbert–Schmidt
norm, with squared norm tr(X²) even in the rescaled ladder basis.
The spin A below belongs to the Hermitian **stream**. The corresponding
vorticity spin is 2A in Hermitian coordinates.

**Finding a centre in polynomially many trials.** Write J for
Df(X) restricted to V and m = N²−4. For sizes 5 and 6 the checker
directly verifies one dense integer seed in its real basis. For N ≥ 7
put r = N−1 and use the following three-parameter tridiagonal family.
Define the column of polynomials

    Pⱼ(s) = sʲ − (Σ dᵢ sⁱ)/(Σ dᵢ),    0 ≤ j < r.

Use triples (a, Re b, Im b) with columns

    a = ΔD₀ + u P(s),    Re b = t P′(s),    Im b = t P″(s),

where Δ here means successive differences and D₀ is the centred
square of S₃. All three columns have weighted sum zero.

First put t = 1. Multiply the r−2 consecutive triple determinants,
the one determinant of the three weighted-sum derivative columns
above, and all positive high determinants det Mₖ, k ≥ 2. This
product is a **nonzero polynomial** in s and u for two reasons.

* Each low determinant uses three independent linear functionals on
  the weighted-sum kernel by the low-band proof. Its coefficient of
  u is the Wronskian of those functionals applied to P. The coefficients
  of P span the kernel, being projections of the standard basis, so
  the three polynomials are independent. Their Wronskian is nonzero
  in characteristic zero. Indeed row reduction gives distinct leading
  degrees, and the leading coefficient then contains the nonzero
  Vandermonde product of those degrees.
* Each high determinant either is nonzero at u = 0 or has nonzero
  differential there in the space of allowed diagonals, by the
  simple-defect perturbations above. In the second case its coefficient
  of u is nonzero as a polynomial in s because the coefficients of P
  span all allowed differences. Recovering a traceless diagonal from
  its differences is linear.

Put D = 3(r−1) + (N−1)(N−2)/2, the sum of the matrix orders.
The degrees in s and u are at most (r−1)D and D respectively.
Thus some pair from s = 2 through (r−1)D+2 and u = 1 through D+1
works by univariate interpolation in each variable. For this pair
the block limit proves that det J is nonzero as a polynomial in t.
Its degree is at most m since the unscaled derivative is affine in t.
Trying t = 1 through m+1 therefore suffices. The checker can simply
test det J directly throughout this grid and stop at the first success.
This takes at most ((r−1)D+1)(D+1)(m+1) = O(N⁷) full determinant
tests. This bound counts candidates, not arithmetic operations.
Starting at s = 2 avoids the degenerate P(1) = 0.

In the rational ladder coordinates it uses
the diagonal metric with first entry 1 and successive ratios dⱼ.
Conjugation by its positive square root restores ordinary Hermitian
matrices. For the basis B the physical Gram matrix has entries
Gᵢⱼ = tr(Bᵢ Bⱼ).

**Certificate.** At a regular centre X in V, take positive constants

    a² = tr(G⁻¹ (J⁻¹)ᵀ G J⁻¹)
    β = 2N(N−1),    ρ = 1/(4βa),    η = ρ/(2a).

The Hilbert–Schmidt norm a of the inverse bounds its operator norm.
The largest Laplacian eigenvalue is N(N−1), and the commutator
norm is bounded by twice the product of norms. Polarization thus gives

    ‖f(h)‖ ≤ β‖h‖²
    ‖f(h)−f(k)‖ ≤ β(‖h‖+‖k‖)‖h−k‖
    ‖Df(X)‖ ≤ 2β‖X‖.

For either sign s = ±1 solve f(sX+A+h) = f(X)+e with h in V
by iterating from zero on the closed radius ρ ball in V,

    h ↦ s J⁻¹ (e − s Df(X)[A] − f(A+h)).

All outputs inside the parentheses lie in V for e in V by spin
conservation. At zero spin, ‖e‖ ≤ η gives image norm at most
3ρ/4 and contraction factor at most 1/2. More generally require

    ‖A‖ ≤ ρ/2,     ‖e‖ + 2β‖X‖ ‖A‖ ≤ η/2.

Then the image norm is at most ρ/4 + 9ρ/16 = 13ρ/16 and the
factor at most 3/4. Each ball gives a unique solution by contraction.
They are disjoint since 1 ≤ a‖J‖ ≤ 2aβ‖X‖ implies ‖X‖ ≥ 2ρ.
The distance to the solution is at most four times the norm of
the next step, by the geometric series bound.

In particular, for arbitrary prescribed A and positive r satisfying

    r ≥ max(2‖A‖/ρ, 8β‖X‖ ‖A‖/η),

use A/r in the iteration and multiply the two streams by r.
This reaches every target r²(f(X)+e) with ‖e‖ ≤ η/4. The bounds
depend on the chosen centre and size. They give no global count of
preimages or guarantee for all directions.

The function `inverse_certificate(n)` returns X, the ladder metric,
B, the coordinate inverse J⁻¹, ρ² and η². The entry point exercises
sizes 5 through 8, including exact first steps on both branches at
nonzero spin. The contraction argument supplies convergence.

## Reproduction

Run `python3 checks/verify_sphere_inversion.py` at the Workshop root.
The check uses ladder matrices rescaled to rational entries and exact arithmetic.
It also tests the Cartesian inverse on a rotated example. See
[all three operators](FIELD_JACOBIAN.md) for separate witnesses and
[the size-four torus](TORUS_FOUR_FIBRE.md) for a different obstruction.
