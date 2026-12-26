# Recovering a torus state from two derivatives

For [#202](https://github.com/todd866/nine-fourths/issues/202) use the
[Zeitlin equation and symbols](https://github.com/todd866/workshop/blob/dd89ff7b1537c5123b92a3b954649188736da953/note/note.tex#L92-L125).
Velocity here means the matrix derivative Y = W′, and acceleration
means A = W″ at the same time. The state W is traceless skew-Hermitian.

**Result.** For the centred torus at N ≥ 4 and the double commutator
at N ≥ 5, generic states are uniquely determined among *all* states
by (Y,A). Reconstruction is a linear solve followed by a consistency
check. Even one generic scalar measurement of A suffices for generic
states if Y is known, though the linear solve uses all of A.
At composite sizes a nonstationary exception can persist for all time.
At N ≡ 2 mod 4, N ≥ 6, even fixing energy and spectrum leaves a
circle of exceptions. More generally the coprime construction gives
at least ω(N)−1 continuous parameters whenever N has ω(N) ≥ 2
distinct prime divisors.

With controlled changes of the initial state, a separate
[active reconstruction](#active-reconstruction) below works even
at singular states with two explicit perturbations for N ≥ 3.

## Linear reconstruction

Write Q(W) = [L⁻¹W,W] and J(Y)H = [L⁻¹Y,H]+[L⁻¹H,Y].
The derivative is symmetric in the base point and variation. Thus

    A = J(W)Y = J(Y)W.

Whenever det J(Y) ≠ 0, solve J(Y)W = A. The data are consistent
exactly when Q(W) = Y for this candidate. Sufficiency follows by
starting the ODE at W. Necessity and uniqueness follow from the
displayed identity. The test also works over the complexification.
The determinant to test is at the **observed velocity**.

By [torus dominance](TORUS_DOMINANCE.md) det J is a nonzero polynomial
and Q has Zariski dense image. Hence det J(Q(W)) is also a nonzero
polynomial. Its nonvanishing defines a dense open set on both the
complex space and the real form. No inversion of the many-valued
quadratic map is needed on this set.

For the scalar assertion let n = N²−1. Restrict velocities to a
nonempty complex Zariski open set on which the fibres are finite
and J(Y) is invertible. The set of ordered distinct pairs of states
over the same such Y has dimension at most n by finite fibres.
For each pair the acceleration difference J(Y)(W₁−W₂) is nonzero,
so linear functionals annihilating it form a hyperplane of dimension
n−1. The incidence set of pairs and such functionals therefore has
dimension at most 2n−1. Project to (functional, Y) and take the
Zariski closure. Its dimension is still at most 2n−1. Thus for a
generic fixed functional the bad velocities lie in a proper algebraic
subset, by the fibre dimension theorem. Real choices are available by
Zariski density, and dominance pulls the velocity condition back to
generic states. This gives no specific universally successful sensor.

## A uniform bound including the 100-branch example

Use [the centred size-four coordinates](TORUS_MULTIPLICITY.md).
Set H(Kx) = 2L H(x), W = i H(Kx)/2, Y = i H(y)/2,
A = i H(a)/2. Then y = F(x), x′ = K⁻¹y and

    a = M(y)x,    M(y) = DF(K⁻¹y).

Use induced infinity norms. At the integer target y₀ in the linked
note the exact checker gives

    det M(y₀) = −41542551203970449593035915264 / 1953125,
    ‖M(y₀)⁻¹‖ < 4,   ‖K⁻¹‖ = 7/8,   ‖M(y)‖ ≤ 140 ‖y‖.

The last inequality uses the verified bilinear bound 160.
For ‖y−y₀‖ ≤ 1/1120 the relative perturbation is at most 1/2,
so ‖M(y)⁻¹‖ ≤ 8 by the geometric series. This covers the entire
radius 10⁻⁸ example, including any additional unknown solutions.
For a second velocity ỹ in the larger ball and acceleration ã,
the linear reconstruction x̃ satisfies

    ‖x̃−x‖ ≤ 8 (‖ã−a‖ + 140 ‖ỹ−y‖ ‖x‖).

This follows by applying M(ỹ)⁻¹ to the difference of equations.
The bound concerns reconstruction error. Arbitrary noisy data can
still fail the quadratic consistency check.

## Two velocity samples with a state bound

A derivative sensor is unnecessary for uniqueness at sufficiently
small positive delay if the initial norm is bounded. Use Frobenius
norms and any size with invertible J(Y). Suppose two initial states
of norm at most R > 0 give the same Y. Put c = 4‖L⁻¹‖R,
m = 1/‖J(Y)⁻¹‖ and Δ = W₁(0)−W₂(0). For 0 < t ≤ 1/(2c),

    ‖W₁′(t)−W₂′(t)‖ ≥ t (m − (9/4)c²t) ‖Δ‖.

Indeed isospectrality preserves the norm bound. On that ball
‖J(W)‖ ≤ c, ‖Q(W)‖ ≤ cR/2 and ‖D²Q‖ ≤ c/R by the commutator
inequality. The acceleration map J(W)Q(W) is therefore Lipschitz
with constant 3c²/2. Gronwall gives ‖W₁(s)−W₂(s)‖ ≤ 2‖Δ‖ up
to t, hence ‖W₁′(s)−W₂′(s)‖ ≤ 2c‖Δ‖. To bound the change of
the acceleration difference, use J(W)Q(W) = J(Q(W))W. Writing
D(s) = W₁(s)−W₂(s), the difference minus J(Y)Δ is

    J(W₁′(s)−Y) Δ + J(W₁′(s))(D(s)−Δ) + J(W₁′(s)−W₂′(s)) W₂(s).

Here ‖W₁′(s)−Y‖ ≤ sc²R/2, ‖D(s)−Δ‖ ≤ 2sc‖Δ‖ and the last
velocity difference is at most 3sc²‖Δ‖ by integrating the acceleration
difference. Thus the three terms together are bounded by (9/2)sc²‖Δ‖.
Integrating gives an error at most (9/4)c²t²‖Δ‖. Thus the two
samples distinguish all such states when t < 4m/(9c²).

## Nonstationary failure at composite sizes

Let N = dm with d,m ≥ 2. The algebra generated by U and Vᵈ
is spanned by modes whose second index is divisible by d. It is
closed under adjoint and invariant under L and its traceless inverse.
The traceless skew-Hermitian matrix C = i(Uᵐ+U⁻ᵐ) is nonzero and
central in this algebra, and L⁻¹C is a scalar multiple of C.
Consequently every solution in the algebra has companions W(t)+rC
for all real r, with identical velocity histories. For a nonstationary
example start with stream i(U+U⁻¹+Vᵈ+V⁻ᵈ). The two pairs have
different weights s(1) and s(d), and their commutator is nonzero
by the clock and shift relation (coincident shifts at m = 2 add).
This applies to both symbols, including centred N = 4. The exceptional
histories necessarily have singular J(Y).

## A circle with fixed spectrum and energy

Take N = 2m with m odd and m ≥ 3. For **either** symbol there is
a circle of distinct solutions with identical nonconstant W′(t),
the same vorticity spectrum and the same kinetic energy. Thus adding
these invariants to an arbitrarily long exact velocity record still
does not identify the initial matrix everywhere. The examples are
unitarily conjugate, so this statement concerns matrix recovery in
a fixed basis. It does not separate unitary orbits.

**Two commuting algebras.** Let A = Uᵐ and B = Vᵐ. Both are
traceless Hermitian involutions, with AB = −BA since
q^(m²) = (−1)^m. Each commutes with the entire algebra D generated
by U²,V². The even-even modes span D, which is closed under adjoint
and invariant under L and its traceless inverse. Neither A nor B
belongs to D, and both are Hilbert–Schmidt orthogonal to D by
Fourier orthogonality. Their common eigenvalue under L is s(m).

For any solution W₀ in D and any fixed ρ > 0 put

    C(θ) = cos(θ) A + sin(θ) B,
    Wθ(t) = W₀(t) + iρ C(θ).

The added stream is iρ C(θ)/s(m). Both mixed commutators vanish
and the added stream commutes with the added state. Consequently
Wθ solves the equation with exactly W₀′ at every time. Distinct
angles modulo 2π give distinct matrices by linear independence.
In fact allowing arbitrary real coefficients of iA,iB gives a
whole plane of velocity ambiguity before fixing invariants.

**Invariants.** C(θ)² = I. In the convention
−Tr(W L⁻¹W)/2 the energy increment is Nρ²/(2s(m)), with zero
cross terms. Moreover BA is skew-Hermitian with square −I, so

    Rθ = cos(θ/2) I + sin(θ/2) BA

is unitary, fixes D pointwise by conjugation and takes A to C(θ).
This proves equality of all spectra across θ by a single constant
conjugation for each history. It does not require L to commute
with arbitrary unitary conjugations.

**Moving example.** Take E = U² and G = V². Use initial stream
i(X+Y) with X = E+E* and Y = EG+(EG)*. Their weights are s(2)
and 2s(2). In [X,Y] the mode U⁴V² has coefficient 1−q^(−4),
which is nonzero since m is odd and greater than one. The other
products have labels (0,2), (0,−2) or (−4,−2), all different
from (4,2) modulo N. Hence W₀′(0) ≠ 0. A nonzero constant
derivative for all time would contradict conservation of the
Frobenius norm. For m even A and B commute and C(θ)² generally
differs from I. This parity check limits this construction only.

## Which conjugations preserve the equation?

For either torus symbol and N ≥ 5, exactly **4N² distinct unitary
conjugation maps** satisfy Q(SW) = S Q(W) for all traceless
skew-Hermitian W, where S acts by conjugation by a fixed unitary.
They are the clock and shift translations followed by quarter turns.
Scalar multiples of the implementing unitary give the same map.

**Recovering the operator from the field.** Set
T = S⁻¹ L⁻¹ S − L⁻¹ on the real Lie algebra su(N). Since S preserves
brackets, equivariance gives [TW,W] = 0 for every W. Polarization
gives [TX,Y] = [X,TY]. The map T is self-adjoint for the invariant
inner product −Tr(XY), since L is a real Fourier multiplier with
opposite modes equally weighted and S is orthogonal. Distinct
eigenspaces of T therefore commute with one another. Each is an
ideal, since the bracket of two elements in it is orthogonal to
every other eigenspace by invariance. Simplicity of su(N) forces
T to be scalar, and its operator trace vanishes by similarity.
Hence T = 0. Conversely commuting with L suffices for equivariance.

**Restricting the generators.** Complexify and take the lowest
positive eigenspace of L. For both symbols this is precisely the
span of U,U⁻¹,V,V⁻¹. A unitary in this span has only one nonzero
coefficient. Indeed in the product with its adjoint, the coefficients
at labels (2,0) and (0,2) each come from just one ordered pair
for N ≥ 5. Their vanishing rules out opposite terms on either
axis. If one term on each axis survives, their cross term also
has a unique label and cannot vanish.

Thus SU and SV (meaning the images under S) are each an axial
generator or inverse times an Nth root of unity by their Nth powers.
The relation UV = qVU requires the determinant of the two axial
labels to equal 1 modulo N. This leaves the four oriented quarter
turns. All are realized since the Fourier matrix with entries
q^(jk)/√N sends U to V⁻¹ and V to U by conjugation. Conjugating
by powers of U and V supplies both phases independently. These
actions preserve the symbol, and the two images determine the
map on every mode. This proves the count.

**Quotient of the moving example.** For the preceding N = 2m
with m odd, consider the specific initial stream i(X+Y) and
fixed ρ > 0. The even-even modes are preserved by every listed
symmetry, separately from the span of A,B. Since the axial pair
in X cannot move to the other axis while preserving the even-even
part, only the identity and half turn are possible on labels.
They send A and B to themselves up to independent signs. All four
sign choices occur since conjugations by A and B fix the whole
moving algebra pointwise. Consequently two histories on this
circle are related by a global unitary symmetry exactly when
their absolute cosines agree. The closed interval [0,π/2] thus
parametrizes inequivalent histories, even with the spectrum,
energy and entire velocity record fixed. This classifies only
unitary conjugations preserving the vector field on all states.

For an explicit stabilizer check, write U ↦ qʲ Uᵉ and V ↦ qᵏ Vᵉ
with e = ±1. The axial condition is 2j = 0 modulo N. Since
(EG)* = q⁻⁴ E⁻¹G⁻¹, the second condition is 2(j+k) = 0 for
e = 1 or 2(j+k) = −4 for e = −1. This gives eight maps fixing
the moving part, inducing four sign pairs.

## A two-dimensional ambiguity including odd sizes

Let N = 3m with m ≥ 4 and 3 not dividing m. This includes
15, 21, 33 and 39. For either symbol there is a smooth surface
of initial states sharing the same **nonconstant velocity history,
energy and spectrum**. A two-dimensional ambiguity survives the
finite group of full-field unitary symmetries just classified.

**Commuting factors.** Set A = Uᵐ, B = Vᵐ, E = U³, G = V³.
The first pair commutes with the second pair. In clock indices
(j mod 3, j mod m), which label the basis bijectively, A and B
act only on the first factor and E and G only on the second.
Indeed A reads the first index and B adds m to it modulo 3,
while E reads the second index and G adds 3 to it modulo m.
Each pair generates the full matrix algebra on its own factor
by distinct diagonal labels and transitive shifts.

Let Z(t) solve the equation in the second algebra, which is
invariant under the Fourier multiplier and its traceless inverse.
Start with stream i(X+Y), X = E+E*, Y = EG+(EG)*. The weights
are s(3) and 2s(3). The term at (6,3) in [X,Y] has coefficient
1−q⁻⁹ and does not collide with (0,±3) or (−6,−3). This proves
motion, and norm conservation excludes a constant nonzero velocity.

**Hidden factor.** For complex a,b put

    H = aA + conjugate(a) A* + bB + conjugate(b) B*,
    W(t) = Z(t) + iH.

All four modes have weight s(m), so the added state is steady
and both mixed commutators vanish. Thus W′ = Z′ for all time.
On the three-dimensional factor the characteristic polynomial is

    T³ − 3(|a|²+|b|²) T − 2 Re(a³+b³).

Indeed the trace is zero, the trace of the square is six times
the squared coefficient norm and only pure cubes contribute
to the trace of the cube. Every other word of length three has
nonzero total label modulo three. Newton's identities give the
formula. On fixing

    |a|²+|b|² = 1,    Re(a³+b³) = 0,

the hidden eigenvalues are 0 and ±√3. The full eigenvalues are
the pairwise sums of the second-factor eigenvalues and i times
these three numbers. The energy increment is N/s(m) by trace
orthogonality. As before, arbitrary unitary conjugation can
transport the histories by acting on just the hidden factor.

The two real constraints have independent gradients at (i,0),
in the imaginary and real a directions respectively. The implicit
function theorem gives a surface there, embedded in the state
space by independence of the four Fourier modes. For a concrete
curve take a = i cos θ, b = i sin θ. The finite symmetry quotient
preserves dimension. Explicitly the moving axial term rules out
axis swaps, so on the hidden coefficients only multiplication by
cube roots and possible simultaneous conjugation remain. Away
from zero coefficients and the finitely many fixed phase lines
of these reflections a sufficiently small surface patch has
no distinct equivalent points. Such points exist near (i,0)
by taking small nonzero b on the displayed curve.

**Limits.** At m = 2, E and G are anticommuting involutions
and EG+(EG)* vanishes. At m = 3 the two hidden generators commute
and their nine joint characters each occur once (diagonalize the
shift on each clock residue class). For (a,b) = (i,0) and
(3i/5,4i/5) the two scalar constraints still hold but the fourth
traces differ. Thus the cubic argument cannot simply drop the
coprimality hypothesis. These exclusions concern this construction.

## Independent ambiguities from coprime factors

For either symbol, suppose N is a product of pairwise coprime
integers m,d₁,…,dₖ, with m ≥ 3 and every dᵢ ≥ 2. There is a
family of states with **one common nonconstant velocity history,
one energy and one spectrum**, of dimension at least

    k + #{i : dᵢ = 3 or 4}.

This lower bound survives the finite group of global unitary
symmetries. For example N = 35 gives one parameter, N = 385
gives two and N = 4·3·5·7 gives five with m = 7. Taking the
maximal prime powers as factors and choosing one odd factor for
motion proves the bound in the introduction. Thus the dimension
is unbounded along a sequence of odd sizes coprime to six.
The argument does not address prime powers alone.

**Factorization.** Index the clock basis by all residues modulo
the factors simultaneously, using the Chinese remainder theorem.
For a factor d write h = N/d. Then A = Uʰ and B = Vʰ act only
on its coordinate, as a clock and a transitive shift by h. Their
commutation phase ξ = q^(h²) is a primitive dth root. Distinct
factor algebras commute and their traceless parts are mutually
orthogonal. Each algebra is preserved by the multiplier since
its modes have both labels divisible by h.

On the moving factor m take the preceding stream i(X+Y), now
with E = U^(N/m), G = V^(N/m). The commutator term from E and EG
has nonzero coefficient 1−q^(−(N/m)²) and its label (2,1) in
factor coordinates differs from (0,±1) and (−2,−1) for m ≥ 3.
The weights differ by s(N/m) > 0. This produces a moving solution
Z(t). On each other factor independently add iH with H as in the
order-three construction, using that factor's A,B. For d = 2
use C(θ) from the circle instead. Each addition lies in a single
shell and commutes with the other factors and their streams.
The derivatives are unchanged, the energies add, and the spectra
combine by all pairwise sums with multiplicities. The factor
parameters embed independently by orthogonality.

**Hidden spectrum for d ≥ 3.** Put r = |a|², s = |b|²,
p = rs and D = Re(aᵈ+bᵈ). At fixed r,s, equal D is necessary
and sufficient for equal hidden spectra. This is the phase
dependence in Chambers' formula for the rational Harper operator.
Here is a direct trace proof, including what happens if the
magnitudes vary.

In the normalized trace of Hʲ a word contributes only when the
two signed letter counts vanish modulo d, by clock and shift
orthogonality. Through j = d this means balanced counts except
for the four pure powers at j = d, which contribute 2D. Balanced
words depend only on r,s and ξ. Their sum is symmetric in r,s
since the oriented exchange A ↦ B, B ↦ A⁻¹ preserves the relation
and normalized trace (it permutes the nonidentity mode labels).
Newton's identities recover the characteristic polynomial from
the first d traces and conversely. In particular the second
normalized trace is 2(r+s), fixing the energy increment N(r+s)/s(h)
where s(h) denotes the one-index symbol.

For d ≥ 4 the balanced fourth normalized trace is

    6(r+s)² + (4 + 8 Re ξ) p.

There are six return words on each single axis. Among the 24
mixed words sixteen have phase one and four each have phases
ξ and ξ⁻¹. At d ≥ 5 the coefficient of p is nonzero since
Re ξ = −1/2 would give order three. Thus the spectrum fixes
the unordered pair {r,s}, then D. Conversely these data suffice
by symmetry. For r = s = 1 take a = exp(it), b = exp(i(π/d−t)).
This gives a circle with D = 0. At fixed positive magnitudes a
level of D has dimension at most one since each first phase leaves
only finitely many choices for the second.

At d = 4 the full fourth trace includes 2D and Re ξ = 0.
The third trace vanishes, so the complete data are r+s and
2p+D. At a = exp(iπ/8), b = 1 these constraints have independent
gradients by varying the first phase and second radius. This
gives a local surface. The cases d = 2,3 were proved above.
The dimension claim concerns these exhibited families. Arbitrary
unitary conjugations still transport their histories by independent
changes of basis on the hidden factors.

## Discrete ambiguity without coprimality

For **every** N = dm with d ≥ 3 and m ≥ 2, both symbols have
at least d inequivalent states with the same nonconstant velocity
history, energy and spectrum, modulo full-field unitary symmetries.
In particular at N = pᵏ with p prime, k ≥ 2 and N ≥ 8, take
d = p^(k−1). This is a discrete lower bound. It leaves continuous
ambiguity at prime powers open.

**Identical initial blocks.** Use the algebra generated by U,Vᵈ
from the central-shift construction. Its blocks are the residues
j modulo d of the clock index. Let D have entries m−1 at indices
0,…,d−1 and −1 elsewhere. Take initial vorticity

    Z(0) = i(D + Vᵈ + V⁻ᵈ).

In the order j,j+d,…,j+(m−1)d each block is the same traceless
matrix. The block spectra stay constant because the equation
restricts on each block to a commutator with its own stream block,
even though computing that stream can involve the other blocks.

The coefficient of U in D is (m/N) times the sum of q^(−j) over
0 ≤ j < d, nonzero by the geometric series. Thus the (1,d) term
of the initial velocity is nonzero. Indeed the diagonal part and
shift part each have zero self-interaction. Their cross term at
this label has factors 1/s(1)−1/s(d) and 1−q^(−d), both nonzero.
When m = 2 the two shifts coincide and add. As above, conservation
of norm rules out a nonzero constant velocity.

**Translate the centre only.** For any real zero-sum list c of
length d add i times the diagonal with value cⱼ on block j.
This is central, as is its inverse Laplacian since only powers
of Uᵐ occur. The entire velocity history stays unchanged. Its
spectrum after addition depends only on the multiset of entries
of c because all base block spectra agree. The cross energy
vanishes by block tracelessness and self-adjointness of L⁻¹.
The added energy is invariant under cyclic shifts of c since
conjugation by V commutes with L. More generally identical
cyclic autocorrelations suffice by Fourier transformation.

Take all d rotations of cⱼ = 2j−d+1. No two are related by
reversal since the cyclic list has d−1 ascents and one descent.
A global unitary symmetry taking one candidate to another must
preserve the clock axis because the first shell contains only
its two axial modes with nonzero coefficients. Hence it acts on
the diagonal by a translation or reflection. Subtracting each
block average recovers D and commutes with these permutations.
The only such maps preserving the consecutive spike interval
are the identity and j ↦ d−1−j modulo N, as seen from its two
endpoints. These induce identity and reversal on block lists.
Thus the d rotations are inequivalent. For d = 2 this argument
fails because reversal is a rotation.

Finally for this fixed base trajectory any prescribed full spectrum
allows only finitely many central lists. In each block a chosen
base eigenvalue plus i cⱼ must belong to the prescribed finite
multiset. So a continuous extension would require a different
construction.

## More states by independently rotating digits

The same base trajectory gives a larger discrete family for
composite block counts d. Factor d = b₁⋯bₗ in any order with
each bᵢ ≥ 2. Set P₀ = 1 and Pᵢ = b₁⋯bᵢ. For either torus operator
at N = dm with m ≥ 2 and d ≥ 3 the following number of candidates
share the full nonconstant velocity history, spectrum and energy,
even after quotienting by global unitary symmetries:

    (P₁⋯Pₗ)/2    if every bᵢ is two,
    P₁⋯Pₗ        otherwise.

This counts the constructed family only. For example at N = 32
use m = 2 and d = 16 to obtain 512 inequivalent states. At N = 81
use m = 3 and d = 27 to obtain 729. In general at N = pᵏ with
p prime and k ≥ 2 take m = p and k−1 copies of p. For d ≥ 3
this gives p^(k(k−1)/2), halved for p = 2. Thus along powers of
each fixed prime the count grows faster than every fixed power
of N, while the central-shift construction still has finite fibres
at fixed spectrum.

**Construction.** Write digit i as

    fᵢ(j) = floor(j/Pᵢ₋₁) mod bᵢ.

Choose tᵢ independently modulo Pᵢ. Use the central list

    c(j) = 2 Σᵢ Pᵢ₋₁ fᵢ(j+tᵢ) − d + 1.

This permutes the ramp. Indeed for a specified output digit vector,
solve successively for j modulo Pᵢ. Given its residue modulo Pᵢ₋₁,
the bᵢ lifts give every value of the translated digit once and
preserve the earlier digits. Moreover c recovers each shifted
digit by ordinary positional expansion of (c+d−1)/2. Each digit
has least period Pᵢ since within one period it enters its zero
run exactly once. Thus all P₁⋯Pₗ lists are distinct.

**Autocorrelation.** Subtract the mean (bᵢ−1)/2 from each digit,
absorbing the constant in c. For i < j, the centred digit i is
Pⱼ₋₁-periodic, whereas the centred digit j sums to zero over all
lifts of any residue modulo Pⱼ₋₁. Both properties persist after
arbitrary translations. Consequently all mixed correlations
vanish at every lag. Each self-correlation is translation
invariant. This proves the claim for both symbols by the central
energy argument, without requiring any coprimality.

**Counting the quotient.** As above only identity and reversal
on block labels are possible. Reversal is realized by the clock
basis permutation j ↦ d−1−j modulo N, a translated half turn
which also fixes Vᵈ+V⁻ᵈ. If any radix exceeds two, the corresponding
reversed digit runs through its values in decreasing cyclic order,
impossible for a translate of the increasing digit. Otherwise
each reversed binary digit is again a translate. Reversal then
pairs the lists without fixed points since each list has distinct
entries. This proves the count.

## A factorial bound for the double commutator

For the double commutator at N = dm, d ≥ 3 and m ≥ 2, some
nonconstant velocity history with fixed energy and spectrum
admits at least

    ceil(36 d! / (d²(d+1)(d²−1) + 72))

states inequivalent under global unitary symmetries. For example
N = 32 with d = 16 gives at least **678,679,689**. This counts
a single energy level by averaging, without locating that level.
For fixed m the logarithm of the bound is d log d − d + O(log d).
The estimate uses the sine symbol specifically.

**Energy as a cycle calculation.** Use every permutation c of
the ramp in the discrete construction above. On these block
scalars the double commutator acts by the cycle Laplacian

    (Kx)ⱼ = 2xⱼ − xⱼ₋₁ − xⱼ₊₁,

since the clock commutes with the diagonal and the two shift
conjugations translate it. The added energy is (m/2)cᵀK⁺c,
where K⁺ inverts K on zero-sum lists. Write Sⱼ = c₀+⋯+cⱼ.
Then the integer

    B = d Σⱼ Sⱼ² − (Σⱼ Sⱼ)²

equals d cᵀK⁺c. Indeed for Kx = c the differences xⱼ−xⱼ₊₁
equal Sⱼ up to a common constant fixed by their zero sum.
Their squared norm is the energy form xᵀKx. Thus equal B
suffices, even with different cyclic autocorrelations.
All scores are congruent modulo four since each Sⱼ has fixed
parity and an integer square modulo four depends only on parity.

**Mean and counting.** For a uniform permutation each entry has
variance v = (d²−1)/3. Two distinct entries have covariance
−v/(d−1) by the zero total. Hence the expected square of a sum
of h entries is h(d−h)v/(d−1). Using B = Σᵢ<ⱼ (Sⱼ−Sᵢ)² gives

    μ = E[B] = v/(d−1) Σₕ₌₁ᵈ⁻¹ h(d−h)²
      = d²(d+1)(d²−1)/36.

Reversal acts freely and preserves B, leaving M = d!/2 classes.
Only reversal and identity are possible on these lists by the
spike argument. If the largest score class contains C of the
M representatives, the jth smallest score (zero-based, with
repetition) is at least 4 floor(j/C). Writing M = qC+r with
0 ≤ r < C, summing gives

    Mμ ≥ 2Cq(q−1)+4qr ≥ 2M(M/C−1),

where the last slack is 2r(1−r/C). Hence C ≥ 2M/(μ+2),
as claimed. At d = 10 the checker directly finds 11,970
inequivalent states at B = 2161. The count does not imply
a lower bound on the cost of finding a single preimage.

## An explicit double-commutator level at N = 32

With d = 16 and m = 2 the ramp construction gives exactly
**5,584,272,800** inequivalent states at B = 16384 within that
family. This is a computer-assisted lower bound for the full
problem. The added energy is mB/(2d) = 1024. The base diagonal
has sixteen +1 entries followed by sixteen −1 entries, so half
the sum of squared deviations of its 32 prefix sums from their
mean 8 is 344. The shift term 2V¹⁶ has weight 4 and contributes
16. Thus the common energy in the unnormalized trace convention
is **1384**.

Run the optional integer certificate from the Workshop root
in a fresh temporary directory for the executable.

    out=$(mktemp -d)
    c++ -O3 -std=c++17 checks/torus_cycle_count.cpp -o "$out/count"
    "$out/count"
    rm "$out/count"
    rmdir "$out"

The columns give d, B and the count after reversal. The last
line should read `16 16384 5584272800`.

**Counting algorithm.** Enumerate all possible pairs (a,b) of
prefix sum and prefix square sum, so db = B+a². Since the last
prefix is zero, Cauchy gives a² ≤ (d−1)b and hence a² ≤ (d−1)B.
Exactly d/2 prefixes are odd for these even lengths, giving
b ≡ d/2 modulo four.

Choose the set of entries in the first half, requiring the minimum
to occur there. Rotation by half the length bijects these lists
with the omitted ones at the same score. Store the frequencies
of moment pairs for all first-half orders, including the midpoint
prefix. Enumerate the second half backwards, omitting its last
partial sum to avoid duplicating the midpoint. These partial sums
are negatives of the missing prefixes, apart from the final zero.
Thus for a backwards pair (u,v) look up (a+u,b−v) in the first
table. Double the total for the half rotation, then divide by two
for the free reversal action. No other rotations are quotiented.

At these sizes each prefix is bounded by the sum of all positive
entries, at most 64. Each half contributes at most 512 in absolute
first moment. The table uses at most 1025 × 16385 integer slots,
with frequencies at most 8! and total count at most 16! in signed
64-bit arithmetic. For even d through 10 the checker independently
enumerates lists with the minimum pinned first and sums squared
interval sums, restoring rotations. This includes the earlier
B = 2161 example.

## What the centred energy determines

Use the same block construction at N = dm. For **prime d** and
two permutations of one rational zero-sum list, equality of the
centred energies is equivalent to equality of every cyclic
autocorrelation. Thus in this setting a centred collision also
gives a double-commutator collision. The converse need not hold
and at six blocks neither implication holds in general.

Let ζ be a primitive dth root corresponding to the clock on block
labels, C(k) = Σⱼ cⱼ cⱼ₊ₖ and P(r) = Σₖ C(k) ζ^(rk).
Then P(r) is the squared modulus of the unnormalized Fourier sum.
The centred energy increment is

    (1/(2md)) Σᵣ₌₁ᵈ⁻¹ P(r)/min(r,d−r)²,

since the mode U^(mr) has weight m² min(r,d−r)² and the list
repeats m times. The same P values determine the cycle energy
by replacing the Fourier weights with those of the cycle inverse.

**Prime proof.** Write Δ for the difference between lists.
For odd prime d, rationality permits applying every cyclotomic
automorphism ζ ↦ ζᵘ, 1 ≤ u < d, to the centred energy equality.
Using evenness and cancelling the common factor gives

    ΔP(u) = − Σᵣ₌₂^((d−1)/2) ΔP(ur)/r².

Take u maximizing |ΔP(u)| over nonzero residues. The sum of
weights on the right is strictly less than one by comparison
with 1/(r(r−1)). Hence this maximum vanishes. The constant
frequency agrees by zero sum, so Fourier inversion gives ΔC = 0.
For d = 2 the lists differ at most by rotation. This argument
also works for rational autocorrelations with matching DC power.
For composite d the automorphisms need not reach every frequency.

At d = 7 the permutations (0,1,2,3,5,6,4) and (0,1,2,3,6,5,4)
after mean subtraction have matching cycle energies but different
lag-one correlations (77 and 76 before mean subtraction). The
prime result separates their centred energies.

**Six blocks.** Subtract the mean from each row below. Write
S = 36 Σᵣ₌₁⁵ P(r)/min(r,6−r)² and use cᵀK⁺c with K⁺ the cycle
inverse above (the table labels this scalar as cycle score).
The two increments are S/(432m) and m times the cycle score / 2.

| Initial list | S | Cycle score |
|---|---:|---:|
| (1,2,17,0,64,0) | 303610 | 4948/3 |
| (2,1,17,0,64,0) | 303610 | 3303/2 |
| (0,1,2,3,4,5) | 2844 | 329/24 |
| (0,1,2,5,3,4) | 2818 | 329/24 |

Indeed the coefficients of C(0),…,C(5) in S are
(94,23,−41,−58,−41,23). Swapping entries zero and one leaves
S fixed whenever 64(c₂−c₅)+17(c₃−c₄) = 0, giving the first pair.
Within each pair the spectra agree by permutation. The different
autocorrelations exclude reversal, so each pair gives inequivalent
states with the same nonconstant velocity history and energy for
the indicated operator. These comparisons use the base trajectory
of each operator separately.

## Exactly which block counts give centred recovery?

For d ≥ 2, equality of centred energy forces equal cyclic
autocorrelations for **every pair of permutations of the same
rational zero-sum list** exactly when

    d is prime, or d = 4 or 9.

For all other d a single adjacent swap can violate the implication.
The lists may have repeated entries. This concerns the central
shifts above, with fixed base and N = dm, m ≥ 2. It does not
assert that the list itself can be recovered from its correlations.

**Realizing all possible differences.** Put n = floor(d/2).
Differences of autocorrelations are even rational functions on
the cyclic index set, zero at lag zero and with sum zero over
all lags. Lag zero is fixed by the multiset, and the sum is the
square of the list sum. Write eⱼ for a coordinate vector and
Fⱼ = eⱼ + e₋ⱼ, counting the middle lag twice for even d.
A basis for this difference space is

    Fⱼ₊₁ − Fⱼ,     1 ≤ j < n.

Indeed the Fⱼ for 1 ≤ j ≤ n have disjoint supports and all have
sum two. For any rational coefficients tⱼ take the list starting
with 1,0, followed by t₁,…,tₙ₋₁ and then zeros to length d.
Swap the first two entries. Each tⱼ changes its distances to
the unit entry from ±(j+1) to ±j. All other products cancel, so
the original autocorrelation minus the new one has precisely
the prescribed coordinates. Subtracting the common mean from
both lists leaves their difference of autocorrelations unchanged.

**Dimension obstruction.** Let

    Wᵢ = Σᵣ₌₁ᵈ⁻¹ ζ^(ir)/min(r,d−r)².

These weights are real by pairing opposite frequencies. On the
displayed basis the energy functional is proportional to the
row of differences Wⱼ₊₁−Wⱼ. For d > 2 these lie in the real
cyclotomic field of rational dimension φ(d)/2. Indeed the full
field has degree φ(d) and adjoining ζ to the real subfield is
quadratic by the equation with roots ζ and its conjugate.
Thus n−1 > φ(d)/2 gives a nonzero rational kernel vector and
the swap construction realizes it. The different correlations
exclude reversal and hence global unitary symmetry equivalence.

For even d ≥ 6, φ(d) ≤ d/2 suffices. For odd composite d other
than 9, take the smallest prime divisor p. Then d/p ≥ 5 and
d−φ(d) ≥ d/p by counting multiples of p. This again gives the
strict inequality. The prime case was proved above.

**Two exceptional composites.** For d = 4, 4(W₁−W₂) = 6.
For d = 9 reduce 144(Wⱼ−Wⱼ₊₁), j = 1,2,3, using
ζ⁶+ζ³+1 = 0. Taking coefficients in degrees 0,1,4 gives

    [   0   141  −141 ]
    [ 243  −135   −27 ]
    [  81  −108  −135 ].

Its determinant is 6475707. Thus the energy map on rational
differences is injective in both exceptional cases. Rationality
matters here because a single real equation on three unrestricted
real coefficients at d = 9 always has a nontrivial kernel.

## Joint recovery from the two energy forms

On the same rational block permutations, consider recording both
quadratic forms at the initial matrix. Their joint equality forces
equal cyclic autocorrelation for every such pair exactly for

    d prime, or d ∈ {4, 6, 8, 9, 25}.

Thus the second form adds precisely three block counts to the
centred guarantee. This compares two functions of one matrix.
Each evolution conserves its own energy. We do not assume it
conserves the other form.

**One extra row.** On the zero-sum subspace the cycle inverse
has convolution kernel g(j) = −j(d−j)/(2d), 0 ≤ j < d, up to
an additive constant. Direct second differences give Kg equal
to the unit impulse at zero minus the constant 1/d. The cycle
quadratic form is therefore Σⱼ g(j) C(j) and on Fⱼ₊₁−Fⱼ its
coefficient is −(d−2j−1)/d. This adds at most one rational
constraint to the real cyclotomic dimension bound above.

For even d > 8, n−1 > φ(d)/2 + 1 since φ(d) ≤ d/2.
For odd composite d we need d−φ(d) > 5. With p the smallest
prime divisor this holds if d/p > 5. Otherwise the candidates
are 9,15,25, and 15 has φ(15) = 8. Hence outside the stated
list the simultaneous kernel contains a nonzero rational vector.
The adjacent swap realizes it, giving distinct correlations
despite both energy equalities and a common spectrum. Under
either operator separately the candidates share a nonconstant
velocity history by the central construction.

**Exceptional ranks.** Use columns j = 1,…,n−1. Take the
coefficients of lcm(1,…,n)² (Wⱼ−Wⱼ₊₁) reduced modulo the dth
cyclotomic polynomial, with rows indexed by degree starting at
zero. Append the row d−2j−1 at index φ(d). The following square
minors have nonzero determinant, shown modulo 1009.

| d | Rows in order | Residue |
|---|---|---:|
| 6 | 0, 2 | 13 |
| 8 | 0, 1, 4 | 150 |
| 25 | 0, 1, 2, 6, 7, 8, 9, 10, 11, 12, 20 | 760 |

Together with the centred result this proves sufficiency.
For a concrete failure at d = 10 take

    (207872, 0, 141551, −23774, −359953, 207872, 0, 0, 0, 0)

and swap the first two entries, subtracting the common mean
from both lists. This is the swap construction scaled by 207872.
The checker verifies the normalized witness by direct Fourier
products and the independent cycle prefix formula.

## How many rational directions does centred energy detect?

For d ≥ 3 the exact rational rank on the autocorrelation
difference space is

    min(n−1, φ(d)/2).

Thus the field dimension bound is sharp for every composite d.
Here we use the normalized map C ↦ Σᵢ C(i) Wᵢ. Multiplying the
output by a fixed nonzero scalar does not affect its rational rank.

The prime case follows from the injectivity above. For composite d
write the output in a rational basis of the real cyclotomic field,
then extend the resulting matrix to complex scalars. Replacing its
coordinate rows by all the field embeddings is an invertible row
operation. Indeed the power basis of ζ + ζ⁻¹ gives a Vandermonde
matrix on distinct conjugates. The embeddings act on the weights
before linear extension, leaving the input variables untouched.

Put P(r) = Σᵢ C(i) ζ^(ir). Fourier inversion identifies the
complexified input space with all even P satisfying P(0) = 0
and Σᵣ P(r) = 0. The embedding rows, indexed by units u modulo
sign, are

    Σ_{r ≠ 0} w(r) P(ur),     w(r) = 1/min(r,d−r)².

Suppose a linear combination of rows vanishes on this space.
Its weights on individual nonzero frequencies must be constant.
Indeed they are even, and testing differences of uniform masses
on any two sign pairs gives equality, including a singleton at
the middle frequency.

Restrict the weights to one representative s of each unit pair.
The square matrix with entries w(u⁻¹s) has diagonal one and
off-diagonal row sum bounded by Σⱼ≥₂ 1/j² < 1, by comparison
with the telescoping sum of 1/(j(j−1)). It is invertible by
strict diagonal dominance. Its column sums are equal since
multiplication permutes the unit pairs. Consequently only equal
row coefficients can produce a constant on those columns.

But the average over rows on a unit column is at least 2/φ(d)
from the diagonal alone. Let p be the smallest prime divisor
of d and take s = d/p. Every unit multiple of s has distance
at least d/p from zero modulo d. Thus the average on this
column is at most (p/d)² ≤ 1/d, strictly smaller. The common
coefficient must vanish. This proves independence of all φ(d)/2
rows on the constrained space.

For example at d = 49 the 23-dimensional space has centred
rank 21. Appending the cycle row gives rank 22 modulo 1009
in the integer matrix convention above, hence at least 22
over the rationals and at most 22 by the proof. Exactly one
rational direction remains invisible to both forms. This counts
correlation differences, not states in a fixed spectral fibre.

## Exact joint rank

For d ≥ 3 the rational rank of the two normalized forms together
on the same autocorrelation difference space is

    min(n−1, φ(d)/2 + 1).

In particular the cycle measurement removes exactly one dimension
whenever the centred kernel is nonzero. This statement concerns
rational linear data. It gives no uniqueness guarantee for the
underlying states.

The upper bound follows from the centred rank and the one extra
rational row. Primes, 4 and 9 already have full column rank.
For 6 use the joint minor above. For 21 take the first seven
columns and rows 0,1,2,3,4,10,12 in that same convention. The
determinant is 935 modulo 1009, giving rank seven as required.

**Selecting a prime.** In all remaining cases there is an odd
prime q coprime to d with d/4 < q < d/2. For 7 ≤ d < 100
excluding 9 and 21 one can check the list

    3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37.

For d ≥ 100 apply [Nagura's prime interval theorem](https://doi.org/10.2183/pjab1945.28.177)
at x = d/4 and 6x/5. Each interval (y, 6y/5) for y ≥ 25 contains
a prime, giving two distinct candidates below 2x. Only d/3
could divide d among integers strictly between d/4 and d/2.

**Reduction of the rows.** Scale the centred embedding rows above
by q². Their weights are rational with denominators prime to q.
The cycle row in Fourier variables, up to an overall normalization,
has weight

    h(s) = 1 / (2 − ζ^s − ζ^(−s))

at nonzero s by diagonalizing the cycle Laplacian. Work in the
cyclotomic field and reduce ζ to a primitive dth root z in an
algebraic closure of the field with q elements. This substitution
is valid since X^d−1 has simple roots there, so its cyclotomic
factors have disjoint roots and z satisfies the dth factor.
All denominators above remain invertible since z^s ≠ 1.
A nonzero minor after reduction implies the same minor is nonzero
before reduction. One can use the basis of differences of uniform
masses on sign pairs, whose only possible denominator is two.

Only r = ±q survives in the scaled centred weight since 2q > d/2.
Thus each embedding row picks out one unit pair ±uq with weight
one on each member. They pick out all unit pairs exactly once.
There are at least two nonunit pairs since n−1 > φ(d)/2 in the
remaining cases. The cycle weights on any two distinct pairs
differ even after reduction. Equality would force the corresponding
powers of z to solve the same quadratic X² − (z^s + z^(−s))X + 1,
whose roots are precisely z^s and z^(−s).

Test a vanishing row combination first on the difference of two
nonunit pair masses. This forces the cycle coefficient to vanish.
Then compare each unit pair to one fixed nonunit pair to force
every centred coefficient to vanish. This proves the lower bound
after reduction and hence in characteristic zero. The Fourier and
embedding changes of basis used to identify the rational rank
take place in characteristic zero before this minor argument.

## Recovering the correlations with the fewest extra rational scores

Suppose we know the rational block multiset and the exact normalized
centred energy of a permutation c. Set

    b = max(0, n−1−φ(d)/2),     Mₖ(c) = cᵀ(K⁺)ᵏc.

For d ≥ 3, recording M₁,…,M_b recovers the entire autocorrelation.
M₁ is the cycle score already considered. Higher powers are proposed
measurements on the initial block list, with no conservation assumption.
This requires exact cyclotomic coordinates for the centred score.
There is no claim about decoding noisy data or recovering phase.

The count is optimal among fixed additional rational linear
functionals of the autocorrelation that must work for every rational
list. With fewer rows the centred kernel retains a nonzero rational
vector, realized by the adjacent swap above. This lower bound allows
the list to vary and does not cover adaptive or nonlinear measurements.

**Proof.** For b = 0 use the centred result. Otherwise there are b+1
nonunit frequency pairs, counting a singleton once. In the reduction
above the new rows have weights h(s)ᵏ by Fourier diagonalization,
up to the common Fourier normalization. Adjoin the constant row to
represent the known total Fourier mass. On the nonunit columns the
constant and moment rows form a square Vandermonde matrix on b+1
distinct values of h after reduction. The centred rows vanish there
and form a permutation matrix on the remaining columns. Thus all
rows together have full rank. Equivalently the score rows alone
are injective on the zero-total difference space.

**Decoding and exceptional sizes.** Take any reference ordering of
the multiset and subtract its scores from the measured ones. Use
the integer centred matrix of the joint minor test, with right side
the polynomial coefficients of the normalized centred difference
Σᵢ C(i) Wᵢ multiplied by −lcm(1,…,n)²/2, where C is the unknown
autocorrelation difference. For cycle rows set

    Aᵢⱼ = r(d−r),     r = (i−j) mod d.

On zero-sum lists A acts as −2d K⁺ by the Green function above.
Append rows (Aᵏ)₀,ⱼ₊₁ − (Aᵏ)₀,ⱼ for 1 ≤ j < n, one per k,
with right sides (−2d)ᵏ times the corresponding moment differences
divided by two. The factor two counts both signs in Fⱼ, even at
the middle lag. Solve for the coefficients of Fⱼ₊₁−Fⱼ and add
the result to the reference autocorrelation.

At d = 6 the new row is the earlier cycle row. At d = 21 use
b = 3 and rows 0,1,2,3,4,10,12,13,14 of this augmented matrix.
The determinant modulo 1009 is 868. These cover the two cases
with b positive omitted by the prime selection.

## When third and fourth correlations distinguish block lists

The preceding decoder stops at autocorrelation. To ask what extra
information can fix the cyclic ordering, consider exact additional
measurements on a real list c,

    Tₗ(t₁,…,tₗ₋₁) = Σⱼ cⱼ cⱼ₊ₜ₁ ⋯ cⱼ₊ₜₗ₋₁

with indices modulo d. All are invariant under rotation, so they
can never separate the d rotated ramp states above. These are
proposed block statistics, with no assumption of access from the
velocity data alone.

**A sharp fourth-order threshold on a class of lists.** Let d be
a power of two at least eight. Among nonzero rational lists with
cⱼ₊₍d/2₎ = −cⱼ, the pair T₂,T₄ determines the list up to rotation.
Even knowing the multiset and T₂,T₃ can leave two lists unrelated
by rotation or reflection at every such size. In fact all odd
orders vanish by pairing opposite positions. The sign condition
can itself be detected by T₂ since twice T₂(0) plus twice T₂(d/2)
is the sum of squared opposite-entry sums.

**Proof of recovery.** Write X(r) = Σⱼ cⱼ ζ^(jr). Even frequencies
vanish and every odd frequency is present. Indeed at an odd
frequency X is twice the polynomial of the first half evaluated at
a primitive dth root. A nonzero rational polynomial of degree below
d/2 cannot vanish there since the cyclotomic polynomial is x^(d/2)+1.

Fourier transformation in all lags of Tₗ gives the product of the
X values at those frequencies and at the negative of their sum,
by changing each shifted summation index independently. Equal T₂
therefore gives equal magnitudes. Write u(r) for the second transform
divided by the first at odd r. Reality gives u(−r) = u(r)⁻¹.
Equal T₄ at Fourier indices (1,1,r) gives

    u(r+2) = u(1)² u(r).

Starting at one this yields u(r) = u(1)^r on positive odd indices,
and going around the cycle gives u(1)^d = 1. This is precisely a
rotation by Fourier inversion. Only that slice of the transformed
fourth correlation was needed. The ratio argument also works at
any even size with precisely the odd frequencies present.

**Counterexamples through order three.** Write d = 4b with b ≥ 2.
Use the positive half 1,2,4,8,…,2^(2b−1) followed by its negative.
For the second list reverse the order of the b consecutive pairs
in the positive half, retaining order within pairs, then append
the new negative half. The first polynomial factors as

    (1−x^(2b))(1+2x) B(x²),     B(y) = Σ_{j=0}^{b−1} 4^j y^j.

The second replaces B(y) by y^(b−1) B(1/y), preserving magnitudes
on the unit circle and thus T₂. The positive run has a unique start.
Aligning it rules out rotation since the pair orders differ, and
reflection would reverse order within pairs. In particular at d = 8
the lists starting with (1,2,4,8) and (4,8,1,2) give T₄(0,0,1)
equal to 68 and 1988 respectively.

In the identical-block construction at N = dm with m ≥ 2, all
rotations of these two lists give at least 2d inequivalent states
for each symbol with common spectrum, energy, nonconstant velocity
history and block statistics through order three. Indeed only
identity and reversal can act on the lists there. Neither list has
a reflection symmetry since its entries are distinct. At d = 8
the checker exhausts the multiset and finds exactly four rotation
classes with this T₂, paired by reflection. Including rotations
gives 16 classes modulo reversal in this fixed list family.

## A sharp uniform bound for rational block lists

For every d, the correlations T₂ through T₆ determine any rational
zero-sum list up to rotation, even with Fourier zeros. Order five
can fail even given the multiset and even modulo reflection. This
is a cyclic reconstruction argument applied to the block statistics.
We give a self-contained proof and make no priority claim.

**Characters on each order.** Given two such lists with equal data,
use the Fourier ratio u above on the common nonzero support. This
support is a union of whole sets of generators of subgroups H of
the frequency group Z/d. Indeed frequencies of equal order evaluate
the rational list polynomial at conjugate primitive roots. Zero
frequency is absent. For every zero-sum tuple of supported frequencies
of length two through six the product of their ratios is one, by
Fourier transformation of the corresponding correlation.

Identify a supported generator class with the units modulo h = |H|.
Every element of 2H is a sum of two generators. Modulo each odd
prime dividing h, choose the first summand avoiding zero and the
target residue, so the other is also nonzero. At two take both odd.
Combine the choices by the Chinese remainder theorem and take the
second summand by subtraction. Thus every element of H outside 2H
is a sum of three generators by first subtracting one generator.

On 2H define v(a+b) = u(a)u(b) for generators a,b. The four-term
relation makes this well defined by negating the other representation.
The six-term relation makes it multiplicative under addition, using
pairs for two inputs and the negative of their sum. Hence v is a
character. For h odd this already gives u on generators by the
three-term relation. For h even extend v to H by choosing a square
root of v(2g) as the value at a generator g. Its hth power is one.
Dividing u by this extension on generators leaves ratios whose
pairwise products are one, hence a common sign. Either sign can be
absorbed into the extension since all generators are odd multiples
of g. We have a character on H agreeing with u.

**Compatibility.** For two such subgroups, express any common
element in each as a sum of two or three generators. Comparing the
sums uses at most six terms and proves that the two characters agree
there. A character on H is specified by an exponent modulo h at the
generator d/h, with value exp(2πi exponent/h). Agreement on overlaps
means congruence modulo each pairwise gcd. The generalized Chinese
remainder theorem gives a single exponent on the whole support.
Thus the Fourier ratio is a rotation character, proving the assertion
by inversion. Empty support gives the zero list.

**Why five can fail.** At d = 30 take a = (−1,0,1) and
b = (−4,−3,−2,1,8). Compare

    cⱼ = (−1)^j ( a[j mod 3] + b[j mod 5] ),
    zⱼ = (−1)^j (−a[j mod 3] + b[j mod 5] ),

where the subscripts use residues modulo three and five respectively.
Parity and the two residues vary independently. Negating a permutes
its entries, giving the same multiset. Both lists change sign after
15 steps, killing every odd correlation. In each expanded even
correlation through order four, a term changing sign has odd counts
of both a and b, hence a singleton factor. Its sum vanishes by
independence and the zero mean of that factor, even with shifted
indices. Yet

    T₆(c)(0,0,0,0,1) − T₆(z)(0,0,0,0,1) = 16560.

This excludes rotation. Reflection is also impossible. Averaging
over the other two residues after removing the parity factor shows
that any reflection j ↦ t−j would require b to agree with its
reflection times (−1)^t. Its distinct entries exclude the positive
sign and its asymmetric multiset excludes the negative sign.

In the identical-block construction at N = 30m, m ≥ 2, this gives
inequivalent states for each symbol with the same spectrum, energy,
nonconstant velocity history and cyclic block correlations through
order five. The upper bound concerns lists modulo rotation. Absolute
block labels still require additional information.

## Active reconstruction

Suppose one can evaluate Q at the same unknown W and at two
specified translates of W in a fixed clock basis. For both torus
symbols at every N ≥ 3 these three instantaneous velocities suffice
to recover **every** traceless skew-Hermitian W. This requires
controlled initial states or an evaluation oracle. Passive velocity
histories do not supply these observations.

For a Weyl matrix G let λ be its Laplacian eigenvalue and set

    H(G) = i ((2+i)G + (2−i)G*).

Use the vorticity perturbation λH(G). Choose G = U first, then
G = UV except that for the double commutator at N = 4 choose
G = U²V instead. For each probe record

    Q(W + λH) − Q(W) = [H, W − λP],     P = L⁻¹W.

Indeed LH = λH and the probe's own velocity vanishes. These are
linear equations in P with W = LP. A known nonzero scalar step
can multiply the perturbation if the difference is divided by it.

**Which coordinates survive?** Commuting with H is equivalent to
commuting with G. On the unit circle equality of the two values
(2+i)z + (2−i)/z for distinct z would require their product to be
(2−i)/(2+i) = (3−4i)/5. All eigenvalues of G are roots of unity
since G is a permutation with root-of-unity phases. The proposed
product cannot be a root of unity, since its sum with its inverse is 6/5, a
rational noninteger and hence no algebraic integer. Thus the two
normal matrices have identical eigenspace decompositions.

Write s(a) for the one-axis weight in the linked conventions.
For G = UʳVᵗ the response on the stream has kernel spanned over
the complex numbers by precisely the nonconstant modes UᵃVᵇ with

    s(a)+s(b) = λ    or    rb−ta = 0 mod N.

Indeed L−λ acts diagonally and commuting with G selects the fixed
modes of conjugation by G. Thus we can intersect the two coordinate
sets directly. The first probe leaves only the clock axis and
(0,±1), since s is strictly increasing with centred distance. For
G = UV the commutation condition misses all of these. Its weight
2s(1) misses the shift pair and can coincide with a clock weight
only for the double commutator at N = 4. For the centred symbol
two is no square. For the other symbol N = 3 has only one positive
weight, while for N ≥ 4 the ratio s(2)/s(1) = 4 cos²(π/N) equals
two at four and exceeds two thereafter. At four the missed mode
is U². Replacing UV by U²V gives weight six, above all axial
weights, and the commutation condition 2b−a = 0 still misses
every survivor. This proves injectivity. Solve the stacked linear
system, then check both residuals and Q(W) against the baseline.

**A single probe for absolute block labels.** Within the earlier
block-diagonal algebra generated by U,Vᵈ, d,m ≥ 2, take G = V.
The centre modes U^(mj), 1 ≤ j < d, all respond since their
centred distances are at least m and none commute with V.
The coefficients can be read even with unknown noncentral background.
In an orthonormal eigenbasis of V divide each off-diagonal response
entry by the corresponding difference of eigenvalues of H(V).
This gives W − s(1)P up to a matrix commuting with V. Such a matrix
is a linear combination of powers of V since V has simple spectrum.
It has zero coefficient on every nonconstant clock mode. Thus take
the trace pairing with U^(−mj), divide by N and then divide by
1−s(1)/s(mj) to recover the corresponding W coefficient. The
recovered central coefficients give the absolute list by inverse
clock transformation since the base blocks have trace zero.

## Minimum number of velocity evaluations

Count the baseline Q(W) and each evaluation Q(W+t) at a known
skew-Hermitian traceless offset once. In the adaptive column the
offset can depend on previous exact answers. The goal is unique
recovery for every state. The table concerns N ≥ 2.

| Torus operator and size | Fixed | Adaptive |
|---|---:|---:|
| Either at 2 or 3 | 3 | 3 |
| Double commutator at 4 | 3 | 3 |
| Centred at ≥ 4 or double commutator at ≥ 5 | 2 | 2 |

**Fixed queries.** One evaluation always confuses opposite states.
Two fixed evaluations work exactly when J(t) is invertible for
their offset difference t. Indeed subtraction and removal of Q(t)
give J(t)W. Conversely any nonzero real kernel vector v gives
identical answers on ±v. The [sparse determinant construction](TORUS_DOMINANCE.md)
supplies such invertible real probes in the last row, using the
vorticity offset iLX from its Hermitian X. The
[two-shell scaling](FIELD_JACOBIAN.md) rules them out at 2 and 3.
At 2 the two probes above still work. The first leaves the two
axial modes, and the second sees both since UV commutes with
neither and has twice the axial weight.

For the double commutator at four, even on baseline answer zero
any chosen second offset t fails. Apply the [affine line construction](TORUS_FOUR_FIBRE.md)
at t. It gives v ≠ 0 with Q(t+sv) constant for all real s.
The quadratic coefficient gives Q(v) = 0. Thus zero and v are
indistinguishable under this strategy. This proves the middle row.

**Choosing the probe after the first answer at 2 and 3.**
Use stream coordinates P and divide the output by the first shell
weight, so the map is F(A+B) = [A,B] for axial A and mixed B.
Write R(G,c) = i(cG + conjugate(c)G*). Set

    A = R(U,1+2i) + R(V,3+5i),
    B = R(UV,7+11i) + R(UV⁻¹,13+17i).

Use one of the two stream offsets T = A+B or T = UAU*+B,
applying the actual vorticity change LT. For either choice write
T = C+B and K = C−B. The checker certifies over exact fields
that DF(T) and DF(K) have rank N²−2 and that the two candidate
F(T) values are linearly independent. The columns for C±B are
[H,±B] on axial variations H and [C,H] on mixed ones. Thus the
respective kernels are precisely the lines spanned by K and T,
by scaling. In particular F(K) = −F(T) ≠ 0.

For nonzero normalized baseline Y choose T with F(T) outside
its span. Suppose two
distinct streams give the same answers. Subtracting the responses
forces their difference into the K line. Write them as M±sK with
s real nonzero. Equality of baseline values implies DF(K)M = 0
by symmetry of polarization. Thus M = rT and both streams have
baseline (r²−s²)F(T). This contradicts the choice when Y ≠ 0.

To reconstruct, solve DF(T)P = F(P+T)−Y−F(T) for an affine
line P₀+sK. The quadratic coefficient in its baseline equation
is −F(T). The linear coefficient DF(K)P₀ cannot be collinear
with F(T). Otherwise DF(K)P₀ = a F(K) would imply that
P₀−aK/2 lies in the T line, forcing Y into the excluded span.
Project away F(T) and solve the remaining linear equation for s.
Verify both field values.

**Zero is different.** For every nonzero stream offset C+B
chosen after a zero answer, the distinct streams 2C and 2B
both have zero baseline and both give 3[C,B] after translation.
For a zero offset all axial states are indistinguishable. Hence
three evaluations are necessary in the worst case. This same
argument applies on the sphere at N = 3 because the only degrees
are one and two with weights two and six.

## Reproduction

Run `python3 -B checks/verify_torus_observation.py` with SymPy and
the sibling multiplicity checker. It verifies the exact matrix bounds,
recovers both signs of a known state from direct commutator data,
rejects a spurious acceleration and checks the central shift at N = 4.
The circle check builds both Laplacians independently by inverse
discrete Fourier transform at N = 6 and compares two orientations
with cosine −7/25 and sine 24/25 for the relative rotation. It
checks velocity, energy, unitary transport and seven determinant
values (enough for degree six), plus the parity sign at even sizes
4 through 64. The all-time and all-size results are written proofs.
The checker also enumerates the generator images and relevant
stabilizers at sizes 5 through 32. For both symbols at N = 6
it checks directly that the displayed transport rotation sends
the steady state i(U+U*) to one with nonzero velocity.
The order-three check verifies the cubic symbolically for both
primitive phases, tests clock labels for m = 4,…,40 and checks
the N = 9 fourth-trace counterexample exactly.
Finally the checker counts trace words through order d for
3 ≤ d ≤ 16, compares direct characteristic polynomials modulo
the cyclotomic polynomial at d = 5,7, and checks four coprime
index decompositions.
The central-block checks include N = 4,8,9,16,25,27. They compare
block spectra for single-spike shifts, check the geometric factors
by cyclotomic reduction and enumerate the interval stabilizer.
For the ramp lists they check the cyclic autocorrelations and
exclusion of reversal at d ≥ 3.
The digit test exhausts nine ordered factorizations, comparing
every list with the ramp at every lag and counting reversal classes.
An arbitrary permutation of four distinct entries can already
change the lag-one correlation.
For d = 3,…,10 the checker also compares prefix scores with
direct rational cycle inverses on two permutations per size
and enumerates all ramp permutations up to rotation and reversal.
It restores the d rotations per dihedral class when counting
inequivalent states, and verifies the mean and congruence.
The centred check reduces the weights modulo cyclotomic polynomials
at odd primes through 31 and d = 6. It verifies the six-block table
against direct cycle inverses and the seven-block example.
The classification test forms the rational matrix for d = 3,…,40 and 49,
checks the rank formula and both minors, and constructs 26 adjacent swaps.
For each it recomputes the two Fourier powers directly from the
lists modulo the cyclotomic polynomial, omitting the zero frequency
so that mean subtraction is implicit.
The joint test checks the three minors and 23 simultaneous
counterexamples through d = 40 and at 49. At 49 it also checks
both nullities over the rationals and the joint rank modulo 1009.
The joint test also checks the exact nullity formula at all these
sizes and the seven-column minor at 21. A separate test covers
the small prime selection and the support of the reduced weights
through d = 512 whenever a suitable prime is needed.
At each tested size with b positive the checker measures a ramp
and its even-index-first permutation using direct Fourier products
and the inverse of the cycle Laplacian on zero-sum vectors. It
reconstructs all lag differences with the integer system, checks
them against direct correlation sums and verifies that deleting
the final moment leaves a one-dimensional kernel.
The higher-order check enumerates 7! orderings anchored at one,
compares all fourth correlations on the four surviving classes
and tests the factored construction for b = 2,…,32.
The order-six check compares all lags of the 30-block example
without materializing the tensors. The inner product of Tₗ(x)
and Tₗ(y) equals Σₜ (Σⱼ xⱼ yⱼ₊ₜ)^l by expanding and grouping
the two base indices by their difference t. Thus an integer
squared distance of zero checks every component. The checker
also tests generator decompositions through order 128.
The active test constructs exact commutator matrices at N = 3,4
for both symbols, checks the exceptional kernel and solves from
direct velocity differences including a central component at four.
At four it also recovers the central clock coefficient directly
in the shift eigenbasis with an unknown shift-two background.
The adaptive test at N = 2,3 checks the ranks for both shell
signs, independence of the two probe velocities, and collisions
at zero and nonzero baseline by direct commutators.
