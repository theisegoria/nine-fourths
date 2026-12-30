# Independent products in one velocity field and its energy flux

**Result.** At Fourier radius K ≥ 12, one real, zero-mean, divergence-free
state suffices to recover Θ(K³) independent products in a single evaluation
of the quadratic Galerkin map. A third group of modes turns their trilinear
pairing into the actual signed energy transfer across a radial cut. The
encoders and decoder have bounded Euclidean operator norm after dividing
the quadratic map by K^(5/2), its own norm scale. Without the third group,
the encoded state has *zero instantaneous energy flux across every cut*.
The construction is for a deliberately prepared field. It requires no
visits to those fields by a stationary flow. A second construction
realizes a complete affine copy of the product experiment inside one
level set of **all** radial fluxes, even with a unit-flux interval
of unbounded scale range and a prescribed viscosity scale.

## Convention and relation to prior results

Use the integer cube [−K,K]³ with Euclidean norm on all vector Fourier
coefficients, including both signs, so kinetic energy is half the squared
norm. Write Pₖ for the orthogonal projection perpendicular to k, P₀ = I.
All state spaces and all maps of the real data below are real linear,
except where a nonlinear operation is explicitly indicated. Complex
coefficients satisfy u(−k) = conjugate u(k), k·u(k) = 0. Define

    N(u)ₖ = i Pₖ ∑_{p+q=k} (q·u(p)) u(q),
    Π_b(u) = −Re ∑_{|k|≤b} conjugate u(k) · N(u)ₖ.

The dots inside a term are bilinear. This follows the sign in
[Triads](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/lean/mathlib/Unification/Triads.lean#L360-L383) and
[PhaseCascade.scaleFlux](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/lean/mathlib/Unification/PhaseCascade.lean#L66-L89)
with squared cutoff b². With the conventional minus sign in the
evolution equation this Π is low-mode gain. Its negative is physical
outward transfer, the sign used for the four-fifths limit in
[the increment example](FOUR_FIFTHS_RECORD.md). Pairing against u removes Pₖ. Integration by
parts for finite trigonometric polynomials gives Re⟨u,N(u)⟩ = 0,
also [proved at a sharp split](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/lean/mathlib/Unification/PhaseCascade.lean#L338-L353).
A convention with the opposite sign in the quadratic map reverses the
flux signs. The symmetric vertex
[V_K](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/lean/mathlib/Whole/RecordFourier.lean#L48-L63) of the
[resolved-side comparison](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/docs/RESOLVED_SIDE.md) satisfies V_K(u,u) = 2N(u)
since (p+q)·u(p) = q·u(p).

The horizontal polarizations, three translated masks and curl cancellation
adapt [RecordMatch](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/lean/mathlib/Whole/RecordMatch.lean#L13-L71)
and [the second-difference identity](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/lean/mathlib/Whole/RecordFourier.lean#L258-L274).
That construction has two input slots and omits a plane. The
[self-update recorder theorem](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/lean/mathlib/Whole/SelfUpdateRecorder.lean#L1-L31)
extracts mixed terms by a second difference assuming exactness on an open
set. Here two vertical frequencies keep the mixed term separate in a
single state, avoiding that difference. They bound the polarization
ratios and allow every site of the small grid.

## Encoding into two bands

Take odd m ≥ 1 with 12m ≤ K. Write h = (m−1)/2, M = m³,
P = [−h,h]³ ∩ ℤ³, and x_s = 2πs/m for s in (ℤ/mℤ)³. For real
arrays a,b,c indexed by these sites use unitary coefficients

    A_p = M^(−1/2) ∑_s a_s exp(−i p·x_s),       p∈P,

and likewise B,C. Write e₁,e₂,e₃ for the coordinate unit vectors.
For each p,q in P place the positive-vertical modes of E(a,b) as

    p + 3m e₃             ↦ A_p (1, 0, −p₁/(3m+p₃)),
    q + 8m e₃ + t m e₁   ↦ λ_t B_q (0, 1, −q₂/(8m+q₃)),

where t = −1,0,1, λ₀ = 1 and λ_± = −1/2. Fill the negative modes by
conjugation and everything else by zero. The packets are disjoint, since
the vertical centers differ and the translated horizontal intervals of
length m just meet end to end. These are transverse, zero-mean data.
The polarization ratios have magnitudes below 1/5 and 1/15. Parseval,
both signs and ∑ λ_t² = 3/2 give

    2 (‖a‖² + ‖b‖²) ≤ ‖E(a,b)‖² ≤ 4 (‖a‖² + ‖b‖²).

Use the positive output rectangle

    Ω = {k : |k₁| ≤ 2m−1, |k₂| ≤ m−1, |k₃−11m| ≤ m−1}.

The vertical centers of sums of two input modes are 0, ±5m, ±6m,
±11m, ±16m. Their vertical half-width is 2h = m−1. Hence only the
positive mixed pair reaches Ω, and every frequency of this pair lies
in Ω, inside the truncation. All these sum bands miss the inputs
because the center distance is at least 2m, larger than 3h. Therefore

    Π_b(E(a,b')) = 0  for every radius b and any inputs a,b'.

Use of b as a subscript denotes a radius. Below the radius is 9m.

## One quadratic evaluation

Define the real decoder

    (D y)_s = m^(−5/2) Re ∑_{k∈Ω} exp(i k·x_s) i (k₁ y₂(k) − k₂ y₁(k)).

For one positive mixed pair let u,v be the two displayed polarizations
without the Fourier coefficients or mask. Write k=p+q+11m e₃. After
adding the two ordered terms of N, taking the third curl component
kills the projection. The resulting coefficient in D is

    f(k) = −k₁[(k·u)v₂ + (k·v)u₂] + k₂[(k·u)v₁ + (k·v)u₁].

As a polynomial in k₁ it has leading quadratic coefficient −u₁v₂ = −1.
All three shifts have the same phase at each site. The sum of the
masked values of f(k+t m e₁) is exactly m². This calculation uses the
same polarization v across the shifts, since its first component is
zero. Multiplying by A_p B_q and summing gives

    D N(E(a,b)) = m^(−5/2) m² M (a ⊙ b) = m^(5/2) (a ⊙ b).

The right-hand side is already real before taking the real part.
The decoder uses only Ω. In particular it also kills the linear
viscosity term evaluated at E, and any forcing supported off Ω.

Each residue modulo m occurs at most 4·2·2 = 16 times in Ω.
Since k₁²+k₂² ≤ 5m², Cauchy–Schwarz within residues and Parseval
give

    ‖D y‖² ≤ m^(−5) M · 16 · 5m² ∑_{k∈Ω} |y(k)|² ≤ 40 ‖y‖².

The last factor 1/2 uses reality and Ω∩(−Ω) empty. Choose the largest
allowed odd m. Then m ≤ K/12 < m+2 ≤ 3m. For N/K^(5/2), scale D by
(K/m)^(5/2) ≤ 36^(5/2). For V_K(u,u)/K^(5/2) halve that decoder.
Both bounds are uniform in K. More generally

    m^(5/2)/(8√40) ≤ sup_{‖u‖=1} ‖N(u)‖ ≤ √3 K (2K+1)^(3/2).

The lower bound uses a=b a unit coordinate and the estimates on E,D.
The upper bound uses |q|≤√3K, contraction by Pₖ and the ℓ¹–ℓ²
convolution bound. Thus the normalization is intrinsic to the full
unit sphere in this norm. Typical turbulent states may have a much
smaller response.

## Turning the result into the energy flux

For real c use the real adjoint Z(c)=D* c, explicitly

    Z(c)(k) = i (k₂,−k₁,0) ∑_s c_s exp(−i k·x_s) / (2m^(5/2))    (k∈Ω)

with conjugate opposite values and zero elsewhere. This transverse
choice accounts for both signs in the inner product. Its squared norm
is between ‖c‖²/2 and 40‖c‖². For the lower bound retain just
m ≤ k₁ ≤ 2m−1, 0 ≤ k₂ ≤ m−1, 11m ≤ k₃ ≤ 12m−1 and the opposite
modes, one complete residue grid per sign with k₁²+k₂² ≥ m².

Every wave of E has radius less than 9m, by
(8.5² + 1.5² + 0.5²) < 9² for the widest packet. Every wave of
Z has radius greater than 10m. A sum of a wave of E and a wave of
Z misses ±Ω because the nearest vertical center difference from
±11m is 3m, greater than h+2(m−1). Two Z waves also miss ±Ω.
Consequently, writing W=E(a,b)+Z(c),

    Π_{9m}(W) = Re⟨Z(c), N(W)⟩ = Re⟨Z(c), N(E(a,b))⟩
              = m^(5/2) ∑_s a_s b_s c_s.

Multiplying Z on Ω by exp(iθ) and on −Ω by exp(−iθ) multiplies
this answer by cos θ. Indeed the positive-band pairing was already
real by the masked identity. This changes no mode energy. In
particular forward, zero and reverse transfers coexist at identical
spectral powers. No pressure term, untested cancellation of a pure
quadratic term, or complex input freedom was assumed.

Choose signs σ_s,τ_s and let a_s=A σ_s/√M, b_s=A τ_s/√M,
c_s=A σ_s τ_s/√M for a common real amplitude A>0. Then

    Π_{9m}(W) = m A³ cos θ,         ‖W‖² ≍ A².

In this family, with alignment cos θ bounded below by a positive
constant, order-one flux is equivalent to A ≍ m^(−1/3). Concentrating
the three unit shapes on one common site instead gives m^(5/2) A³,
and order-one flux at A ≍ m^(−5/6). More generally the multiplier of
m A³ is √M times the trilinear contraction of the three unit shapes.
Thus the size of an interaction bank leaves the velocity scaling open.
Here “site” means interpolation coordinates in the encoders, not
independent physical eddies.

For any trilinear decomposition of tr(ABC) with at most M terms, insert
its three lists of linear forms as a,b,c. The entire trace is recovered
from this one radial flux after dividing by m^(5/2). Conversely a
trilinear restriction with three independent slots from Π uses O(K³)
terms by polarization of the real quadrature at
[RecordFourier](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/lean/mathlib/Whole/RecordFourier.lean#L86-L163).
In detail, each of 6(3K+1)³ channels contributes a square of a
linear probe times a linear form from the low-pass energy test.
For a sum of three linear inputs, the coefficient of their three scalar
parameters is a sum of at most three separated products per channel.
Thus the two restrictions have the same logarithmic matrix side as
the [existing arbitrary-encoder theorem](https://github.com/todd866/workshop/blob/c4ad9373bdb1327c58a66171130edf0e0bcc768e/docs/RESOLVED_SIDE.md) under its
rank and cutoff hypotheses. The intermediate conversion of arrays into
and out of velocity has uniform norms after normalization. The linear
forms of a matrix algorithm have their own norms, which this result
does not bound.

## A flat flux spectrum with only six Fourier modes per octave

There is an exact control for how much the observed flux says about
the number of modes or the algebra of the instantaneous update. For
0 ≤ j ≤ J and l = 2^j define

    p_j = (0,0,3l),       q_j = (2l,0,l),       r_j = (2l,0,4l).

Put X(p_j)=a_j e₁, X(q_j)=a_j e₂, X(r_j)=i σ_j c_j e₂
for positive real amplitudes a_j,c_j and signs σ_j. Complete by reality.
Take K = 6·2^J. The extra room is only to accommodate a second
experiment below. All modes are transverse. In the ordered nonlinearity,
an e₂ advector vanishes because all these waves have y coordinate zero.
An e₁ advector can do work only on a q or r mode. Addition of ±p_k
preserves the x coordinate and thus fixes both the octave and the sign
of q or r. To move from one to the other requires k=j. Terms at
unoccupied modes do no instantaneous work.

There is work −2l σ_j a_j² c_j at q_j and +2l σ_j a_j² c_j
at r_j, the same at each opposite, and zero at p_j. Since |q_j| = √5 l
and |r_j| = 2√5 l, the intervals meet without overlap. Precisely,

    Π_b(X) = 4l σ_j a_j² c_j      if √5 l ≤ b < 2√5 l,
             0                    outside all such intervals.

Take σ_j=1, a_j=l^(−1/3), c_j=a_j/4. Every cut in
[√5,2√5·2^J) has unit flux. Either sign can be selected independently
in every octave with the entire mode-by-mode energy spectrum fixed.
The energy associated with index j is (2+1/16) l^(−2/3). In radial
dyadic bins [√5 l,2√5 l), use q_j,p_j and, for j>0, r_{j−1}
instead, giving the same scaling. This is dyadic shell energy.
It does not assert a smooth isotropic spectral density.

In the unit length convention take U = ‖X‖,
ν = 1 / ∑_k |k|² |X(k)|² and Re = U/ν. Then U ≍ 1, the
instantaneous viscous dissipation is exactly one, and

    ν^(−1) = 2(9+5+20/16) ∑_{j=0}^J 2^(4j/3) ≍ K^(4/3).

The viscosity is a choice from the field at this instant. Hence
K ≍ Re^(3/4) and the ambient cube has Θ(Re^(9/4)) modes. Exactly
6(J+1) signed modes are occupied. On the fixed sparse subspace,
including all choices of coefficients on these modes, one can
evaluate the entire Galerkin update using O((J+1)²) real products
by considering every input pair. The same holds for the bilinear
polarization on that subspace. Any matrix side recovered by the
corresponding exact linear restrictions is at most O(√(J+1)) by
input dimension, since both matrix input maps must be injective. The subspace need not be invariant.

## A large product experiment invisible to every radial flux

Keep X with positive signs and J ≥ 4. Let m be the largest positive
odd integer not divisible by 5 with 60m ≤ K, so m ≍ K. In the
two input groups of E, replace each positive wave k by

    F(k) = 5k + m e₂

and use the actual component ratios −F(k)₁/F(k)₃ and
−F(k)₂/F(k)₃ for the two transverse velocities, respectively.
The horizontal shift of the mask is now 5m. Read at sites x_s/5
for this dilated experiment and
multiply the sum at each site by exp(−2i m (x_s)₂/5) before taking
its real part. More explicitly the new decoder D' keeps the terms
5k+2m e₂ for k∈Ω, uses the phase exp(i k·x_s), takes the curl
with the actual wavevector and divides the prefactor m^(−5/2)
by 25. Then, for the modified encoder E',

    D' N(X + E'(a,b)) = m^(5/2) (a ⊙ b).

All coded input modes have second coordinates ±m modulo 5 and third
coordinate zero modulo 5. Every shear mode has second coordinate
zero and third coordinate **nonzero** modulo 5. Thus a zero-sum
triple drawn from both sets is impossible. With one code mode look
at its second coordinate, and with two look at the shear mode's
third coordinate. Triples of only code modes are impossible by their
second coordinates. The decoder selects second coordinate 2m mod 5.
Only positive coded pairs get there, and their vertical centers still
force the mixed term. All required waves remain inside the cube.
The second difference on the curl is now (5m)², explaining 25.
The modified polarization ratios remain below 1/5 in magnitude,
and the new curl coefficients have horizontal length at most
√149 m. Therefore E',D' have uniformly bounded norms by the same
estimates as before, and the mixed update is exactly recovered.
For every radius and all a,b,

    Π_b(X + E'(a,b)) = Π_b(X).

In particular one flat flux profile has both the sparse representative
and an affine family of dimension 2m³ supporting the full independent
product test. Disjointness of the packets and unitary inversion give
the claimed dimension. Changing the profile is unnecessary even
to realize both signs of an arbitrary recovered scalar product.
A forcing supported in the shear modes and a diagonal viscous
term remain invisible to D'. The one evaluation of the update in
this assertion is at X + E'(a,b), distinct from querying the scalar
flux values, which by construction carry no coded information.

For ‖a‖² + ‖b‖² ≤ K^(−2/3) the added energy is O(K^(−2/3)),
concentrated at |k| ≍ K. It preserves the upper and lower scaling
of the occupied inertial dyadic bins. The amplitude U stays of
order one, and even fixing ν to the original value gives total
dissipation of order one. For exact equality of energy, enstrophy
and individual mode powers across a family of dense examples, fix
the magnitude of each A_p and B_q and vary its complex phase,
choosing magnitudes with the stated norm bound. This subset has
real phase dimension m³−1 if the magnitudes are positive and symmetric
under inversion. In each bank the zero mode has a discrete sign and
each of the (m³−1)/2 nonzero pairs contributes one phase, since the
site arrays are real. This family is nonlinear. Opposite choices of the first input give opposite
decoded products although all radial fluxes and individual mode
powers agree.

This shows that the instantaneous flux spectrum, shell scalings
and the order of the Reynolds cutoff cannot identify which input
class a finite vertex must handle. The example distinguishes a
prepared state, an admissible family of finite inputs and exact
computation on all resolved states. It does not establish scale
stationarity, isotropy, or which family the dynamics explores.

## Same observations, polynomially different recorder costs

The two preceding calculations give a strong identifiability test with
the *same entire Fourier power spectrum*. Put ρ = K^(−1/3). For every
site s and independent signs ε,η let

    w_s^{εη} = X + ρ E'(ε δ_s, η δ_s),

where δ_s is a unit coordinate vector. All coded input Fourier
magnitudes are fixed because each small Fourier transform of a point
mass has magnitude 1/√M. The two polarizations do not overlap. Thus
every w has identical individual mode powers and identical flux at
every radial cutoff. This includes identical kinetic energy and
enstrophy. One common choice ν=1/(total enstrophy) yields unit
dissipation, one common Re and the same K ≍ Re^(3/4) comparison.
On these 4M probes the projected outputs satisfy

    D' N(w_s^{εη}) = εη H δ_s,        H = ρ² m^(5/2) ≍ K^(11/6).

Consider any recorder of the form

    Y(w) = L(w) + y₀ + ∑_{t=1}^r f_t(w) y_t

where L is linear and y₀,y_t are fixed output fields. Even allowing
arbitrary scalar features f_t, if
‖D'(Y(w)−N(w))‖ ≤ δH on the probes, 0 ≤ δ < 1, then

    r ≥ (1−δ²)M.

Indeed take (1/(4H)) times the sum weighted by εη over the four
signs at each site. The affine part cancels. After D' this leaves
a vector within δ of δ_s in one common subspace of dimension ≤ r.
The sum of squared distances of the coordinate vectors from that
subspace is its codimension, by the trace of the orthogonal projection.
This is an obstruction even on one level set of the observations.

The result also applies at sufficiently small **relative full-output
error**, with a size-independent threshold. To see this, let P
denote the added coded field, so ‖P‖ = O(K^(−1/3)). For the plain
sum of the lengths of mode coefficients, |X|₁ = O(1) by the
geometric series. The convolution estimate gives

    ‖N(P)‖ = O(K^(5/2) ‖P‖²) = O(H),
    ‖N(X)‖ = O(K |X|₁ ‖X‖) = O(K),
    ‖N(X+P)−N(X)−N(P)‖ = O(K |X|₁ ‖P‖) = O(K^(2/3)).

For the mixed estimate bound the derivative factor by √3 K on either
input before using ℓ¹–ℓ² convolution with X in ℓ¹. Thus ‖N(w)‖ ≤ C H
for a constant C, while the projected output and bounded ‖D'‖ give
the matching lower bound. A relative error δ/(C ‖D'‖) suffices.
The same conclusion holds with the linear viscosity term included
since its projection is zero and its norm is O(νK² ‖w‖)=O(K^(2/3)).

There is another admissible ensemble with the same observation data.
Freeze P at ρ E'(δ₀,δ₀). Give p_j and q_j arbitrary phases and r_j
the product of those phases times its original coefficient, respecting
reality. The only triads doing work in X have exactly the compensating
phases. All mode powers, Re, dissipation and all radial fluxes remain
unchanged. But these states lie in a real linear space of dimension
O(J+1), the span of the shear coordinates and one extra vector.
Every quadratic map on this space has a homogeneous linear-product
recorder with O((J+1)²) scalar products, by expanding in coordinates.
This includes the entire N(w), including its output off the input
support. Both families can be sampled on sets of the same size by
taking any 4M distinct choices of the phases for the second one.
The comparison uses a fixed decoder over each required input family.

Consequently a rule that sees only the mode powers and the entire
instantaneous flux curve cannot estimate the minimum exact number
of quadratic recorder products within any universal constant factor,
even on these fields. The two scales are Ω(Re^(9/4)) and
O((log Re)²). For the large family the matching upper bound is the
six-probe quadrature on all states. This leaves the **admissible
directions of variation** as a substantive additional assumption,
even if a law is required only approximately.

## How dense is the particular six-probe quadrature?

Consider an exact matrix restriction to V_K with arbitrary real linear
encoders and decoder. Compose it with the specific upper quadrature,
so the d=6(3K+1)³ channels have coordinates (grid site, probe).
Fix *any* matrix entry on *any* of the three legs. Its coefficient
vector across the channels is nonzero by exactness. On an input leg,
for each probe it is a real trigonometric polynomial of coordinate
degrees at most K sampled on that grid. Indeed the Hermitian input
makes the sum real. For an output entry it is the decoder functional
applied to the image of the channel basis under recordDecoder.
This has the same degree bound by the negative output phase in that
formula. Taking real parts or any real linear combination preserves
the bound. The same argument applies to any nonzero linear combination
of coordinate probes on a leg, by conciseness of matrix multiplication.

A nonzero such polynomial has at least (K+1)³ nonzero samples on
the (3K+1)³ grid. Multiply by a monomial to put the degrees in
[0,2K]. Choose a nonzero coefficient in the last variable, apply
the bound in one fewer variables to that coefficient and the ordinary
root bound on each surviving line. This is the product-code case of
[the generalized grid bound, Theorem 1.2](https://arxiv.org/abs/1508.06020).
Thus the quadrature requires at least n²(K+1)³ incidences **per leg**,
and every nonzero entry influences points whose projection on each
axis has at least K+1 values. In a nearest-neighbor periodic mesh
this precludes computing the probe vector from one copy of that
entry in o(K) layers. This concerns the explicit sampled
implementation, without ruling out faster shared linear preprocessing
or a different implementation model. A nonzero tail may be arbitrarily
small. Exact support alone gives no analogous sensitivity statement.

## Reproduction and limits

Run `python3 -B checks/verify_self_update_flux.py`. The checker uses
exact cube-root phases on the 3×3×3 interpolation grid, recovers
all 27 products of deterministic test arrays, checks the 108 signed
point probes and compares the full flux curve and mode powers with a
control. It verifies the spectral split with opposite signs included.
The projection cancels from both the curl and the work, so direct tests
use the raw dot products and separately verify transversality. It tests the carrier separation and second differences at
larger m and all 64 sign profiles over six octaves using rational
amplitudes within fixed factors of the stated dyadic law. These are finite tests of the written proofs.

This is an instantaneous statement about a finite Galerkin law. The
quadratic map used here is obtained before any integration in a clock.
No stationary cascade, dynamically reached encoder, emergence of three
spatial directions, or universal law for physical dissipation follows.
