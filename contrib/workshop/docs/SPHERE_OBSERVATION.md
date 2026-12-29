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
| 5–34 | 2 | linear conservation certificates |
| every N ≥ 9 | 2 | line lemma and fibre dimension |
| every N ≥ 5 | 3 | uniform argument and an exact N = 6 check |

Order two is minimal for every N ≥ 4. Order three gives an independent linear method.
Generic means outside a proper algebraic
subset of states. The reconstruction also works after complexification.
At N = 3 velocity and acceleration generically recover spin alone,
and even a complete velocity history cannot recover the whole state.
At N = 2 the field vanishes. At every N ≥ 3 there are also
[nonsteady exceptions](#indistinguishable-nonsteady-histories)
with identical velocity for all time.

Under [controlled initial changes](#controlled-initial-changes)
two fixed perturbations and the baseline suffice for every state
at N ≥ 3, including the passive exceptions.

## Controlled initial changes

Suppose Q can be evaluated at W and at two fixed translates of
the same unknown W. For every N ≥ 3 these three observations
determine W globally. Two fixed translates are minimal with the
baseline. This is an active experiment, separate from observing
derivatives along one trajectory.

In the physical spin basis write E = S₊, F = S₋, Z = S₃ and set

    X = E − F,     B = Z(E+F) + (E+F)Z.
    h = 2iZ,       k = 2X + 6iB.

Both vorticity increments are traceless skew-Hermitian. The spin
generators have L eigenvalue two and B has eigenvalue six by the
spin relations. For each t in {h,k} form

    Q(W+t) − Q(W) − Q(t) = J(t)W.

In particular subtract the known self-interaction of the mixed
probe. Solve these two stacked linear equations and verify the
original observations. Both steps may be independently rescaled
by known nonzero factors, scaling the self-interaction quadratically.

**Injectivity.** Test a common kernel element W = LP over the
complex numbers. Use the usual spin decomposition of traceless
matrices, one copy of each degree 1,…,N−1 with eigenvalue ℓ(ℓ+1)
and one weight-zero line per degree. The first equation gives

    [Z,(L−2)P] = 0.

Thus P = S+D with S in the spin span and D diagonal of degrees
at least two. The second equation becomes

    [X,(L−2)D] + i[B,(L−6)D] − 4i[B,S] = 0.

Transpose in the physical basis separates the first term
(symmetric) from the middle term (antisymmetric). The last term
lies in degree two because the spin action preserves each degree.
Transpose preserves each degree as it commutes with L. Hence
[X,(L−2)D] lies in degree two. Since X acts within each degree
and a diagonal matrix commuting with X is scalar (every adjacent
entry of X is nonzero), D has only degree two. Thus (L−6)D = 0
and D is proportional to Z² minus its scalar part.

Now [X,Z²] = −B. The trace pairing of B with [B,S] is zero,
whereas Tr(B²) > 0 since B is nonzero Hermitian for N ≥ 3.
So D vanishes. Finally no nonzero spin element commutes with B.
Indeed [E,B] and [F,B] have nonzero opposite weight-two components
proportional to E² and F² respectively, and [Z,B] has nonzero
weight-one components. Thus S vanishes as well.

**Lower bound.** For any one fixed translate t the real linear
map J(t) has image orthogonal to spin by angular momentum
conservation and polarization. Take a nonzero real kernel element
v. The states ±v have identical Q values and their translates
t±v do too. More generally any two fixed offsets reduce to this
case by translating the unknown. At N = 2 the field vanishes
identically, so no number of such evaluations suffices.

### Continuous adaptation cannot save a query

Even if the second offset t depends continuously on the first
answer Y = Q(W), two evaluations cannot recover every state.
Fix any positive radius R in the real traceless skew-Hermitian
space of dimension n = N²−1. On the sphere of radius R the map

    W ↦ Q(W + t(Q(W)))

is continuous into the spin complement of dimension n−3. By the
[Borsuk–Ulam theorem](https://encyclopediaofmath.org/wiki/Borsuk-Ulam_theorem)
(pad with zero coordinates to dimension n−1), some antipodal
pair has the same second answer. Its first answers already agree.
Every deterministic decoder therefore incurs error at least R
on one member in Frobenius norm, even with exact answers and known
radius. Returning zero attains that worst-case bound. Continuity
on the attainable first answers at that radius suffices. This
argument leaves arbitrary discontinuous choices open. At N = 3
the [zero-answer construction](TORUS_OBSERVATION.md#minimum-number-of-velocity-evaluations)
also rules out unrestricted two-query recovery over all states.

### Error bound for the fixed pair

Use physical Frobenius norms and exact offsets αh, βk with nonzero
real α, β. Suppose each of the three velocities has additive error
of norm at most ε. Subtract the known self-interactions and divide
the differences by their respective steps. Write A = J(h), C = J(k)
and r = N−1. A two-stage least-squares decoder has state error at most

    3 ε/|α| + (√3/4) · (2ε/|β| + (4r+8r²)·3ε/|α|).

First recover the component perpendicular to ker A by least squares.
There A acts by i times the magnetic weight times (1−2/λ) on each
degree with eigenvalue λ ≥ 6 and nonzero weight. Hence the error is
at most 3ε/|α|. Subtract C applied to this estimate from the second
response and solve by least squares on ker A. We show below that
the inverse on its range there has norm exactly √3/4 for every
N ≥ 3. Also ‖C‖ ≤ 4r + 8r² by the commutator
bound, since ‖L⁻¹‖ = 1/2, ‖X‖op ≤ r and ‖B‖op ≤ r². Indeed
C(W) = [X+iB,W] + [L⁻¹W,2X+6iB]. The triangle inequality now
gives the displayed bound without independence of observation errors.

**Restricted gain.** For vorticity S+D in ker A, with spin S
and diagonal D of degrees ≥ 2, put

    R = C(S+D) = −2i[B,S] + [X,(1−2L⁻¹)D] + i[B,(1−6L⁻¹)D].

Project onto the symmetric matrices of degrees ≥ 3 together with
the B line. This keeps exactly the middle term by the injectivity
argument above. On a weight-zero vector of degree ℓ, commutation
with X has gain √(2ℓ(ℓ+1)) by the two orthogonal ladder images.
Thus the squared gain on the degree-two diagonal is g = 16/3,
with no other response from that input. On all higher diagonals
the middle term alone has squared gain at least 50/3 (λ ≥ 12).

On the spin basis i(E+F)/2, X/2, iZ the Gram matrix is
N(N²−1)I/12. After commutation with iB it becomes

    N(N²−1)(N²−4) diag(1,4,1)/15.

Both Gram formulas
are polynomials of degree at most five in N. In a trace of a word
of length ≤ 4 in the rational ladder basis, a closed path uses
equally many raising and lowering steps. Each lowering contributes
a quadratic factor and each Z a linear one. Summation over starting
indices adds at most one degree, with boundary-crossing paths zero
because the returning or outgoing lowering factor vanishes there.
The checker verifies seven sizes, more than sufficient.

**The only possible cancellation.** The spin response has squared
gain at least a = 16(N²−4)/5. Only its iZ component can overlap
the last term in R, which has weights ±1. The other two spin
generators give only weights 0 and ±2. Moreover the projection
of the last term onto [B,Z] only uses the degree-three part D₃.
Indeed moving the commutator by trace cyclicity pairs the diagonal
input with [B,[B,Z]], a polynomial of degree at most three in
spin generators by the commutation relations. Products of up to
three generators have spin degree at most three by tensor addition.
The multiplier kills degree two and the input excludes spin.

For N ≥ 4 the squared norm of this projection is b‖D₃‖² with

    b = 48(N²−9)/35.

For an exact certificate take T = 20Z³−(3N²−7)Z, G = [B,Z],
H = [B,T]/2. The odd diagonal T is orthogonal to Z by summing
second and fourth powers. It is nonzero at N ≥ 4 and lies in
degree three since the degree-two diagonal is even. The factor
1/2 is 1−6/12. The identity

    35 Tr(GH)² = −48(N²−9) Tr(G²) Tr(T²)

gives the formula by orthogonal projection. Both sides have
degree at most fourteen in N by the same ladder argument, counting
explicit powers of N as well. G has word degree at most two and
H at most four since commutation with a spin generator preserves
word degree. The checker evaluates the cleared identity at all
fifteen integers from two through sixteen.

Let s be the norm of the iZ component and d = ‖D₃‖. Discarding
the remaining orthogonal part of the last term, the excess over
g times squared input norm in this coupled pair is at least

    (√a s − √b d)² + (50/3−g)d² − g s².

This is positive definite. The first diagonal entry is a−g > 0
and the determinant is (a−g)·34/3 − gb > 0 since b < a/2 and
a ≥ 16. At N = 3 there is no degree three and no cancellation.
All other directions have strictly greater squared gain than g
except the degree-two diagonal. This proves sharpness for the
restricted solve. The combined noise bound need not be sharp.

### Balancing the probe under a norm budget

Keep h and replace k by k₀ = 2X + 6iB/N. Use the same first
solve, then minimize the second residual in the norm

    ‖Y‖₋ = ‖L^(−1/2)Y‖.

Project noisy data onto the traceless skew-Hermitian space first.
With offsets αh and βk₀ and the preceding error assumptions, the
physical Frobenius state error is bounded by

    51 ε/|α| + 4 ε/|β|.

Thus the amplification is bounded uniformly in N for fixed steps.
The probe norms themselves grow, as quantified below.

**Lower gain on the first kernel.** In the preceding proof divide
the spin and last terms by N and weight each output degree by
1/√λ. The middle term now has squared gain 2(1−2/λ)², at least
8/9 on degree two and 25/18 on higher degrees. All orthogonality
statements persist since the projections respect degree. For the
coupled pair replace a,b by a₀ = a/(6N²), b₀ = b/(6N²) because
the spin output has degree two. We have a₀ ≥ 8/27 and b₀ < a₀/2
when the pair exists. For target squared gain 1/4 the determinant

    (a₀−1/4)(25/18−1/4) − b₀/4

is positive by these bounds. The uncoupled spin directions also
clear 1/4. Hence the second inverse has norm at most two from
weighted output to physical input.

**Upper gain for propagation of first-stage errors.** For any
test matrix Y with ‖L^(1/2)Y‖ = 1, the three squared commutator
norms with the Cartesian spin generators sum to one by definition
of L. Thus ‖[X,Y]‖ ≤ 2 and ‖[B,Y]‖ ≤ 2√2 r by expanding
B = 2(ZS₁+S₁Z) and using operator norms r/2 for Z and S₁.
Duality and cyclicity of trace therefore give

    ‖J(k₀)W‖₋ ≤ (2 + 4√2 r/N) ‖W‖ ≤ 8 ‖W‖,

since the input multipliers 1−2L⁻¹ and 1−6L⁻¹ have norms at
most one and two respectively. The first error is ≤ 3ε/|α|.
The second is ≤ 2(2ε/|β| + 8·3ε/|α|), proving the estimate.

**Cost of fixed physical perturbations.** Both offsets before
scaling have norm at most 2N^(3/2). Indeed ‖B‖² equals
‖[B,Z]‖² by its weights ±1, so the Gram formulas above and
orthogonality give

    ‖k₀‖² = 16 N(N²−1)/12 + 36 N(N²−1)(N²−4)/(15N²).

Taking both steps equal to M/(2N^(3/2)) for M > 0 therefore
gives error ≤ 110 N^(3/2) ε/M with each offset norm ≤ M.

This order in N is necessary for any probes confined to degrees
one and two under the same per-offset budget and adversarial
absolute error. Take the unit spin v = iZ/‖Z‖. For any allowed
offset t with degree-two part t₂,

    ‖J(t)v‖ = ‖[v,t₂]‖/3 ≤ 2M/(3‖Z‖)

by the magnetic weights. The states ±δv with δ = 3‖Z‖ε/(2M)
both admit the same noisy answer Q(t) to every query since
Q(v) = 0. Even adaptive repetition cannot distinguish them in
this error model. Worst-case error is at least δ, with
‖Z‖² = N(N²−1)/12. This lower bound assumes unrestricted states
and does not address higher-degree probes or random noise.

### Allowing all probe degrees

With the same Frobenius budget M per offset and absolute error ε
per velocity, the worst-case recovery error with unrestricted
degrees and unrestricted query count is of order

    N^(7/6) ε/M.

Here N ≥ 8, states are unrestricted and errors may be adversarial.
The elementary upper bound uses N²+3 evaluations including the
baseline. The constructions below reduce this to eight, five
and finally four for all sufficiently large N.
The lower bound allows even adaptive repetition. For three
evaluations the [polar pair](SPHERE_POLAR_PAIR.md) attains the
optimal fixed-probe rate below.

**Upper bound.** Use unit probes along the three spin axes, and
separately an orthonormal basis of all N²−1 traceless skew-Hermitian
matrices adapted to degree. Scale each by M. After baseline and
self-interaction subtraction and division by M, solve by least
squares, giving the basis group total weight one (uniform average)
and the three axis probes weight one each. Repeated probes may
reuse the same answer. The stacked error is at most 4ε/M.

The squared response form is rotation invariant since each sum
over an orthonormal basis is independent of basis and J is equivariant.
It is therefore scalar on each degree with no cross terms by the
multiplicity-one decomposition. For a unit vector v of degree ℓ,
λ = ℓ(ℓ+1), the axis sum alone gives

    λ(1/2−1/λ)² / ‖Z‖²

by the Casimir identity. For ℓ ≥ N^(1/3) this is at least
N^(−7/3) since ℓ ≥ 2.

For ℓ < N^(1/3) sum over basis elements t of degrees j ≥ 2ℓ.
Then ‖J(t)v‖ ≥ ‖[t,v]‖/(2λ). The unweighted commutator sum of
squares over the full basis is 2N by diagonalizing v and summing
squared eigenvalue differences. The omitted degrees contribute
at most 4((2ℓ)²−1)/N. Indeed Σ t†t over the omitted basis is
scalar by irreducibility on the physical space, with trace equal
to the omitted dimension (here † denotes adjoint). Apply the
squared triangle bound to tv−vt. Since 16ℓ² ≤ N² for N ≥ 8,
at least N remains. Thus the averaged squared response is at
least N/(4λ²(N²−1)) ≥ N^(−7/3)/16. Inverting the stacked map
gives error ≤ 16 N^(7/6) ε/M.

**Matching obstruction.** Put θ = N^(−2/3), z = exp(iθ) and
start with the complex diagonal Pⱼ = z^j. Subtract its mean.
For dⱼ = (j+1)(N−1−j) including d₋₁ = d_{N−1} = 0, the diagonal
W = LP has entries

    Wⱼ = z^j [dⱼ(1−z) + dⱼ₋₁(1−conjugate(z))].

The real part of the bracket is (dⱼ+dⱼ₋₁)(1−cos θ). Summing it
and using Cauchy–Schwarz gives ‖W‖ ≥ N^(5/2)θ²/16 since the
weight sum is N(N²−1)/3 and 1−cos θ ≥ θ²/4.
The bracket has modulus ≤ N²θ²/4 + Nθ by its real and imaginary
parts. Its consecutive difference has modulus ≤ Nθ² + 2θ
by the first and second differences of d. Thus consecutive W
entries differ by at most 5N²θ³ = 5.

Take the larger in norm of the real and imaginary parts of W
and multiply it by i, applying the same operation to P. Denote
the resulting physical pair by W₀,P₀. We have ‖P₀‖op ≤ 2,
‖W₀‖ ≥ N^(7/6)/(16√2), and Q(W₀) = 0. For any allowed offset t,

    ‖J(t)W₀‖ ≤ 4M + 5‖[Z,L⁻¹t]‖ ≤ 7M.

Indeed entrywise diagonal differences of W₀ are bounded by five
times the index distance, and the magnetic multiplier |m|/λ is
at most 1/2. Hence ±εW₀/(7M) both allow the identical answer
Q(t) at every step. This gives the claimed lower order.

### Eight evaluations suffice asymptotically

The same N^(7/6) noise rate holds using the baseline, three
unit spin axes as above and four more probes. This is an
existence result with a randomized design for sufficiently
large N. The offsets are fixed before observing the state.

Choose two independent Haar unitaries U₁,U₂. For each U take

    (U−U†)/2,     i(U+U†)/2,

remove the scalar part and divide by √N. These skew-Hermitian
probes t have Frobenius norm at most one. Multiply all seven
probes by M and solve the baseline-subtracted linear system with
equal weights, after subtracting Q(Mt) and dividing by M.

**Two design checks.** With probability tending to one both of
the following hold, without needing independence between them.

1. The average of conjugations by U₁,U₂ and their adjoints
   has largest eigenvalue at most 0.9 on traceless matrices.
   This follows from [Hastings, Random Unitaries Give Quantum
   Expanders, p. 2 following (3)](https://arxiv.org/pdf/0706.0556#page=2)
   with D = 4, since √3/2 < 0.9.
2. Each of the four probes satisfies
   ‖L⁻¹t‖op ≤ N^(−5/4). To see this, let Πℓ project to degree ℓ.
   Haar second moments give E‖ΠℓU‖² = (2ℓ+1)/N by entrywise
   orthogonality. The adjoint preserves degree, so
   E‖Πℓt‖ ≤ √(2ℓ+1)/N. For any degree-ℓ matrix H,

       ‖H‖op ≤ √((2ℓ+1)/N) ‖H‖.

   Indeed for an orthonormal basis of that degree the sum of
   basis adjoint-products is (2ℓ+1)I/N by rotation invariance.
   Apply Cauchy–Schwarz on each unit vector. Consequently
   E‖L⁻¹t‖op ≤ N^(−3/2) Σ_{ℓ=1}^{N−1} (2ℓ+1)/(ℓ(ℓ+1)).
   Markov's inequality and a union bound give the claim.

**Uniform gain.** For a unit physical input W put P = L⁻¹W.
For each U the squared norms of the two commutators [t,P]
sum to ‖[U,P]‖²/N by orthogonality of the Hermitian and
skew-Hermitian parts in the real Frobenius metric. Thus the first
check gives total squared norm at least 0.4‖P‖²/N by expanding
both unitary commutators. In J(t)W the other term [L⁻¹t,W]
has stacked norm at most 4N^(−5/4) by the second check.

If at least half the squared input norm lies in degrees
ℓ ≥ N^(1/3), the three axis probes alone have combined gain
at least N^(−7/6)/√2 by the preceding axis formula. Otherwise
‖P‖ ≥ N^(−2/3)/(2√2), so the four other probes have gain at least

    N^(−7/6)/√20 − 4N^(−5/4).

This exceeds N^(−7/6)/10 for sufficiently large N. The stacked
error after subtraction is at most 2√7 ε/M. Hence the worst-case
state error is at most 20√7 N^(7/6) ε/M for these designs.
The probability concerns the design alone, uniformly over all
inputs and adversarial errors. The asymptotic threshold from
these estimates is very conservative. At a given finite size one
can instead test the least singular value of the actual system.

With NumPy installed, run
`OPENBLAS_NUM_THREADS=1 python3 -B checks/verify_sphere_observation.py --unitary`.
This also tests seeded designs numerically at N = 5,8,12,
computing the channel gap and the stacked singular values directly
and solving from quadratic observations. These finite checks
do not assert the two sufficient asymptotic conditions at small N.

### Five evaluations with one Gaussian probe

Keep the baseline and the three normalized axes. For the fourth
offset use Mt where t = G/(2N) and G has independent standard
real normal coordinates in a Frobenius orthonormal basis of
traceless skew-Hermitian matrices. Reject draws with ‖t‖ > 1.
With probability tending to one the stacked response has least
gain at least N^(−7/6)/10 before multiplication by M. Equal-weight
least squares therefore gives state error at most 40 N^(7/6) ε/M.
This alternative uses no expander theorem.

**Design estimates.** Put K = ceil(32 N^(1/3)). Only sufficiently
large N with K < N−1 are needed. With probability tending to one,

* ‖t‖ ≤ 1, ‖t‖op ≤ 8/√N and ‖L⁻¹t‖op ≤ N^(−5/4),
* ‖[t,P]‖ ≥ ‖P‖/(2√N) for all physical P of degrees 1 through K.

The first norm follows by chi-square concentration (or Chebyshev).
For the operator norm, the quadratic form of the Hermitian matrix i·t
on any fixed complex unit vector is real normal of variance at
most 1/(4N²), by orthogonal projection of the rank-one projector.
Use a 1/4-net of the complex unit sphere with at most 9^(2N)
points. If all absolute forms there are ≤ 4/√N, approximating
a maximizing vector costs at most half the operator norm.
The failure probability is at most 2·9^(2N) exp(−32N).
The inverse Laplacian estimate follows as for the unitary probes
since E‖Πℓt‖² = (2ℓ+1)/(4N²). Rejection thus preserves the
high-probability conclusions.

For fixed unit P, ‖[G,P]‖² is a weighted sum of independent
squared standard normals with weights w given by the squared
singular values of commutation with P. Their sum is 2N by the
full-basis identity above. Their maximum is at most 4‖P‖op²,
hence at most B = 4K(K+2)/N on this low space by the same
adjoint-product argument. For s = 1/(8B), exponential Markov
and log(1+x) ≥ x−x²/2 give

    Pr(‖[G,P]‖² ≤ 3N/2)
      ≤ exp(3Ns/2 − s Σw + s² Σw²) ≤ exp(−N/(32B)).

Take a 1/256-net of the low unit sphere. Its size is at most
513^(K(K+2)), since its real dimension is K(K+2). Both nets
used here follow by packing disjoint half-radius balls around
a maximal separated set. The negative exponent has order N^(4/3)
and dominates the log net size of order N^(2/3). On the operator
norm event, passing from a net point to any unit vector loses
at most 16/(256√N) in the t commutator. Since √(3/8)−1/16 > 1/2,
this proves the second design estimate.

**Why one random direction suffices.** As before the axes handle
any unit W with at least half its squared mass in degrees ≥ N^(1/3).
Otherwise split P = L⁻¹W at degree K. The part through K has norm
at least N^(−2/3)/(2√2) from the degrees below N^(1/3). The
remaining tail has norm at most 1/K². Thus even allowing cancellation,

    ‖J(t)W‖ ≥ (1/(4√2) − 16/1024) N^(−7/6) − 2N^(−5/4).

Here the tail costs at most 2‖t‖op/K² and the final term bounds
[L⁻¹t,W]. This gives the asserted gain for sufficiently large N.
The design is drawn once and works simultaneously for all states.

The same `--unitary` command also tests the Gaussian system by
direct reconstruction at 5,8,12. It reports the scaled least gain
of the full system and separately checks the commutator on degrees
through ceil(N^(1/3)) for illustration. The latter cutoff is smaller
than in the proof because the asymptotic cutoff exceeds the entire
spectrum at these test sizes.

### Four evaluations by mixing the probes

Keep the baseline. For each normalized spin axis aⱼ draw an
independent Gaussian tⱼ as above, rejecting norms above one.
Use the three offsets M(aⱼ+tⱼ)/2. All meet the budget. With
probability tending to one this fixed design attains the same
N^(7/6) error order simultaneously for every physical input.
The constants below serve to prove the rate.

Write A for the stack of the three J(aⱼ) and R for the stack
of the three J(tⱼ), before averaging. Let Π project onto the
orthogonal complement of the range of A in the triple output
space. We first quantify what survives this projection.

**Projection identity.** The sum of the three diagonal blocks
of I−Π equals the projection onto degrees ≥ 2. Indeed A vanishes
on spin. On degree ℓ ≥ 2 its components are the infinitesimal
rotations times the same nonzero scalar. Dividing those rotations
by √(ℓ(ℓ+1)) gives a stacked isometry by the Casimir identity.
Each rotation is skew-adjoint, so summing the products of each
normalized component with its adjoint in the opposite order also
gives identity. The degree summands are orthogonal.

**Projected Gaussian bound.** Put K = ceil(256 N^(1/3)), taking
N sufficiently large. For all physical P of degrees through K,
with high probability,

    ‖Π ([tⱼ,P])ⱼ‖ ≥ ‖P‖/(2√N).

To see this, first take unit P and use unscaled independent Gⱼ.
The sum of weights in the projected Gaussian squared norm is at
least 4N. Before projection it is 6N. Each output block has the
same covariance Σ of trace 2N and cross covariances vanish.
The trace lost is therefore Tr(Σ Σⱼ (I−Π)ⱼⱼ) ≤ 2N by the identity
above. All weights remain bounded by B = 4K(K+2)/N since the
unprojected linear map is block diagonal and projection contracts.
With s = 1/(8B) the same exponential estimate at threshold 2N
has exponent at most 2Ns − (s−s²B)4N = −3N/(16B).
The preceding 1/256-net argument still works. The scaled gain
on the net is at least 1/√(2N), and the loss is at most
16√3/(256√N) by the three operator bounds. This proves the
claim. As before the probability estimate precedes rejection.

**Controlling cancellation.** Fix any unit W and set P = L⁻¹W.
Use the simultaneous design bounds from above. There are two cases.

* If ‖P‖ ≤ N^(−2/3)/100, less than half the squared mass of W
  can be below degree N^(1/3), by the low-degree estimate in the
  five-evaluation proof. Thus ‖AW‖ ≥ N^(−7/6)/√2. Meanwhile
  ‖RW‖ ≤ 16√3 ‖P‖/√N + 2√3 N^(−5/4), leaving a positive
  constant times N^(−7/6) by the reverse triangle inequality.
* Otherwise the part of P above K has norm at most 1/K².
  Applying Π removes AW exactly. The projected estimate and
  the operator bounds give

      ‖Π RW‖ ≥ (1/200 − (1/2+16√3)/256²) N^(−7/6)
                 − 2√3 N^(−5/4).

  The two tail costs are the lost low norm and the direct
  commutator of the high tail. The final term comes from
  commutation of W with the three inverse probe Laplacians.

Hence (A+R)/2 has least gain at least N^(−7/6)/1000 for all
sufficiently large N on these events. Subtract the self-interaction
of each **combined** offset, including its cross term. As the
stacked noise after differencing and dividing by M is bounded by
2√3 ε/M, least squares gives error ≤ 2000√3 N^(7/6) ε/M.
Together with the [two-offset obstruction](SPHERE_TWO_PROBES.md),
this makes four evaluations minimal for a uniform guarantee of
this order in the deterministic baseline model. For arbitrary
offset rules the obstruction already follows at small noise.

For the baseline and only two offsets, the [polar pair](SPHERE_POLAR_PAIR.md)
and the [universal obstruction](SPHERE_TWO_PROBES.md#lower-bound)
give optimal worst-case error Θ(N^(55/46) ε/M) with fixed probes
for all ε > 0. The [adaptive extension](SPHERE_ADAPTIVE.md)
gives the same order at every ε > 0 for continuous deterministic
offset rules, and for 0 < ε ≤ M² N^(−37/46) for arbitrary
deterministic rules. The order for discontinuous rules at
larger noise remains unresolved here.

The `--unitary` test also verifies the projection identity by SVD,
checks the projected low commutator at the smaller illustrative
cutoff and reconstructs directly from the three mixed offsets
and baseline at N = 5,8,12. These are numerical checks.

### What happens if we drop the third mixed probe?

Use just the x and y offsets of the four-evaluation design, plus
the baseline. With probability tending to one the worst-case
error for these three observations is of order

    N^(13/10) ε/M.

This improves the fixed-budget exponent 3/2 of the low-degree
construction. It also shows why simply deleting one axis loses
the 7/6 rate. The lower bound here is for this particular design.

**Two-axis projection.** Use A,R,Π as above with two components.
On degree ℓ ≥ 2 put λ = ℓ(ℓ+1). The squared axis gain at weight m
is now

    (λ−m²)(1/2−1/λ)² / ‖Z‖².

Indeed subtract the z contribution from the Casimir sum. The
sum of diagonal blocks of I−Π now has eigenvalue

    Σ_{r=m±1, |r|≤ℓ} (λ−mr)/(2(λ−r²))

at that weight. To see this, normalize each input weight column
of the stacked rotations by √(λ−r²). These normalized columns
are orthonormal. A unitary change of the two output coordinates
replaces x,y rotations by raising and lowering divided by √2,
up to phases. This preserves the block sum and gives the formula
by squaring the ladder coefficients. On spin the block sum is zero.

Every displayed eigenvalue is at most 3/2. Take m ≥ 0 by symmetry.
Each summand is (1 + r(r−m)/(λ−r²))/2. For m ≥ 1 the lower
neighbor contributes at most 1/2 and the upper at most one since
λ−r² ≥ ℓ. At zero the sum is λ/(λ−1) ≤ 6/5.

**Projected estimate.** Now take K = ceil(256 N^(2/5)). In the
previous projected Gaussian argument the unscaled sum of weights
is at least N, since the loss is at most (3/2)·2N out of 4N.
The same B = 4K(K+2)/N and s = 1/(8B) give failure probability
at most exp(−3N/(64B)) for squared norm below N/2 at a fixed
unit low-degree input. The negative exponent has order N^(6/5)
against net log size O(N^(4/5)). After scaling by 1/(2N) and
subtracting the net loss, the constant is at least
1/√8 − 16√2/256 > 1/4. Thus uniformly through degree K,

    ‖Π ([tⱼ,P])ⱼ‖ ≥ ‖P‖/(4√N).

Use also ‖L⁻¹tⱼ‖op ≤ N^(−7/5) with high probability by the same
O(N^(−3/2) log N) expectation and Markov bound.

**Recovery.** For unit W write P = L⁻¹W. If ‖P‖ ≤ N^(−4/5)/100,
the part of W below degree N^(2/5) has norm at most 2/100.
Since λ−m² ≥ ℓ the two axes then give gain at least
N^(−13/10)/√2. As before the random terms cost at most
16√2 ‖P‖/√N + 2√2 N^(−7/5). Otherwise project off A. Splitting
at K exactly as above gives

    ‖Π RW‖ ≥ (1/400 − (1/4+16√2)/256²) N^(−13/10)
                 − 2√2 N^(−7/5).

In both cases (A+R)/2 has least gain at least N^(−13/10)/2000
for sufficiently large N, proving the least-squares upper bound.

**Matching hard input.** Take ℓ = ceil(N^(2/5)) and normalize
E^ℓ−F^ℓ to a unit physical v. This consists of the highest and
lowest weights of degree ℓ. Thus Q(v) = 0 and λ−m² = ℓ. The
axis formula gives ‖Av‖ = O(N^(−13/10)). Since L⁻¹v = v/λ,
the same random-term bound gives ‖Rv‖ = O(N^(−13/10)).
Consequently for a sufficiently small absolute c > 0 the two
states ±c N^(13/10) ε v/M admit identical noisy answers Q(t)
at every actual offset t including zero. This proves the lower
bound for any decoder using these observations.

The same numerical command checks all two-axis block-sum
eigenvalues, the extreme-weight response, the illustrative low
projection and direct three-evaluation reconstruction at 5,8,12.
The reported full gain for this design is scaled by N^(13/10).

### A necessary condition for adaptive three-evaluation designs

Consider deterministic strategies using the baseline and two
offsets of Frobenius norm at most M. The choices may depend
arbitrarily on earlier noisy answers. Follow the exact answers
of the zero state and write the two offsets on that path as
tⱼ = sⱼ + bⱼ, separating spin from degrees ≥ 2. Define

    η = maxⱼ ‖L⁻¹bⱼ‖ / M

using Frobenius norms. For 2 ≤ ℓ ≤ N/2 the worst-case state
error under absolute velocity noise ε is at least

    ε / (M [ 2√ℓ/N^(3/2) + 8ℓ^(1/4)(η + 1/ℓ²)/√N ]).

In particular, if the non-spin parts on that path only use
degrees ≥ c N^(4/9) for some fixed c > 0, the worst-case error
is Ω(N^(23/18) ε/M). Take ℓ = ceil(N^(4/9)) for sufficiently
large N and use η ≤ c^(−2) N^(−8/9). This excludes the optimal
unrestricted exponent 7/6 for this class, independently of
how the high-degree components are distributed or correlated.

**Ladder estimate.** The unit Frobenius normalization v of
E^ℓ−F^ℓ satisfies ‖v‖op ≤ 4ℓ^(1/4)/√N. Indeed the squared
entries of E^ℓ divided by (ℓ!)² are

    wⱼ = binom(j+ℓ,ℓ) binom(N−1−j,ℓ),   0 ≤ j ≤ n = N−1−ℓ.

Their sum is binom(N+ℓ,2ℓ+1) by counting subsets by the median.
The normalized weights are a mixture of binomial probabilities
binom(n,j)p^j(1−p)^(n−j) against the density

    (2ℓ+1) binom(2ℓ,ℓ) p^ℓ(1−p)^ℓ,    0 ≤ p ≤ 1,

by the integer beta integral. Its maximum is at most 3√ℓ since
binom(2ℓ,ℓ)/4^ℓ ≤ 1/√(ℓ+1) by induction. Each binomial probability
integrates to 1/(n+1), giving max wⱼ / Σwⱼ ≤ 6√ℓ/N. The ladder
power has one occupied band, so its squared operator norm is
its largest squared entry. The two opposite bands are Frobenius
orthogonal. The triangle inequality now gives the stated bound.

**Indistinguishable inputs.** Rotate coordinates so both spin
parts are in the xy plane. This is possible even if the offsets
are dependent. Spin rotations preserve L and both norms. In these
coordinates use v above. It has Q(v) = 0. The two-axis formula
and Cauchy–Schwarz give

    ‖J(sⱼ)v‖ ≤ M√ℓ/(2‖Z‖) ≤ 2M√ℓ/N^(3/2).

For the remaining part, bound both commutators using ‖v‖op and
L⁻¹v = v/(ℓ(ℓ+1)). This gives

    ‖J(bⱼ)v‖ ≤ 2M ‖v‖op (η + 1/ℓ²).

Taking δ equal to the displayed error lower bound, both ±δv
permit the zero state's answers at every step since their
translated velocities differ from Q(tⱼ) by ±δJ(tⱼ)v. Thus the
strategy follows exactly the chosen path on both inputs and one
error is at least δ. No continuity of the decision rule is used.

**Design implication.** A uniform O(N^(7/6) ε/M) guarantee would
require η = Ω(N^(−7/9)) by the same choice of ℓ. In particular
a sufficiently large constant C forces some nonzero component in
degrees 2 through C N^(7/18), since degrees above that cutoff
contribute at most C^(−2) N^(−7/9) to η. This necessary condition
alone gives no construction or impossibility for general offsets.

The default checker verifies the integer weight sums and maximum
bounds through N = 128. At sizes 3–9 it checks both translated
velocity identities directly for nonorthogonal axis components
with a shared highest-degree term.

### How much intermediate-degree strength is necessary?

The same zero-state argument yields a stronger restriction by
retaining one spin derivative of the inverse probe. Define

    γ = maxⱼ ‖L^(−1/2)bⱼ‖ / M.

For 2 ≤ ℓ ≤ N/2 and ℓ³ ≤ N² the error is at least

    ε / (M [2√ℓ/N^(3/2) + 10ℓ^(5/4)γ/N^(3/2) + 8ℓ^(−7/4)/√N]).

Two consequences for the same deterministic adaptive setting follow.

* The Ω(N^(23/18) ε/M) lower bound already holds if non-spin
  components start at c N^(2/9), improving the previous cutoff
  c N^(4/9). Indeed γ ≤ c⁻¹ N^(−2/9) and ℓ = ceil(N^(4/9))
  balances the three terms up to constants.
* A uniform O(N^(7/6) ε/M) guarantee requires γ ≥ c₀ N^(−4/21)
  for some c₀ > 0. To see this, let C be the error constant and
  take ℓ = ceil(A N^(8/21)) with 8 A^(−7/4) < 1/(3C).
  The first bracket term is o(N^(−7/6)), so the middle one must
  be at least N^(−7/6)/(3C) eventually. For the maximizing offset
  the degrees above (2/c₀) N^(4/21) contribute at most half this
  required γ bound in weighted norm. Since L^(−1/2) has norm
  1/√6 on the non-spin space, the offset must spend at least
  (√6 c₀/2) M N^(−4/21) in Frobenius norm on degrees from two
  through that cutoff. All statements concern the zero-state path.

**Proof of the estimate.** Write A₀ = N/2. Each ladder step has
size at most A₀ since its square is A₀²−(j+1−A₀)². Choose the
ℓ consecutive steps with midpoint nearest A₀ in the j+1 coordinate.
Their squared product divided by A₀^(2ℓ) is at least

    1 − [ℓ(ℓ²−1)/12 + ℓ/4]/A₀² ≥ 1/2.

Here the midpoint displacement is at most 1/2, the product of
1−x factors is bounded below by one minus their summed deficits,
and ℓ(ℓ²+2)/(3N²) ≤ 1/2 by the hypotheses. Combining this one
entry with the earlier maximum-atom estimate gives

    A₀^ℓ / ‖E^ℓ‖ ≤ √12 ℓ^(1/4)/√N.

For any physical H telescope the commutator

    [E^ℓ,H] = Σ_{r=0}^{ℓ−1} E^r [E,H] E^(ℓ−1−r).

Do the same for F. The sum of the two first-commutator norms
is at most 2‖L^(1/2)H‖ by the Casimir formula. Dividing by
√2 ‖E^ℓ‖ to normalize the opposite bands gives

    ‖[v,H]‖ ≤ 10 ℓ^(5/4) N^(−3/2) ‖L^(1/2)H‖.

Apply this to H = L⁻¹bⱼ. For [L⁻¹v,bⱼ] keep the earlier
operator-norm bound. Adding the unchanged spin term and using
the same antipodal states proves the result. This estimate alone does
not exclude designs with enough strength at intermediate degrees.

The checker verifies the squared product estimate by integer
arithmetic through N = 128 and both telescoping identities
directly on dense streams at sizes 3–9.

### When intermediate strength has the wrong symmetry

Fix D ≥ 2 and c > 0 independently of N. In the same adaptive
experiment suppose each zero-path offset consists of degrees
1 through D and an arbitrary tail in degrees ≥ c N^(2/9).
Take N large enough that these bands are disjoint. Choose a
common plane containing the spin components and call its normal
the z axis. Split the low degrees by reflection z ↦ −z in the
spherical harmonic symbols, as defined below. Let ρ be the
maximum Frobenius norm of the odd low parts divided by M.

For 2 ≤ ℓ ≤ N/2 with ℓ³ ≤ N², the worst error is at least

    (ε/M) / [C_D (√ℓ + ρℓ)/N^(3/2)
             + (10/c) ℓ^(5/4)/N^(3/2+2/9) + 8ℓ^(−7/4)/√N].

Thus even with order-M quadrupoles the error is Ω(N^(23/18) ε/M)
if both low parts share this reflection symmetry, or even if
ρ = O(N^(−2/9)). Use ℓ = ceil(N^(4/9)). For example one may use
orthogonal spin axes and add fixed fractions of the budget in
i(E²+F²) and E²−F² respectively, normalizing each summand.
These probes have γ bounded away from zero.

Conversely an O(N^(7/6) ε/M) guarantee under the band assumption
requires ρ = Ω(N^(−1/21)) for **every** such plane. Indeed take
ℓ = ceil(A N^(8/21)) as above. The even and first tail terms
are o(N^(−7/6)), the last term can be made sufficiently small,
and ℓ/N^(3/2) has order N^(−47/42). This gives a necessary
orientation condition only. No conclusion follows here for
arbitrary probes filling the gap between the bands.

**Symbol convention and normalization.** Set (X₁,X₂,X₃) equal to
the three Hermitian spin generators divided by N/2, so X₃ = 2Z/N.
For a real homogeneous harmonic polynomial p of degree d ≤ D
use i times its completely symmetrized evaluation at X. Rotation
conjugation intertwines this evaluation with rotation of symbols
by multilinearity. Hence the double-commutator Casimir acts by
d(d+1), since the angular Laplacian on homogeneous harmonics has
that eigenvalue with positive sign. Positive degrees are traceless.
Reflection here labels symbols and requires no unitary implementing
an improper rotation.

Choose a fixed real orthonormal harmonic basis for uniform sphere
probability, diagonalizing reflection. Its matrix Gram divided by N
tends to the identity. Indeed normalized traces of (a·X)^k are
midpoint sums for the kth moment of the uniform law on
[−|a|,|a|] by rotating to Z. This is precisely the corresponding
sphere moment. Comparing polynomial coefficients gives all
symmetrized moments (fixed degree, hence finite interpolation).
Products can be reordered at operator cost O_D(1/N) since
‖Xⱼ‖op ≤ 1 and [X₁,X₂] = (2i/N)X₃ cyclically. This proves Gram
convergence also for products of two basis evaluations. In
particular for large N the evaluations span each degree by its
dimension 2d+1. The coefficient sums in absolute value are
O_D(M/√N) overall and O_D(ρM/√N) on the odd part, applying the
Gram bound separately. These bounds persist under L⁻¹ by the
degree eigenvalues.

**Commutators.** For the same unit hard state v the ladder action
gives ‖[X₁,v]‖, ‖[X₂,v]‖ ≤ 2√ℓ/N and ‖[X₃,v]‖ = 2ℓ/N.
The product rule gives O_D(ℓ/N) for any fixed basis evaluation.
In even symbols move X₃ factors together, replacing pairs by

    X₃² = (1−N^(−2))I − X₁² − X₂².

The reordering error contributes only O_D(1/N) to the commutator
in Frobenius norm because ‖v‖ = 1. The remaining products give
O_D(√ℓ/N). Apply these estimates to both low terms in J using
L⁻¹v = v/(ℓ(ℓ+1)). For the tail apply the preceding telescoping
estimate and the operator bound unchanged. The same ±δv argument
proves the claim.

For degree two the even space has basis i(E²+F²), E²−F² and
i(Z²−tr(Z²)I/N). The checker verifies the response on the entire
span for its chosen ℓ at N = 3–9 via a trace bound on the squared
singular values. It checks the complementary odd pair separately.
These finite tests do not determine C_D.

### Removing the degree gap for reflection-even probes

For the baseline and two adaptive offsets, suppose both zero-path
offsets are even under one common plane reflection. **All degrees
are allowed.** Then worst-case error is Ω(N^(6/5) ε/M).
More generally put β = maxⱼ ‖L^(−1/2)tⱼ,odd‖/M for the odd
projections in any one plane. For ℓ = ceil(N^(2/5)) the error is

    Ω(ε / (M [N^(−6/5) + β N^(−1)])).

In particular attaining O(N^(7/6) ε/M) requires β = Ω(N^(−1/6))
in every plane. This extends the range of degrees at the price
of a weaker symmetric exponent than the preceding separated case.

**Reflection on bands.** Work in the orthonormal ladder basis,
numbered from zero. With R the order-reversing permutation put
τ(H) = R Hᵀ R. This linear isometry reverses products, fixes E,F
and negates Z, hence agrees with symbol reflection on symmetrized
products. This description works through degree N−1 since E^d
is a nonzero highest vector and rotations span each degree.
Double commutators show τ commutes with L.

Let H be an even stream and B = [E,H]. Then τ(B) = −B and

    ‖B‖ + ‖[Z,B]‖ + ‖[E,B]‖ ≤ C ‖LH‖.

Indeed E acts by commutator on degree d with norm at most
√(d(d+1)) by the ladder formula and Z has norm d there.
Write bₘ(j) = B_{j+m,j} on each valid diagonal and
u = j + (m−N+1)/2. Oddness says bₘ reverses sign under u ↦ −u.

For |m| ≤ √ℓ and |u| ≤ N/8 the forward differences satisfy

    Σ |bₘ(j+1)−bₘ(j)|² ≤ C ‖LH‖²/N²,

summing over these m,j for sufficiently large N. In fact with
aⱼ = √((j+1)(N−1−j)), the entry of [E,B] at (j+m+1,j) is
a_{j+m} bₘ(j) − aⱼ bₘ(j+1). In this strip all indices are
interior, aⱼ ≥ cN and |a_{j+m}−aⱼ| ≤ C|m| by differentiation.
Use the preceding norm bound, since [Z,B] weights each band by m.

**Localization.** For each r+s = ℓ−1 we claim

    ‖(2E/N)^r B (2E/N)^s‖ ≤ C ‖LH‖/√ℓ.

Bands |m| > √ℓ already satisfy this by [Z,B] and contraction.
For the rest, each surviving entry moves to (j+m+r,j−s) with
no collisions. Each of its ℓ−1 ladder factors in absolute value
is √(1−4q²/N²) with |q−u| ≤ 2ℓ by the step formula.
Thus the squared multiplier is ≤ C exp(−cℓ u²/N²), using
q² ≥ u²/2−4ℓ² and ℓ³ ≤ N². Outside the strip this is O(1/ℓ).
Inside, subtract the reflected entry and telescope across 2|u|
steps. Cauchy–Schwarz bounds |bₘ(j)|² by |u|/2 times the sum
of squared differences on that band in the strip, also when
the center lies between indices. The sum of
|u| exp(−cℓ u²/N²) on either integer or half-integer grids is
O(N²/ℓ) by grouping into shells of width N/√ℓ. Combining with
the difference estimate proves localization, including truncated
bands since lost entries contribute zero.

**Conclusion.** Telescope [E^ℓ,H] as before, using localization
on each of the ℓ summands. Dividing by ‖E^ℓ‖ gives a bound
C ℓ^(3/4) N^(−3/2) ‖LH‖ by the earlier product estimate.
Adjoints give the F version for physical H. Apply this to each
even inverse offset and use the previous unrestricted telescoping
bound on its odd counterpart. For the other half of J use
2M ‖v‖op / (ℓ(ℓ+1)) as before. The three orders after dividing
by M are N^(−6/5), β N^(−1) and N^(−6/5) respectively.
The same zero-answer-path argument finishes the proof.

The exact checker tests reflection, the difference identity and
the shifted entries on dense examples at N = 3–9 in rational
ladder coordinates (raising steps one). These are algebra checks,
not estimates of the asymptotic constants.

### A local test that does not assume reflection symmetry

Use the same zero-state path, now with arbitrary offsets. Rotate
to **any** frame. For each stream H = L⁻¹t, form B = [E,H] in
the orthonormal ladder basis. Let cₘ be the middle entry of its
mth diagonal, averaging the two middle entries for an even
length. Define

    D(K) = (√N/M) max over the two streams of (Σ_{|m|≤K} |cₘ|²)^(1/2).

If the worst error is at most C₀ N^(7/6) ε/M, then in every
frame, for constants A,c > 0 depending only on C₀ and all
sufficiently large N,

    D(A N^(2/21)) ≥ c N^(−1/21).

Only a few central entries of the **stream commutator** enter
this test. The condition is necessary. It gives no inverse.

**Proof.** For ℓ growing with N and ℓ³ ≤ N², the preceding
localization argument gives, for the same unit v,

    maxⱼ ‖J(tⱼ)v‖/M ≤ C [(ℓ^(3/4) + ℓ D(√ℓ))/N^(3/2)
                             + ℓ^(−7/4)/√N].

Indeed the bounds on B, its derivatives and the strip differences
did not use symmetry. In the strip subtract cₘ instead of using
oddness. Telescoping from the middle and Cauchy–Schwarz give

    |bₘ(j)−cₘ|² ≤ (1+|u|) Σ_strip |Δbₘ|²

where Δ is the forward difference on that band. The squared
Gaussian weights sum to O(N/√ℓ) on each band. Thus the localized
norm is at most C M (ℓ^(−1/2) + ℓ^(−1/4) D(√ℓ)). Telescoping
and normalizing as before gives the asserted estimate.

The central terms also satisfy, for 1 ≤ R ≤ √ℓ,

    D(√ℓ) ≤ D(R) + C/√R.

On a single strip telescope the squared moduli from any index
to a central one and average the starting index. This gives

    |cₘ|² ≤ C (‖bₘ‖₂²/N + ‖bₘ‖₂ ‖Δbₘ‖₂)

with strip norms, using Cauchy–Schwarz on consecutive sums
and differences. For R < |m| ≤ √ℓ the combined first norm is
at most CM/R by [Z,B] and the combined difference norm is at
most CM/N. Sum by Cauchy–Schwarz and rescale by N/M².

Since Q(v) = 0, opposite states of size ε/maxⱼ ‖J(tⱼ)v‖
are indistinguishable on this path (arbitrary size if the
denominator vanishes). Take ℓ = ceil(B₀ N^(8/21)) with B₀
large enough that the final term including its constant is
below N^(−7/6)/(3C₀). The ℓ^(3/4) term is smaller still
asymptotically. Hence D(√ℓ) is at least a constant times
N^(−1/21). Now R = A N^(2/21) with A sufficiently large
absorbs the central tail, proving the test.

**Counterexample to sufficiency of global odd strength.**
Let X₁,X₂,X₃ again be the normalized spin generators. Take
the following streams, each multiplied by a fixed small
positive constant times M/√N, and use their L images as offsets.

    i(X₁ + X₃³ − κ X₃),    iX₂,
    κ = 1/N² for even N and 4/N² for odd N.

These use degrees one and three. Their offset norms can be
kept below M/2 since the X operators are contractions and
L has norm at most 12 on those degrees. Optionally add to
each offset any terms of combined norm ≤ M/2 in degrees
≥ 4 that are even in the xy plane. In this frame D vanishes
identically. The even terms give antisymmetric bands as above.
For the cubic part without i, only m = 1 occurs, with entry

    −(2/N) aⱼ [(4/N²)(3u²+1/4) − κ],    u = j+1−N/2.

The closest u to zero has magnitude 0 or 1/2 respectively.
Thus the **individual** middle entries of this band vanish.
Taking ℓ = ceil(N^(2/5)) gives worst error Ω(N^(6/5) ε/M).
This conclusion persists if some of the spare budget instead
goes to arbitrary degrees ≥ c₁ N^(1/5) for fixed c₁ > 0.
For that part alone the earlier unrestricted telescoping
bound costs O(ℓ^(5/4) N^(−3/2−1/5)) after dividing by M.

Yet β from the preceding section is bounded **below by a
positive constant in every plane** for large N. To see this,
keep only degrees one and three, which reflection preserves.
By the normalized trace argument above, the two unscaled
stream symbols tend in the sphere Gram metric to x+z³ and y.
This convergence is uniform under reflection since the
coefficient space is fixed dimensional and the orthogonal
group compact. Equivalently one can apply the moment argument
directly to the squared differences with reflected polynomials.
A plane reflection fixing both limiting functions must fix
their degree-three part z³−3z/5. Its unique maximum on the
unit sphere is at the north pole (check the stationary values
at z = ±1/√5), so it fixes z, hence x and y as well, which
is impossible. Compactness gives a uniform positive minimum
of the larger odd norm. Passing from streams to
L^(−1/2)t = L^(1/2)H can only increase those odd norms.
Higher degrees cannot cancel them. This gives a nonsymmetric
family that passes the global odd-strength requirement but
still fails to attain the unrestricted rate.

At sizes 4–9 the checker verifies the cubic band formula,
the midpoint cancellation and a nonvanishing linear control,
and splits the cubic into its exact spin and degree-three
parts. These finite identities complement the uniform proof.

### Reproducing the exact checks

Run `python3 -B checks/verify_sphere_observation.py`. In rational
ladder coordinates the checker restricts the second response to
the first kernel and verifies full combined rank at N = 3,…,9.
It checks the right sides by direct field differences and solves
explicitly at sizes three and four. The checker also verifies
both Gram formulas and the exact one-dimensional nullspace of
three times the response Gram matrix minus sixteen times the
input Gram matrix on the first kernel at sizes 3–9. At these
sizes it checks the balanced norm budget and the weighted Gram
inequality directly using inverse Laplacian solves. At sizes 3–6 it also computes the
all-degree averages in the trace metric and checks the spin case
against the Casimir sum. These small tests are separate from the
N ≥ 8 estimates. An additional numerical check uses first
differences of the centred diagonal stream at eight sizes
from 8 to 512. The lower bound follows from the inequalities above. These are exact finite checks
of the written proof.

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

## Two derivatives are enough and necessary for every N ≥ 4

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

### Linear recovery using conservation at sizes 5 through 34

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
For each N from 5 through 34 the checker certifies rank N²−1
at the same rational ladder witness formula given below. It works
modulo the prime 1009 and explicitly checks L on every inverse
basis column. The only denominators before inversion are powers
of two. Invertibility modulo 1009 makes the inverse entries valid
reductions too. All matrix products use signed 64-bit integers
with reduction between operations. The largest dense product
length is at most 1156 with reduced factors at most 1008 in
absolute value, and the seed cube is below 10000³. The checker
also verifies the right hand sides against the original state.
A nonzero maximal minor after reduction is nonzero over the
rationals. As the rows depend polynomially on W, this proves
generic uniqueness among all states at each listed size.

At size four this particular system cannot be injective.
For spin-free Y the degree-three output of J(Y) has rank at most
three as above, and degree two has dimension five. Thus even
adding all four scalar rows gives rank at most twelve. This
explains the separate size-four construction. For N > 34 the
linear test remains sufficient whenever it passes. The argument
does not assume it generically passes there.

### Uniform two-derivative recovery

Here is a characteristic-zero argument for N ≥ 9. The finite
certificates already cover the smaller cases. Work over C and let V
be the spin complement in the traceless matrices. By the
[fixed-spin result](SPHERE_INVERSION.md#holding-all-three-angular-momenta-fixed),
Q restricted to V is dominant onto V. Thus for generic Y in V,
Y and Q(Y) are independent. Indeed proportionality and
⟨Y,Q(Y)⟩ = 0 would force Q(Y) = 0 when ⟨Y,Y⟩ ≠ 0.

**Line lemma.** For generic Y in V the equations

    J(Y)D = 0,     ⟨Y,D⟩ = ⟨RY,D⟩ = 0

cut out a line, and its nonzero generators satisfy dim ker J(D) = 3.
We prove this below. Both properties are open rank tests since
J always misses spin and one can choose D rationally by a maximal minor.

**Why this suffices.** Take such a Y. The acceleration equation
and the two undifferentiated conservation laws leave an affine
line X + tD through any true state X. A second solution would give

    J(D)X = −t Q(D),    t ≠ 0.

Put K = ker J(D). If Q(D) = 0, this forces X into K. In the
three-dimensional K the condition Q(X) = Y cuts out a set of
dimension at most two since zero fails it.

Otherwise J(D)D = 2Q(D) puts X in the direct sum K + C D.
Write X = H + sD. Then

    Q(H) + s² Q(D) = Y.

Modulo C Q(D) this imposes a proper polynomial condition on H in K.
Otherwise H = 0 would give Y proportional to Q(D), and H = Y
(allowed by J(D)Y = J(Y)D = 0) would give Q(Y) proportional to
Q(D) too. There are at most two values of s for each H. Again
the bad states over Y have dimension at most two.

By the fibre dimension bound the constructible set of competing
states over this open set has dimension at most dim V + 2,
strictly below the state dimension dim V + 3. Here one can project
the polynomial incidence of two distinct states with equal data
onto the first state. Exceptional velocities also pull back to a
proper closed subset by dominance. This proves generic uniqueness
even against exceptional competitors. The real form is Zariski
dense. To recover the state, solve on the line and check all entries
of Q(X) = Y. This does not require the extra acceleration pairing
to complete the linear system.

**Proof of the line lemma.** Use the
[path coordinates](SPHERE_INVERSION.md#a-path-of-vectors) with
r = N−1, h = r−1, dⱼ = (j+1)(r−j). Choose generic triples
vⱼ = (aⱼ,bⱼ,cⱼ) with Σ dⱼ vⱼ = 0. Let RY have triples
(aⱼ,t bⱼ,t cⱼ) and no higher bands. In the scaled derivative of
[the band argument](SPHERE_INVERSION.md#restoring-the-other-bands)
the limiting high block is invertible by the fixed-spin proof.
The limiting kernel in stream coordinates RD has zero high
bands and unscaled triples

    wⱼ = α (−1)ʲ vⱼ + β [j=0] v₁ + γ [j=h] vₕ₋₁,

where brackets denote indicators. The two scalar rows at t = 0,
writing u for the first components of w, become

    Σ dⱼ aⱼ uⱼ = Σ dⱼ (Ba)ⱼ uⱼ = 0.

This follows by summing the diagonal Laplacian by parts, using
D = L(RD) and the difference operator B of the path coordinates.

We show generically that these equations solve uniquely for β,γ
at α = 1 and that the diagonal with differences u has invertible
high blocks. These are rational nonvanishing tests in a alone.
It suffices to approach u = 1 (the spin diagonal with invertible
high blocks) with nonsingular endpoint system. The determinant
for the unknown endpoints u₀,uₕ is nonzero precisely when

    a₀ aₕ₋₁ − aₕ a₁ ≠ 0.

Take all interior aⱼ = (−1)ʲ, so the interior uⱼ are one.
For odd r the interior weighted sum is (r+1)/2 − 2r by pairing
terms. Choose unequal endpoints making the total zero. The
determinant test holds, and u = 1 solves both rows since
Σ dⱼ (Ba)ⱼ = 2 Σ dⱼ aⱼ.

For even r start with the fully alternating vector. It has zero
weighted sum but the endpoint determinant vanishes. Perturb by
ε times a vector p supported at 2,3,h with

    d₂ p₂ = d₃ − d₀,    d₃ p₃ = −(d₂ − d₀),
    dₕ pₕ = d₂ − d₃.

The determinant now has a simple zero at ε = 0 since d₂ ≠ d₃
and r ≥ 8. Subtract the constant solution one from u in both
rows (one always satisfies the pairings). The interior deviations
are ε (−1)ʲ pⱼ. At ε = 0 we have (Ba)ⱼ = (4dⱼ−2)aⱼ.
Subtract (4d₀−2) times the first row from the second. Its
endpoint coefficients are O(ε) and its interior contribution
is O(ε²) since Σ over j = 2,3 of dⱼ(dⱼ−d₀)pⱼ vanishes.
Cramer's rule gives both endpoint deviations O(ε), as required.
In both constructions a₁ and aₕ₋₁ are nonzero, so solving for
the endpoints is equivalent to solving for β,γ.

Intersect these nonempty open conditions with the generic conditions
on v above. Consecutive triples of w are bases since alternation
and adding a neighbour at either endpoint preserve independence.
The limiting stacked kernel is now one-dimensional. Normalize
by a coordinate nonzero on its generator. In scaled variables the
generator continues analytically to small t by an invertible minor
(the rank cannot increase). Its high bands are O(t²) because the
low-to-high block is O(t²) and the high block remains invertible.

Finally apply the same derivative scaling at RD. Its limiting
low block is the path derivative at w. The O(t²) high bands cannot
change that block since a high offset cannot reach the diagonal
against a low input, and the first outputs divide by only t.
Against high inputs they give bounded terms even after division
by t². The low-to-high block still vanishes in the limit and the
limiting high block is invertible by construction of u. Hence
J(D) has maximal rank for small nonzero t, proving the lemma.

The conservation checker also tests this lemma at the rational
witness velocities for N = 5–12, 33 and 34. It omits one output
in each spin band, normalizes the line by a coordinate, rechecks
all rows and computes the rank at D independently of acceleration.
These finite checks are separate from the uniform proof.

### Constructive inverse using only Y and A

Run `python3 -B checks/recover_sphere.py` with SymPy. The function
`recover(y, acc)` takes two exact matrices in the rational ladder
basis described below. Use Gaussian rational entries and exact
arithmetic. The return value solves the complexified problem.
For physical data the unique solution is the original physical state.
For arbitrary complex input check the real form separately.

The size-four system or the two conservation rows together with
J(Y) give a particular solution X and a kernel generator D. Set

    B = J(X)D,    C = Q(D),    F = Y − Q(X).

If C vanishes solve B t = F. Otherwise solve the two-column
linear system B t + C u = F, then require u = t². Return X + tD
only after checking both forward equations. In particular no
quadratic root choice is needed. On a fixed pivot chart this gives
a rational inverse with nonvanishing denominators, hence a locally
analytic inverse on the image. It gives no uniform conditioning bound.

To justify the rank tests, changing X along the line only adds a
multiple of C to B. At size four the slope is generically nonzero
and C vanishes. For sizes five through eight the rank-nine test
below gives independence of B and C for every nonzero kernel
direction (the linear and symmetric-square coordinate vectors
occupy disjoint blocks), and the linear conservation certificates
give the line. For larger sizes the dimension argument above already
excludes B in the span of C generically, including B = 0 when C = 0.
Thus the solver applies on a dense open set for each N ≥ 4.
A rank failure is inconclusive. Inconsistency of a necessary system
or a failed square check with unique lifted coordinates excludes
a solution on the line.

The tests construct skew-adjoint streams for the diagonal metric
G with G₀ = 1 and Gⱼ = j(N−j)Gⱼ₋₁. They compute W = LP and
Y = [P,W] directly. To generate acceleration independently of the
solver's matrix inverse, start with residual Y and accumulate its
successive values divided by ℓ(ℓ+1), subtracting L of each term
from the residual. Each step kills that eigenspace and preserves
earlier zeros, so the sum is RY. The checks recover W and −W from
(Y,A) and (Y,−A) respectively at sizes 4–6. They also require
rejection of the singular zero pair and of (Y,2A) at these witnesses.

### A global error certificate for bounded observation noise

Run `python3 -B checks/sphere_error_bound.py` with SymPy.
For N ≥ 5, `certify(y, acc, dy, da)` accepts traceless Gaussian
rational measurements and nonnegative rational absolute error limits
on velocity and acceleration. It returns an estimate and a radius
containing **every** compatible state, or None if inconclusive.
The test requires neither an a priori state bound nor a local choice
of inverse. It cannot establish that the noise box contains valid
data. The estimate itself need not be physical.

Use the rational ladder coordinates above. Drop the last diagonal
entry and set |z|₁ = |Re z| + |Im z|. Use the maximum of |·|₁ over
retained entries for both errors and radius. This scalar size is
submultiplicative. To convert radius r to a Frobenius bound in the
orthonormal basis, multiply by

    sqrt(Σ over i,j of Gᵢ/Gⱼ − 1 + (N−1)²).

Indeed the physical matrix is G^(1/2) X G^(−1/2) and the omitted
diagonal error has size at most (N−1)r. Conversely an orthonormal
Frobenius input bound ε implies a coordinate limit
ε sqrt(2 max Gᵢ / min Gᵢ). Round input limits upward.

**Proof.** Use the three scalar rows of the conservation system.
Omit the acceleration entries (0,0), (0,1), (1,0) with zero-based
indices to obtain a square measured system M x = b. For exact data
these entries are redundant by pairing with Z and the two ladder
operators. With noise we simply discard those equations.

Let u,a be the measured coordinate columns, R the matrix of L⁻¹,
T the symmetric Gram matrix of tr(XZ) in the traceless basis,
and δ,η the two input limits. Write s(B) for the sum of all scalar
sizes of B. Construct nonnegative columns d,e bounding the row sums
of the matrix perturbation and the coordinate sizes of the right
hand side perturbation, respectively.

* For a retained acceleration row i use dᵢ = δ Σⱼₖ |J(Hⱼ)ᵢₖ|₁
  with coordinate basis Hⱼ, and eᵢ = η. This uses linearity in Y.
* For the last three rows take d entries δ s(T), δ s(RᵀT), η s(T).
  The corresponding e entries are 0, 0, 2δ s(Tu) + δ² s(T)
  by expanding the change in −uᵀTu.

For invertible M put B = |M⁻¹|₁ entrywise, x = M⁻¹ b and
q = max(Bd). For any compatible true state w, subtract the measured
equation from the true equation and multiply by M⁻¹. Then

    ‖w−x‖ ≤ max(Be) + q ‖w‖.

Thus if q < 1 the reported radius is
(max(Be) + q ‖x‖)/(1−q). Singular M or q ≥ 1 gives no certificate.
The proof works at any size where the test passes. It gives no
uniform robustness near steady states. Indeed W and −W scaled by t
have identical velocities and acceleration separation O(t³) despite
state separation of order t, precluding a uniform inverse Lipschitz
constant even on generic states approaching zero.

**Checks.** At N = 5,6 the script generates physical states and
tests velocity noise alone, acceleration noise alone and both
together. It verifies both norms by exact inequalities before
printing rounded coordinate errors and bounds. Zero noise gives
the exact state. Zero measurements and boxes reaching the zero
pair give no certificate at the tested examples.

### Can a physical state fit the measurements?

In the same script call `physical_box(y, acc, dy, da)` with the
preceding conventions. It returns a status and, only on success,
a physical witness. The box includes its boundary. These sufficient
tests can leave the question open.

* **feasible**. From the enclosure centre X form
  U = (X − G⁻¹ X* G)/2, where * means conjugate transpose.
  This traceless matrix is skew-adjoint for G. Check Q(U) and
  J(Q(U))U directly against both measurement limits, including
  the acceleration entries discarded during reconstruction.
  Projection alone gives no guarantee. A witness proves existence
  without asserting uniqueness.
* **excluded by reality**. A physical diagonal is imaginary, so
  the absolute real part of each centre diagonal must be at most r
  (at most (N−1)r for the omitted entry). Also for i ≠ j,

      |Gᵢ Xᵢⱼ + Gⱼ conjugate(Xⱼᵢ)|₁ ≤ (Gᵢ + Gⱼ) r.

  This follows by subtracting the same expression for a compatible
  physical state, where it vanishes. A strict violation rules out
  every physical state in the box.
* **excluded by velocity**. For every retained velocity coordinate i
  a compatible state X + H with ‖H‖ ≤ r would require

      |Q(X)ᵢ − uᵢ|₁ ≤ δ + r Σⱼ |J(X)ᵢⱼ|₁ + (r²/2) Σⱼₖ |J(Hⱼ)ᵢₖ|₁.

  Expand Q(X + H) = Q(X) + J(X)H + J(H)H/2 in the coordinate
  basis Hⱼ and apply the triangle inequality. A strict violation
  rules out even complexified states.
* **unknown**. The enclosure was unavailable or none of these
  tests resolved the question. For instance the zero pair has a
  physical solution but the measured system is singular.

The size-five tests start with a physical state W and data (Y,A).
A perturbation of the omitted acceleration entries (0,1) and (1,0)
preserves tr(AW) and leaves W as the centre. The test recovers W
as a witness with its acceleration error exactly on the boundary.
For (Y,2A), both measurements remain skew-adjoint and spin-free
but the velocity inequality fails. For (−Y,−iA), iW is an exact
complex solution by homogeneity, yet the reality inequality fails.
Both exclusions allow positive errors of 10⁻¹² on each measurement
in the stated coordinate norm. These examples are exact finite
checks of the general inequalities.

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
coefficients at u = 1 and N = 2 through 16. This proves the identities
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

## Indistinguishable nonsteady histories

For every N ≥ 3 there are moving physical solutions with the same
entire velocity history and the same angular momenta. For N ≥ 5 even fixing energy and spectrum allows a continuous
family, as proved below. Within the narrower diagonal construction
for N ≥ 6 one history has **at least 2^⌊(N−2)/4⌋ distinct initial states even
with energy and the entire spectrum fixed**. Thus every trace power,
including enstrophy, agrees as well. This concerns exceptional data.
It does not contradict generic recovery or assert identical histories
of the states themselves.

**A rotating corner.** Use the orthonormal magnetic basis in
increasing order. Put r = N−1, λ = rN, R = L⁻¹ and let D be a
traceless real diagonal. For nonzero real c set

    U = i c |r⟩⟨0|,     V = −U*,
    W(t) = iD + exp(iωt) U + exp(−iωt) V,
    ω = (RD)ᵣ − (RD)₀ − (Dᵣ − D₀)/λ.

Subscripts on diagonals denote entries. The two corner units have
weights ±r and thus degree r, so R acts on both by 1/λ. Their
combined self-interaction vanishes. The diagonal terms commute,
and the cross terms in [RW,W] are precisely the derivatives of the
two exponentials times their coefficients. Thus W solves the
equation. With c fixed and ω nonzero fixed, every such D gives
the same nonconstant W′. Only the diagonal contributes to spin,
through tr(ZD) with Z = S₃, since r ≥ 2.

**Dimensions within the diagonal family.** Put dⱼ = (j+1)(r−j)
and Fⱼ = Σₖ₌₀ʲ Dₖ. By the [diagonal ladder formula](SPHERE_INVERSION.md#a-path-of-vectors),

    (RD)ⱼ₊₁ − (RD)ⱼ = −Fⱼ/dⱼ,
    ω = −Σⱼ₌₀ʳ⁻¹ Fⱼ/dⱼ − (Dᵣ − D₀)/λ.

As a linear functional on diagonals, ω has successive coefficient
differences 1/dⱼ with 1/λ subtracted at each end. The end values
are 1/N. The spin functional has constant differences one.
Thus fixing ω leaves dimension N−2. Fixing compatible spin as well
leaves that same dimension for N = 3,4, but dimension N−3 thereafter
because 1/(2(N−2)) differs from 1/N. Differences ignore precisely
the trace functional. These dimensions describe the displayed
family only.

**Keeping the invariants.** Start with the diagonal B having
endpoints −1,+1 and zeros elsewhere. Its frequency is
Σ 1/dⱼ − 2/λ > 0 by the two end terms alone. For each
k = 0,…,⌊(N−2)/4⌋−1 insert the pair (aₖ,−aₖ) at positions
2k+1,2k+2 and copy it by reflection j ↦ r−j. Take aₖ = ±(k+1)
independently. The pairs are disjoint and avoid the endpoints.
The addition C is even under reflection, so it contributes neither
spin nor frequency (R preserves reflection on diagonals).
The isolated corner block stays unchanged and the remaining diagonal
multiset is independent of the choices. This proves isospectrality.

For energy use −tr(W RW) up to normalization. The corner contribution
is fixed and orthogonal to diagonals. The B,C cross term vanishes by
reflection. Summation by parts using the preceding differences gives

    tr(C RC) = Σⱼ₌₀ʳ⁻¹ (Σₖ₌₀ʲ Cₖ)² / dⱼ.

Each adjacent pair has zero sum, so its only nonzero prefix occurs
at its first position. The sign choices therefore disappear upon
squaring. This proves the count. Arbitrary permutations between
pairs need not preserve this weighted sum.

**Reproduction.** Run `python3 -B checks/verify_sphere_history.py`
with SymPy. It uses the rational ladder similarity, taking c = r!
so the two coefficients become i times the r-th powers of the
raising and lowering matrices. At sizes 3–18 it computes the two
functional ranks, checks the differential equation coefficient by
coefficient and compares spin, energy and characteristic polynomial
over all sign choices. The proof for all sizes uses no sampling.

### Continuous ambiguity at fixed spectrum, spin and energy

For each integer d ≥ 1 and N ≥ 2^(d+1)+1 there is a **d-dimensional
torus** of spherical initial states with the same nonconstant velocity
history, spectrum, spin and energy. Thus the ambiguity can have at
least floor(log₂((N−1)/2)) continuous parameters. The torus describes
the parameters of exceptional spherical states. This is a lower bound.

**Choosing the diagonal.** Keep r, λ, U, V as above. Set b = 2^d.
Take a real diagonal P odd under reflection, supported on the first
and last b positions, such that H = P − LP/λ satisfies

    Hⱼ = (−1)^(j+1)    for 0 ≤ j < b.

Indeed the first b equations use just the first b entries of P
because L is tridiagonal on diagonals and there is a gap before
the reflected support. The corresponding principal block of
I − L/λ is positive definite. The whole operator is positive
semidefinite by the degree decomposition, and a null vector
supported on the first b positions would be an eigenvector of
L at λ. Its equation in the first omitted row forces the preceding
entry to vanish and the nonzero adjacent ladder coefficients
propagate this back to zero. Thus solve the principal block and
extend by odd reflection. H is odd as well.

**Hidden modes.** Write E,F for raising and lowering. For each
k = 2^m − 1 with m = 1,…,d put

    Bₖ = i (ad F)^k E^r.

These are nonzero degree-r matrices by lowering the highest weight.
Their only entries are at (r−k+j,j) for j = 0,…,k, all nonzero
by the binomial expansion of the iterated commutator. At each entry
H has equal row and column values since k is odd. Thus [H,Bₖ] = 0.
With independent unit complex phases ζₖ define

    C = Σₖ (ζₖ Bₖ − conjugate(ζₖ) Bₖ*),
    M(t) = exp(2it) U + exp(−2it) V,
    W(t) = i LP + C + M(t).

The inverse Laplacian gives i P + (C+M)/λ. Consequently the field is
[i H,C+M] = M′ since Hᵣ − H₀ = 2. The distinct offsets of the
Bₖ recover their phases from W(0), yet every velocity is identical.
Spin agrees because the whole varying part has degree r > 1.

**Simultaneous conjugation.** Assign unitary diagonal entries aⱼ to
the first b positions and their reciprocals to the reflected positions.
Use one elsewhere. Set a₀ = 1 to fix the moving corner. At step m
let h = 2^(m−1), so k = 2h−1. For 0 ≤ j < h set

    aₖ₋ⱼ = 1/(ζₖ aⱼ).

The indices k−j cover exactly the fresh interval h,…,2h−1.
No earlier constraint changes. By symmetry aⱼ aₖ₋ⱼ = 1/ζₖ holds
for the whole range 0 ≤ j ≤ k. Thus the row to column ratio at
(r−k+j,j) is ζₖ for every supporting entry. Conjugation therefore takes
both W and RW at phases one to the specified pair at every time.
This proves equality of spectrum and energy.

These families persist modulo physical rotations at fixed time
origin. Any such rotation identifying two histories must preserve
M′(t) for all t, hence U and V separately by their distinct temporal
frequencies. It then fixes the highest weight line (the range of U).
A unit highest weight vector has nonzero spin expectation along the
vertical axis, so the rotation fixes that axis. A vertical rotation
fixing U has angle a multiple of 2π/r. Only finitely many phase
choices can therefore be identified this way.

### Sharp phase count for diagonal conjugation

Keep two disjoint end blocks of width b as above, with N ≥ 2b+1.
Among **all subsets of odd modes** k in [1,b−1], the largest
dimension of the phase family obtained by diagonal conjugation
fixing the moving corner is exactly floor(log₂ b). Here arbitrary
unitary diagonal entries are allowed, including choices without
reflection symmetry. This upper bound concerns just the stated
mechanism. It imposes no bound on other isospectral constructions.

**Exact reduction.** Write aⱼ and cⱼ for the diagonal entries at j
and r−j. The required conditions for a set S of modes are

    c₀ = a₀,      cₖ₋ⱼ = ζₖ aⱼ     (k in S, 0 ≤ j ≤ k).

All the supporting entries of each mode are nonzero. Different
modes occupy disjoint offsets. Thus the conditions are necessary
as well as sufficient. Normalize a₀ = c₀ = 1 by a common scalar.
Let D(S) be the dimension of the attainable phase vectors. An empty
set gives zero, and a singleton gives one. In the latter case the
endpoint equations are consistent for any chosen phase and one
can fill the remaining pairs independently.

For at least two modes let k > m be the two largest and remove k
to obtain T. There are two cases.

* If k > 2m then D(S) = D(T)+1. No pair of indices summing to k
  lies entirely in [0,m]. Hence for any ζₖ extend a solution on
  [0,m] by filling the missing member of each pair (aⱼ,cₖ₋ⱼ),
  choosing one freely when both are missing. Each variable occurs
  in exactly one such pair.
* If k < 2m put s = k−m and t = m−s. Then
  D(S) = D(T ∪ {t}). The new index t is positive and odd.
  The k equations whose two indices are already present are
  exactly those with j = s+i for 0 ≤ i ≤ t. Using the m equations,
  they read

      ζₖ aₛ₊ᵢ = cₘ₋ᵢ = ζₘ aᵢ,
      cₜ₋ᵢ = ζₘ aₛ₊ᵢ = (ζₘ²/ζₖ) aᵢ.

  These identities are reversible. Thus the overlap is equivalent
  to the t equations with ζₜ = ζₘ²/ζₖ. If t was already present,
  this fixes ζₖ. Otherwise the phase change is invertible by
  ζₖ = ζₘ²/ζₜ. All remaining pairs extend freely as before.
  This proves equality of dimensions even when other modes add
  constraints.

Equality k = 2m is impossible for odd k. For example (1,3,5)
reduces to (1,3) with ζ₁ ζ₅ = ζ₃², whereas (1,3,7) allows all
three phases. The reduction works directly on unit phases, without
choosing logarithms.

**Optimality.** Induct on the largest mode k. Each overlap step
decreases k and preserves dimension. A free step adds one but
k+1 ≥ 2(m+1). Thus D(S) ≤ floor(log₂(k+1)), including the
singleton base case. Choosing the earlier modes 2^j−1 for
j = 1,…,floor(log₂ b) attains the bound.

The history checker independently computes phase dimensions by
linearizing the diagonal equations in angles. The dimension of
possible phase increments equals the number of modes minus the
increase in rank on appending phase columns to the diagonal system.
This measures the dimension of the image of the compact solution
group under projection onto phases. Exact ranks agree with the
reduction for all 255 nonempty subsets of the odd modes through
15. At sizes 5–18, 33 and 65 the checker also uses independent
Laurent variables for the constructed phases and exp(2it) to
check the field identity, both conjugations, spin and energy.

### Spectrum alone at aligned phases

Fix the preceding P, a positive corner amplitude c, and a subset S
of the odd modes below b. Give each selected Bₖ a fixed positive
amplitude and allow its unit phase to vary. Compare at time zero
with the **aligned** state (all phases one). Within this family the
following are equivalent.

1. The spectrum equals the aligned spectrum, with multiplicities.
2. The even trace moments of X = −iW(0) through order 2b equal
   the aligned moments.
3. The phase vector satisfies the diagonal conjugation equations
   above for some unit entries aⱼ,cⱼ.

Thus allowing arbitrary isospectral changes of basis between these
states gives exactly the same phase set as diagonal conjugation.
The sharp dimension bound applies to this spectral fibre. We hold
the amplitudes, diagonal and mode support fixed throughout. The
argument does not classify fibres at arbitrary reference phases.

**Proof.** Work in the orthonormal basis. Regard each nonzero
off-diagonal pair of the Hermitian matrix X as an undirected edge.
Edges run from a left vertex j to a right vertex indexed by k−j
(actual index r−k+j), with one extra edge joining the two endpoints
for the moving corner. The sign of the aligned forward entry is
(−1)^j from the j right multiplications in the commutator expansion.
All ladder factors are positive. Conjugating by (−1)^j on the left
and one elsewhere therefore makes every aligned edge positive.
The variable matrix differs only by the indicated phase factors,
inverted on reverse traversal. Diagonal entries may have either sign.

If all simple cycles have phase product one, assign a unit number
to each vertex by multiplying phases along a path from a root in
each component. Cancelling backtracks and splitting repeated vertices
shows path independence. The endpoint ratio on each edge gives
its phase, including one on the corner. This proves condition 3.
Conversely those ratios telescope around cycles.

Otherwise let ℓ be the shortest length of a simple cycle with
nontrivial product. The graph is bipartite on at most 2b active
vertices, so ℓ is even and at most 2b. Expand tr(X^ℓ) in closed
walks. Any walk with a diagonal step, a backtrack or an intermediate
repetition splits into shorter closed walks or reduces to one after
deleting a step. Its phase product is one by minimality, so its
contribution is unchanged even with signed diagonal entries.
Only simple cycles of length ℓ can change the sum. Pairing opposite
orientations, each starting vertex gives an aligned minus actual
difference

    2 (product of edge magnitudes) (1 − Re(product of phases)).

Every such difference is nonnegative and at least one is strictly
positive. This contradicts condition 2. Finally 3 implies 1 by
unitary conjugation and 1 implies 2 by the trace formula.

### Sharp order for a single even trace

Under exactly the aligned-reference assumptions above, condition 2
may be replaced by equality of **one unshifted moment**, tr(X^p)
at the sharp worst-case order

    p = 2 floor(b/2) − 2    for b ≥ 6.

Every larger even order also works. There are examples in which
all ordinary power traces of lower order together fail. For b ≤ 5
all phases give the aligned spectrum within this construction.

**Upper bound.** Every odd-mode edge joins opposite index parities
in the left and right indexing. Without the corner there are two
separate groups, left even with right odd and left odd with right
even. Each contains b vertices. The corner is the sole edge between
the groups and belongs to no simple cycle.

Put h = floor(b/2). In each group index vertices by half their
original label rounded down. Thus in the first group left i and
right j represent labels 2i and 2j+1. The other group reverses
these parities. An edge of mode k has i+j = (k−1)/2 ≤ h−1.
Any vertex of index ≥ h is isolated after removing the corner,
and index h−1 has at most one neighbour. Thus cycles use only
indices 0,…,h−2 on each side. They have length at most 2h−2
and none exist when h ≤ 2.

To control signed diagonal entries, write X = D + A with D diagonal
and A off-diagonal after the sign adjustment above. Group the trace
expansion by the number s of off-diagonal steps. For s > 0 mark
one of those steps and use cyclicity to place it first. There are
s marks per word and p possible positions for the mark, so this
part of the trace equals

    (p/s) Σ tr(A D^j₁ A D^j₂ ⋯ A D^jₛ),

summed over all nonnegative j with sum p−s. For a fixed closed
off-diagonal walk of length s the diagonal factor after summing
is the complete homogeneous polynomial of degree p−s in the s
visited diagonal values, with repetitions. Only even s contribute
by bipartiteness. For real x₁,…,xₛ and even h this polynomial is

    E[(Σ xᵢ Tᵢ)^h] / h! ≥ 0,

where the Tᵢ are independent mean-one exponential variables. Expand
by the multinomial formula and use E[Tᵢ^j] = j!. At h = 0 the
factor is one. Thus reversing walks gives a nonnegative aligned
trace deficit term by term after grouping. The s = 0 term is fixed.

If any simple cycle has nontrivial phase, pad it to length p with
immediate edge reversals. This keeps the phase and gives a strict
deficit in the s = p group. Equality therefore forces all cycles
to be balanced, proving the one-moment criterion.

**Sharpness.** For h ≥ 3 choose modes 1, 2h−3, 2h−1. Vary
only the first phase q. In the reduced indexing the edge sums are
0, h−2 and h−1. Each group has exactly one edge of sum zero,
joining the two vertices indexed zero. The other two sums form a
path through all indices in 0,…,h−1. Starting at right h−1,
visit left 0, right h−2, left 1, right h−3 and so on, ending
at right 0 and then left h−1. Consecutive sums alternate between
h−1 and h−2. This exhausts all h + (h−1) edges of those sums.

The sum-zero edge closes a cycle of length 2h−2, omitting just
the two leaves of the path. This is the only simple cycle in the
group and its product is q or its inverse. For q ≠ 1 the shortest
unbalanced cycle therefore has length 2h−2. The preceding walk
argument gives equality of every lower moment and a strict deficit
at this order. The example works for both b = 2h and b = 2h+1,
with N ≥ 2b+1.

**A second family.** For m ≥ 2 take b = 4m−2, N ≥ 2b+1 and three modes

    a = 2m−3,    a+2 = 2m−1,    a+2m = 4m−3.

Vary only the last phase q. Around a simple cycle of length 2l
the sum of the l forward mode indices equals the sum of the l
backward ones, since each index is the sum of its two vertex
labels. Subtract a and divide by two, leaving labels 0,1,m.
Any imbalance in the number of m labels then requires l ≥ m.
Thus all traces of orders below 2m agree, including odd orders,
by decomposing walks into cycles, backtracks and diagonal steps.

A length-2m cycle starts at left 0. From each left 2j for
j = 0,…,m−2 use mode a to right a−2j and return by mode a+2
to left 2j+2. From left 2m−2 take the last mode to right 2m−1
and return by mode a+2 to left 0. All vertices before closing
are distinct. The phase is q, so for q ≠ 1 the aligned trace
deficit is strict at order 2m. The **first** distinguishing order
is therefore (b+2)/2 in these examples. This comparison concerns
ordinary power traces
and does not preclude other spectral statistics.

The history checker computes the first changed trace symbolically
for both width parities at h = 3,…,7 in the sharp examples and
for m = 2,…,5 at N = 13,21,29,37 in the second family. In each case it verifies all
lower moments are constant and the first change is a positive
rational multiple of q + 1/q − 2. It also compares the single
cutoff trace at q = 1 and −1 with both diagonal signs present.

### Arbitrary reference phases for three hidden modes

Keep the same moving corner, diagonal and positive amplitudes.
Choose three odd modes with reduced edge sums A < B < C, meaning
the mode indices are 2A+1, 2B+1, 2C+1. Write their unit phases
as α, β, γ. Define

    g = gcd(B−A, C−B),    p = (B−A)/g,    q = (C−B)/g,
    d = p+q,              χ = α^q γ^p / β^d.

There is no alignment assumption on either state.

* If B < g(d−1), every phase choice gives the same spectrum.
* Otherwise two choices have equal spectra exactly when their
  values of Re χ agree. For different real parts, the **first**
  distinguishing power trace has order 2d.

In the second case each spectral fibre consists of one diagonal
conjugacy class within the phase family when χ is real and two
otherwise. Here diagonal conjugations fix the corner. The two
classes are exchanged by complex conjugation of X = −iW(0).
This classification keeps the mode support and magnitudes fixed.

**Cycle lengths.** For a simple cycle in either parity group,
let n be the triple of forward counts minus backward counts for
the three labels. Then Σ nᵢ = 0 and A n₁ + B n₂ + C n₃ = 0
by summing the vertex indices on each traversal direction.
Coprimality gives n = t(q,−d,p) for an integer t. Its phase is
χ^t. Thus a cycle with t nonzero needs at least d left vertices.
All left indices in a cycle are congruent modulo g because a
two-edge step changes the index by a difference of labels.
They are at most B because each uses two distinct edge sums,
at least one at most B. Consequently B ≥ g(d−1) is necessary.

**Attainment.** At or above the threshold take left indices
xᵢ = g(ip mod d) for i = 0,…,d−1 in cyclic order. These are
distinct since p and d are coprime. Go from xᵢ to right index
B−xᵢ₊₁ and then to xᵢ₊₁. The right indices are distinct and
nonnegative, and all indices are at most B. The return label
is B. Forward labels are A on the q steps of size gp and C
on the p steps of size −gq. This gives a simple cycle of length
2d with product χ.

**Comparison.** Below the threshold all cycle products are one.
In general equal χ gives a diagonal conjugation by the path
argument applied to the ratios of phases. The exhibited cycle
makes equality of χ necessary for that conjugation above threshold.
Replacing all phases by their conjugates conjugates the Hermitian
matrix X entrywise and preserves its real spectrum. Two unit numbers
with equal real part coincide or are conjugates, proving sufficiency.

Every shorter closed walk decomposes into cycles with t = 0,
backtracks and diagonal steps, so contributes independently of
phases. At length 2d any phase-dependent walk must itself be a
simple cycle with t = ±1. Pairing orientations after the same sign
adjustment as before gives tr(X^(2d)) = K + L Re χ with L strictly
positive by the exhibited cycle and positive amplitudes. This proves
necessity and the first distinguishing order.

The history checker compares the threshold with exact diagonal
phase ranks for all 220 triples with C ≤ 11. At N = 17 it compares
characteristic polynomials and sixth moments for nonreal reference
phases at reduced sums (1,2,3), including equal, conjugate and
different-real-part invariants, and checks phase independence at
(0,1,3) on a pair of examples.

### One relation on larger supports

Keep the fixed data and arbitrary reference phases of the preceding
comparison, now with any number of odd modes. Suppose the diagonal
phase reduction has exactly one collision (a step where t is already
present). Track each current phase as a monomial in the original
phases ζ. At a fresh overlap replace ζₖ by ζₘ²/ζₖ as above. At
the collision record the exponent vector v of ζₜ ζₖ / ζₘ² in
original variables, using the current monomials. Write

    χ = ∏ ζⱼ^vⱼ,      H = Σ |vⱼ|.

Then diagonal conjugation from alignment is equivalent to χ = 1.
Indeed every other step is free or a reversible monomial change
of coordinates. Each fresh replacement has an integer monomial
inverse, and the collision equation has exponent one on the removed
coordinate. Thus v is primitive (its entries have gcd one).

For a directed cycle let n count uses of each mode from left to
right minus uses in reverse. Let L be the shortest cycle length
with n nonzero. **If L < 2H**, two phase vectors have equal spectra
exactly when their values of Re χ agree. The first distinguishing
trace order for different real parts is L. This is a sufficient
length test. No assertion that it always passes is needed.

**Proof.** The cycle monomial is one whenever χ = 1, by the
diagonal conjugation equations. Varying small angles orthogonal to
v forces n parallel to v, so n = jv for an integer j by primitivity.
Some n is nonzero since otherwise every phase choice would admit
diagonal conjugation. Each such cycle uses at least |j|H edges.
Consequently H ≤ L, and at length L < 2H only j = ±1 can
contribute phase dependence. Pairing reverse orientations as above
gives a constant plus a strictly positive multiple of Re χ, with
all lower moments constant. Conversely, equality of χ gives a
diagonal conjugation on taking phase ratios. Conjugating the
reference matrix accounts for the inverse value of χ as well.

**Computing L.** Give edges of mode k signed weight vₖ from left
to right and its negative in reverse. A cycle has weight j Σ vₖ²,
so the test is exact. Ignore the corner bridge. From each left root
build a breadth-first tree, recording distances and signed path
weights. For each edge whose weight disagrees with the difference
of the path weights, take the sum of the two distances plus one.
The minimum of these numbers is L. Each candidate describes a
nonzero closed walk containing a nonzero simple cycle. Conversely,
root at a left vertex of a shortest such cycle. At least one cycle
edge disagrees by telescoping. For any such edge the rest of the
cycle gives paths from the root to its endpoints of total length
L−1, so the candidate is at most L.

**Why length matters.** Modes (3,11,17,33) give v = (−2,2,1,−1)
and H = 6, yet L = 8. The history checker verifies this by the
tree test and checks the phase dimension independently by exact
rank. It finds H ≤ L < 2H for all 865 single-collision supports
among subsets of three through six odd modes at most 33. This
enumeration is finite evidence. For (1,3,11,17) the checker also
computes the symbolic trace change directly at N = 37, finding
the first change at degree six when varying the last phase.

### Finite spectral ambiguity without the length test

Keep the single collision, fixed diagonal, fixed positive amplitudes
and arbitrary reference phases. Drop L < 2H. Write J for the set of
positive |j| attained by cycles of length L with n = jv ≠ 0 and
put D = max J. Then **each spectrum has at most 2D diagonal
conjugacy classes** in this phase family, with D ≤ floor(L/H).
In particular the continuous dimension is always exactly |S|−1
for a spectrum attained in the family. The finite count concerns
classes, not individual states.

Indeed put x = Re χ. Every trace is a polynomial in x by pairing
reverse walks, since Re(χ^j) = T_|j|(x) for the Chebyshev polynomial
of the first kind. The same integer multiple property holds on
closed walks by decomposition. At the first phase-dependent order,

    tr(X^L) = K + Σ_{j in J} cⱼ Tⱼ(x),    cⱼ > 0.

Only simple cycles can contribute nonconstant terms at this length.
The sign adjustment used above gives positive coefficients for
each represented harmonic. Since T_D has nonzero leading coefficient
and lower indices have smaller degree, this polynomial has degree
exactly D. The measured moment therefore leaves at most D roots in
[−1,1]. Compare the remaining traces through N for those roots
to decide equality of spectra by Newton's identities (if L > N,
the lower moments would already determine it). Each surviving root
gives at most two values of χ and hence at most two classes. Every
unit χ is realized by choosing phases, and each level is a translate
of the kernel of the primitive character v, a torus of dimension
|S|−1 by an integer change of basis. This proves the dimension
claim without any cycle-length assumption.

**Stronger test and counterexample.** If J = {1} the first
moment depending on phases already separates distinct real parts.
For (3,11,33,49) the reduction gives v = (−2,2,1,−1), H = 6.
Here L = 12, so the strict length test fails, yet J = {1}.
Thus the earlier sufficient inequality is neither automatic nor
necessary. This example requires width at least 50 and N ≥ 2b+1.

The checker verifies this example and compares two algorithms on
the previous 865 supports. In addition to the shortest-cycle search
it propagates all reachable triples (left start, current vertex,
signed weight) by one edge per step. At the first return with
nonzero weight it collects **all** such absolute weights at that
length and divides by Σ vₖ² to obtain J. No multiplicities are
needed for this set. At that first length each nonzero return
must be simple, since splitting a repeated vertex would give a
shorter nonzero return. These are exact graph checks, not a claim
that J = {1} for every support.

### Two relations on modes 1, 3, 5, 7

Here is a sufficient test giving **at most eight diagonal conjugacy
classes per spectrum** for arbitrary reference phases. Keep the
diagonal, corner and four positive amplitudes fixed as before.
The test passes at N = 17 through 22 with width eight, c = r!
and unit multipliers of the four Bₖ. For those examples every
attained spectrum therefore has continuous dimension exactly two
within the four-phase family. We do not assert the test always
passes or that eight classes occur.

Write the original phases in order as α, β, γ, δ. The two collision
equations give the invariants

    a = αγ/β²,     b = βδ/γ².

Indeed removing 7 yields index 3 and removing 5 yields index 1.
Two choices with equal invariants are diagonally conjugate by
applying the reduction to their ratios. Each class has a unique
representative of the form (a,1,1,b) and is parametrized freely
by β and γ before normalization.

**Coefficient test.** For X = −iW(0) let cⱼ be the coefficient
of degree N−j in its monic characteristic polynomial. Write
x = Re a, y = Re b and z = Re(ab). Check the following identities
as Laurent polynomials, with constants independent of the phases.

    s = (c₄ − constant term in the phases)/2 = A x + B y + C z
    t = (c₆ − constant term in the phases)/2 = D x + E y + F z + G Re(ab²)

Here all coefficients are real and the constant terms are the
zero Laurent coefficients. Put K = (D−G)B − AE. Require

    AG ≠ 0,     |AF − C(D−G)| > |2AG|,     (A²+B²)G + BK ≠ 0.

**Elimination.** Since Re(ab²) = 2yz − x, set

    d = AF − C(D−G) + 2AGy,    u = At − (D−G)s + Ky,
    v = (s−By)d − Cu.

The equations give z = u/d and x = v/(Ad). The strict inequality
keeps d nonzero throughout [−1,1]. Unit phases satisfy
x² + y² + z² − 2xyz = 1 by the cosine addition formula. Thus

    v² + A²((y²−1)d² + u²) − 2Avyu = 0.

The leading coefficient is 4A²G((A²+B²)G + BK), so at most four
real y survive. For each, x and z are fixed. The real parts x,y
fix both imaginary magnitudes and xy−z fixes their signed product.
This leaves at most two pairs, related by simultaneous conjugation,
including when an imaginary part vanishes. Check the full spectrum
on the candidates to discard spurious roots. This proves the bound
without a genericity restriction on the measured spectrum.

The history checker computes the two full Laurent identities and
the three coefficient tests over the rationals at each listed size.
It also computes characteristic polynomials directly at (1,1)
and ((3+4i)/5,(5+12i)/13) and verifies the quartic at the true y.
The symbolic coefficient tests cover every unit phase at those
sizes. The two substitutions are independent regression checks.

### Four modes at every size N ≥ 17

For width eight and each N ≥ 17 the eight-class bound holds
for **all fixed positive amplitudes and every reference phase**.
Use the same alternating-target diagonal and nonzero moving corner
as before. No distinctness or denominator test is needed.

**Why the coefficient forms persist.** Use the reduced graph with
edge sums 0,1,2,3 and normalized phases a,1,1,b. In the determinant
expansion, diagonal factors and transpositions are phase independent.
The corner bridge cannot enter a longer permutation cycle. In either
parity group only indices 0,1,2 can occur on a cycle. Four-cycles
are rectangles with row and column gaps u,v ≥ 1 and minimum sum
j satisfying j+u+v ≤ 3. Gaps (1,1) give a at j = 0 and b at j = 1
up to inversion. Gaps (1,2) or (2,1) give ab. All occur. Each
oriented four-cycle contributes negatively to c₄ after the edge
sign adjustment, by the sign of the permutation. Thus A, B, C
are strictly negative. As functions of the positive mode amplitudes
w₁,w₃,w₅,w₇ they are negative constants times, respectively,

    w₁ w₃² w₅,     w₃ w₅² w₇,     w₁ w₃ w₅ w₇.

In particular rescaling just mode seven can force A = C.

A six-cycle uses all three available indices on both sides. Its
alternating matchings are disjoint permutations of 0,1,2 avoiding
the forbidden pair (2,2). The only unordered pairs in one-line
notation are (021,210) and (120,201). The first yields ab² up
to inversion, the second has product one. A six-cycle also has
negative permutation sign, hence G < 0. All other contributions
to c₆ involve at most one four-cycle and no additional phase.
This proves both Laurent forms without an assumption on size
beyond the disjoint blocks and the prescribed gap.

**An additional spectral equation.** Work in orthonormal coordinates.
Take the group with left indices 0,2,4,6 and right indices r−1,
r−3,r−5,r−7. Denote its characteristic polynomial by P(T) and
the one after deleting vertex 0 by Q(T). The other group is its
negative transpose under reflection. Indeed the diagonal is odd,
and reflection followed by transpose interchanges j and k−j in
the binomial expansion of each mode. The magnitudes agree since
the ladder weights are symmetric and the signs are opposite for
odd k. Thus the reflected polynomials are P(−T) and −Q(−T).
After removing the fixed interior diagonal factors, the full
polynomial is

    P(T)P(−T) + c² Q(T)Q(−T).

The plus sign comes from the bridge transposition and the odd
degree of Q. At T = iτ for real nonzero τ this gives a fixed
value of |P|² + c²|Q|² for a given spectrum.

The cycle list above applies to every coefficient of P since
two disjoint long cycles would require at least four available
rows. Hence P is affine in x,y,z,2yz−x with real polynomial
coefficients Pₓ,Pᵧ,P_z,P_w. Q is affine in y alone. Its only
rectangle uses reduced rows 1,2 and columns 0,1, so its y
coefficient has degree three with nonzero leading term. Choose
τ so this coefficient does not vanish.

For d ≠ 0 substitute z = u/d and x = v/(Ad) from above and
multiply the spectral equation by d². This gives a polynomial
of degree at most four in y. In fact d is linear with nonzero
slope, dP has degree at most two, and dQ has degree exactly two.
Thus the fourth-degree coefficient is strictly positive by the
sum of squares and c ≠ 0. A common zero of d and u uses at least
two roots counting multiplicity since dP and dQ then both vanish.

**At a common zero.** Substitute Ax = s−By−Cz in the cosine
identity and multiply by A². The leading coefficient in z is
A²+C²+2ACy, strictly positive except at A = C and y = −1.
In that case x varies with slope −1 in z and 2yz−x also has
slope −1. We show that R = P_z−Pₓ−P_w is a nonzero polynomial.
Choosing τ above to avoid its finitely many zeros as well makes
the spectral equation quadratic in z with leading coefficient
|R(iτ)|² > 0.

To see this, the degree-four coefficients of Pₓ and P_z are
A and C by the reflected product. P_w has degree at most two.
Each rectangle contributes its leading weight times the negative
sum of the unused diagonal entries to degree three. Relative to
the x rectangle, each z rectangle replaces left 2 by left 4 or
right r−3 by right r−5. Both replacements strictly decrease the
diagonal entry, as shown below. Since the weights are negative
and their totals agree, the degree-three coefficients differ.

Write Uⱼ = (−1)^(j+1) times entry j of the diagonal stream for
0 ≤ j < 8. Then the group diagonal at the vertex labelled by j
(left j for even j, right r−j for odd j) is −λ(Uⱼ−1). The
positive definite block from the diagonal construction after
sign conjugation and multiplication by λ has diagonal
λ−dⱼ₋₁−dⱼ and adjacent entries −dⱼ, with dⱼ = (j+1)(r−j).
It sends U to the constant vector λ. For an exact sign certificate
replace column j by ones and call the determinant Mⱼ. With
r = 16+t both M₄−M₂ and M₅−M₃ have degree 13 and all fourteen
coefficients strictly positive (see check_diagonal_gaps in the
history checker). Cramer's rule gives U₄ > U₂ and U₅ > U₃.

Thus a common zero allows at most two triples, and every other
root at most one. There are at most four triples and hence eight
classes, giving dimension exactly two for every attained spectrum
within this family. Sharpness of eight is open here.

The checker also rescales mode seven by A/C at N = 17,…,22,
checks both reflected polynomial identities and the exceptional
degree tests symbolically in the phases, and compares the bridge
formula at T = i with a direct full determinant at nonreal phases.
These matrix checks are regressions. Only the two fixed polynomial
sign computations enter the general proof.

### Recovering the phases up to conjugation

For N = 17,…,22 with c = r! and unit mode multipliers, **each
spectrum gives exactly one conjugate pair of classes**, identified
to a singleton when a and b are both real. This holds also with
mode seven alone rescaled by the original A/C. The certificate
covers all phases for each of these twelve parameter choices.

Here is a sufficient test for any parameters in the preceding
width-eight family. Divide out the known interior diagonal factors.
Let hⱼ denote the coefficient of T^(16−j) in the resulting bridge
polynomial. Form it from P,Q above treating x,y,z,w = Re(ab²)
as four independent real variables. The hⱼ have degree at most
two in these variables. Both h₄ and h₆ are affine, h₄ has no w
term, and their respective x and w pivots are nonzero by the
cycle signs. Write S and T₆ for their observed values minus their
respective constant terms. These use the reduced polynomial, so
do not substitute the earlier full-spectrum s,t without conversion.

Solve the first equation for x and then the second for w. Substitute
these affine expressions into h₈,h₁₀,h₁₂,h₁₄,h₁₆. Take the five
rows of coefficients in the ordered columns

    y, z, y², yz, z².

With S,T₆ known, subtract the constant terms from the five measured
values. If the resulting matrix is invertible, solving gives y,z,
hence x,w. This uses only a linear system even though the last
three unknowns are products. For attained data they automatically
agree with those products.

For a uniform certificate bound |S| and |T₆| by L₄ and L₆, the
sums of absolute nonconstant coefficients in h₄ and h₆ before
substitution. Check that the determinant has the form

    d₀ + d₁ S + d₂ T₆,     |d₀| > |d₁| L₄ + |d₂| L₆.

The function check_recovery in checks/verify_sphere_history.py
checks both conditions over the rationals in each case above.
It also compares all seven coefficients with a direct 16-vertex
characteristic polynomial for one nonreal phase pair per case.
The strict inequality persists nearby when the affine determinant
identity persists. More generally, nonsingularity for all phases
persists under small parameter changes by continuity on the compact
phase torus, even if higher determinant terms appear.

Finally x,y,z determine (a,b) up to simultaneous conjugation as
above, and both choices realize the same spectrum by the bridge
formula. Thus the two-class bound is attained whenever either
invariant is nonreal. This test does not settle the maximum over
all sizes and amplitudes.

### Uniform phase recovery for small modes at every N ≥ 17

Fix the same width-eight diagonal and any fixed c ≠ 0. There is
an ε > 0 such that **every** choice of four mode multipliers in
(0,ε) gives phase recovery up to simultaneous conjugation for
every reference phase. No lower bound on their ratios is needed.
The threshold may depend on N and c. The next section computes
a sufficient threshold for rational c. Conditioning can deteriorate
as a mode vanishes.

Label the group diagonal values by Dⱼ = −λ(Uⱼ−1) as above.
All are negative since the sign-conjugated principal block has
positive definite matrix with nonpositive off-diagonal entries.
Indeed the solution U to the positive right hand side minimizes
the corresponding quadratic energy, so replacing it by |U| rules
out negative entries. The row equations then give Uⱼ > 1 since
the diagonal coefficients are strictly below λ. Moreover

    D₀ > D₁ > D₂ > D₃ > D₄ > D₇ > D₅ > D₆.

The checker verifies all seven ordered Cramer numerator
differences by positive coefficients in r−16 as above.

**Four measurements.** Evaluate the reduced bridge polynomial
at D₂,…,D₅. Treat x,y,z,w as independent in [−1,1]. Divide each
column of the measurement Jacobian by its positive mode monomial.
For x,y,z use the three monomials listed above, and for w use
w₁ w₅³ w₇² (the six-cycle with matchings 021 and 210).
These divisions are exact polynomial cancellations. Each
phase-dependent term in a block uses the indicated cycle, with
any extra transpositions supplying additional mode factors.
Thus the normalized Jacobian extends continuously to zero
multipliers, uniformly on the cube.

At zero write P₀(T) = ∏ⱼ(T−Dⱼ) and Q₀(T) = P₀(T)/(T−D₀).
At each evaluation point T both vanish. In the product rule
only derivatives on the unreflected side survive. Divide each
row by P₀(−T)(T−D₆)(T−D₇), which is nonzero by
the strict ordering and negativity. Up to nonzero column factors
the resulting columns are evaluations of

    x    (T−D₄)(T−D₅)
    z    α(T−D₃)(T−D₄) + β(T−D₂)(T−D₅)
    w    1
    y    (T−D₅)(T−D₀ + c²/(−T−D₀)) + γ(T−D₁)(T−D₄).

Indeed each cycle leaves the diagonal factors on its unused
vertices. Both z rectangles have the same sign so α,β > 0.
Of the two y rectangles (relative weight γ > 0), only the one
leaving vertices 0 and 5 unused among 0,…,5 survives deletion of 0. Its weight
is unchanged and Q₀(−T)/P₀(−T) gives the displayed fraction.

The first three span all quadratics of degree at most two.
The ratio of linear to leading coefficient for z differs from
that for x since both D₃+D₄ and D₂+D₅ exceed D₄+D₅.
The last column has a genuine pole at −D₀ because c ≠ 0 and
D₅ < 0. Agreement with a quadratic at four distinct points
would give a polynomial of degree at most three with four roots
after clearing the denominator, contradicting that pole.
Thus the limiting matrix is invertible.

**Global step.** For two cube points integrate the normalized
Jacobian along the segment joining them. This average stays
arbitrarily close to the same invertible matrix for sufficiently
small multipliers by uniform convergence, so is invertible too.
Multiplying it by the diagonal matrix of mode monomials and then
the difference of cube points gives the measurement difference.
Hence equal spectra force all four coordinates equal. The earlier
conjugation argument finishes the proof.

As a regression check, check_weak introduces independent formal scales
in the actual block matrices and extracts the leading Laurent
columns at orders four and six for N = 17,…,22. It checks the monomial
factors before testing the limiting determinant.

### A computable multiplier box and a stability estimate

From the Workshop root run

    cd checks
    python3 -B -c "from verify_sphere_history import multiplier_ceiling as f; f(17, '1/2'); f(23)"

The arguments are N ≥ 17 and an optional nonzero rational corner
c (default r!). The returned k certifies the entire box
**0 < wⱼ ≤ 2^(−k)** independently for all four mode multipliers
in the Bₖ convention above. At N = 17 and c = 1/2 the result is
k = 71. For c = r! the exponents for N = 17 through 23 are
59, 64, 69, 73, 78, 83, 88. These are conservative sufficient
bounds. The checker also verifies failure of this particular
inequality at twice each listed ceiling.

Let F be **half** the four reduced polynomial measurements above,
u = (x,y,z,w), M the diagonal of the four mode monomials, and
J = F′(u) M⁻¹ with limiting matrix L. The half cancels the two
orientations of each cycle. Let H be diagonal with entries the
maximum absolute value of each corresponding column of L.

Build an entrywise bound E(ρ) on |J−L| for mode multipliers
at most ρ. For each product-rule summand take the Laurent
coefficient of the differentiated factor, cancel its mode
monomial exactly, and multiply by the opposite undifferentiated
factor. Include both signs of the evaluation point and weight
the Q products by c². In each factor replace scale coefficients
by absolute values and each scale by ρ. Bound the undifferentiated
phase terms by twice their Laurent majorants since |uᵢ| ≤ 1.
Multiply these majorants and remove their constant product
before summing. This bounds every nonconstant contribution by
the triangle inequality. The resulting polynomials have nonnegative
coefficients and zero constant term.

Search for the least integer k ≥ 0 such that at ρ = 2^(−k),

    ‖ H |L⁻¹| E(ρ) H⁻¹ ‖∞ ≤ 1/2

using entrywise absolute values and the maximum row sum norm.
The search terminates by the zero constant terms and invertibility
proved above. With fixed multipliers in the box, integrate along
the segment between two u values. The normalized difference
H L⁻¹ ΔF differs from H M Δu by at most half the infinity norm
of H M Δu. Consequently

    ‖H M Δu‖∞ ≤ 2 ‖H L⁻¹ ΔF‖∞.

### From noisy eigenvalues to phase uncertainty

Fix the same known diagonal, corner and positive multipliers inside
the certified box. Suppose two candidates each fit one observed
full spectrum to error η in the **sum** of absolute differences
after sorting, counting multiplicity. The following is a diameter
bound. It requires neither a particular fitting algorithm nor
a guarantee that a fit exists.

**Cancel the interior.** Sorted L¹ distance equals the integral
of the absolute difference of the two eigenvalue counting functions.
Indeed at each cut the sorted matching crosses only in one direction.
Integrate the number of crossing pairs to obtain the total length.
Thus removing the common interior multiset from the two candidates
preserves this distance, even at ties. The reduced spectra differ
by at most 2η. No assignment of noisy readings to interior modes
is needed. A per-eigenvalue error bound ε gives η = Nε.

Let R be an upper bound on the square root of the trace of the
square of the 16-vertex Hermitian matrix. This trace is independent
of the phases since it sums squared entry magnitudes. At each of
the four evaluation points T telescope the two products of sixteen
linear factors, pairing sorted roots. Each summand uses fifteen
factors bounded by |T|+R. Accounting for the half in F gives

    |ΔF(T)| ≤ e(T) = η (|T|+R)¹⁵.

Compute B = 2 ‖H |L⁻¹| e‖∞ and δ = min(2, maxᵢ B/(Hᵢᵢ Mᵢᵢ))
using just the first three indices in the maximum. Then x,y,z
each differ by at most δ.

**One common conjugation.** For two unit phase pairs use the smaller
of the maximum chord distances obtained with and without conjugating
the second pair. Its square is bounded by

    min(4, δ² + 8δ).

Indeed the squares of corresponding imaginary parts differ by at
most 2δ, and the signed products of the two imaginary parts differ
by at most 3δ since each product is xy−z. When signs can be aligned,
the squared differences of imaginary parts are at most 2δ. Zero
entries impose no sign restriction. Otherwise the products have
opposite signs. Write p and q for the absolute products across
candidates in coordinates one and two respectively. Their product
is the product of the two absolute within-pair products, whose
sum is at most 3δ. Thus min(p,q) ≤ √(pq) ≤ 3δ/2. Leave that
coordinate mismatched. Compared with aligned magnitudes its
squared difference increases by at most 4 min(p,q) ≤ 6δ.
Finally add δ² for the real parts. For a chord bound d the
corresponding circular angular error is at most 2 arcsin(d/2).

From checks/ run the following exact rational example.

    python3 -B -c "from fractions import Fraction as Q; from verify_sphere_history import phase_chord_squared as f; print(f(17,[Q(1,2**71)]*4,Q(1,2**200),'1/2') < Q(1,10**9))"

The result is True. The error budget is very small and the
estimate can saturate at 4. No amplitude-independent accuracy
or practical floating-point precision is implied.

**The exponent cannot generally improve.** At these same parameters
take (a,b) = (1,1). The checker verifies that the full characteristic
polynomial and its derivative have constant gcd over the rationals.
Hence each ordered eigenvalue is locally analytic along (exp(it),1)
by the implicit function theorem. Complex conjugation sends t to −t
and preserves the spectrum, so every eigenvalue changes by O(t²).
The quotient chord distance from alignment is 2|sin(t/2)|.
Thus no local inverse bound with exponent greater than 1/2 in
spectral L¹ distance can hold at this example. The checker also
exercises the common-conjugation inequality on 1,296 ordered pairs
of phase pairs and multiset cancellation on 729 triples.
