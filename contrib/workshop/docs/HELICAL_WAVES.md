# How large a matrix can one helical wave per entry carry?

At Fourier cutoff K, unrestricted linear maps can recover a matrix
side K^(4/3+o(1)) from the symmetric fluid vertex,
conditional on the real rank exponent 9/4. See the
[resolved-side comparison](RESOLVED_SIDE.md). This note gives a
different answer for a class of encoders with no mixing between waves.

**Result.** For the symmetric vertex, one nonzero *helical* wave per
input entry and one arbitrary transverse wave per output test imply

    n = O(K).

The constant is independent of all directions, helicity signs,
coefficients and diagonal powers in the model below. At a prescribed
K41 cutoff K = O(R^(3/4)), this gives n = O(R^(3/4)). In particular,
a logarithmic matrix-side exponent of one in R is impossible in this
model. This conclusion uses no matrix-rank exponent.

The [ordered-advection bound](SINGLE_WAVE.md) allows both input
polarizations to be arbitrary. Its product-zero argument does not
apply to the symmetric sum. Here the sum is essential to the proof.

## Model

Use the [single-wave placement and selection conditions](SINGLE_WAVE.md#placement-and-selection).
All wavevectors are in the integer cube [−K,K]³, K ≥ 1. Label the
two inputs by (i,j), (j,k) and the output tests by (k,i), on three
copies of an n-element index set. A test at wave h uses signed label
−h. Each leg has independent vectors in the direct sum of its mode
spaces. We only need a bounded number of labels per wave, at most
two here. Every desired cycle closes and has nonzero coefficient.
Constants and individual real powers of t tending to zero are
allowed as in the placement model. Each desired power sum is zero.
Every closed off-cycle with a nonzero coefficient must have strictly
positive power sum.

For input waves p,q take nonzero complex polarizations a,b with

    i p × a = α a,     i q × b = β b,
    α = ±|p|,          β = ±|q|,

where i in the formulas is the imaginary unit. Both inputs exclude the
zero wave. Signs may vary by label. Tests c at h are nonzero complex
vectors with h·c = 0. We use the complex bilinear dot product.
The zero output has zero divergence and cannot occur on any desired
cycle. This excludes it from the output list.

At h = p + q the coefficient of
[`equalTimeVertex`](../lean/mathlib/Whole/RecordFourier.lean#L51-L62)
tested against c, up to the common factor i, is

    B = (a·q)(b·c) + (b·p)(a·c).

The pressure correction pairs to zero. There is no conjugation here.
Scalar normalizations can be absorbed into the three legs. This
complex one-wave model does not impose the reality condition pairing
opposite waves. It also differs from a single-field trajectory.

## The zero set of one output test

A classical ingredient is the helical decomposition of triad
interactions. See Waleffe, [1991 research brief, §2.1.1, (2)–(8)](https://web.stanford.edu/group/ctr/ResBriefs/1991/05_WALEFFE.pdf#page=2).
We derive the version for an arbitrary test to fix signs and
normalizations.

Fix h and c. For collinear p,q there are at most 2K+1 choices of
p on the line through h. Otherwise put H = |h|, take N to be the
unit vector along p × q, and let E = N × h/H. We can scale the
input eigenvectors to

    a = N × p + i α N,    b = N × q + i β N.

Indeed these have the required eigenvalues and each nonzero helical
eigenspace has complex dimension one. Writing D = |p × q| gives
a·q = D and b·p = −D. The E component of N × (q−p) is
(|q|²−|p|²)/H. Consequently

    B = D (β−α) [ (α+β)(E·c)/H + i (N·c) ].                  (1)

There are two types of zero in (1). Count all equal-length pairs in the first category, regardless of sign.

1. If α = β, then |p|² = |q|², or equivalently
   **2p·h = H²**. We count these planes jointly below.
2. If the bracket vanishes, put λ = α+β. Then E·c is nonzero and
   N·c = i λ (E·c)/H. Thus E and N diagonalize the real symmetric
   matrix on h-perpendicular space
   M = Re(c) Re(c)ᵀ + Im(c) Im(c)ᵀ. In this basis the off-diagonal
   entry is Re((N·c) conjugate(E·c)) = 0. The two diagonal entries
   are different. Equality would require |λ| = H, excluded by the
   strict triangle inequalities for p,q. So the normal N lies on one
   of at most two fixed unoriented axes, including when c is real up
   to a phase. If M is scalar there are no bracket zeros.

For each of those two axes, p lies in the fixed plane N·p = 0 and λ
is fixed by c and the axis. Reversing N reverses E as well, preserving
their ratio. At λ = 0 the equal-length plane already applies. For
λ ≠ 0 use 2λα = λ² + 2p·h − H². In plane coordinates
p = x h/H + y E this gives the conic

    4λ²(x²+y²) = (λ² + 2Hx − H²)².                            (2)

The conic contains no line. For example, translate x by H/2 and
complete the square to obtain

    4(λ²−H²)(x−H/2)² + 4λ² y² = λ²(λ²−H²).

All three displayed coefficients are nonzero. Fix a Cartesian
coordinate that varies on the plane. Each of its 2K+1 integer values
leaves a line, with at most two intersections. Hence the bracket
contributes at most 4(2K+1) additional choices of p per test. With
multiplicities and collinear pairs included this part costs at most
20(2K+1)n² closed label triples.

## The packing argument

The equal-length planes are distinct as h varies through distinct
nonzero waves. Their nearest point to the origin is h/2. We want
incidences of at most n² points p with at most n² such planes. Pad
each set to n² distinct objects if necessary. Add points one at a
time outside the finitely many lines determined by earlier points.
If needed, add any distinct new planes. No line contains more than
2K+1 points, since a varying coordinate takes that many values
on the original cube. Apply the dual form of
[Rudnev, Theorem 3, equation (5)](https://arxiv.org/pdf/1407.0426#page=4)
in real projective three-space, with equal set sizes, to get

    #incidences = O(n³ + K n²).

Duality puts the collinearity parameter on the point set. Lines at
infinity add no original points. Each incidence fixes q = h−p, hence
accounts for at most eight label triples. In particular this argument
counts even equal-length pairs with opposite signs. It does not treat
a lattice sphere as having uniformly O(K) integer points.

Write Z for the number of closed, off-cycle label triples with zero
coefficient before the diagonal scaling. The estimates give
Z = O(n³ + K n²). The [checked collision inequality](../lean/mathlib/Whole/WaveCollisions.lean#L194-L199)
then gives

    n⁶ ≤ (3K+1)³(n³ + 2Z) = O(K³(n³ + K n²)).

If n ≥ K divide by n³. Otherwise the bound already holds. This proves
the result. Independence is used only to control multiplicities.
Nonvanishing of every desired cycle is weaker than requiring its
coefficient to be exactly one, so the same obstruction applies to
exact recovery.

**An elementary bound without the incidence theorem.** For N = n²
and I incidences, let d(p) count planes through p. Two distinct
planes share at most 2K+1 of the points. Thus

    I² ≤ N Σ d(p)² ≤ N I + (2K+1) N³.

So I ≤ N + √(2K+1) N^(3/2). Inserting this instead gives
n = O(K^(7/6)), or O(R^(7/8)) at the same cutoff. Even this
weaker argument excludes logarithmic side exponent one in R.

## Examples and boundaries

* The wave scale is attainable for **nonzero support**. Use the
  [coordinate placement](SINGLE_WAVE.md#a-positive-example) at K=2n.
  Take opposite helicity signs on the inputs and a helical detector at
  every output. The waves are noncollinear, β ≠ α and M is scalar.
  All desired coefficients survive and no other label triple closes.
  This checks the order of the support obstruction. Normalizing every
  desired coefficient to one using only edge scalars is a further
  problem.
* The bracket can vanish for a nonhelical test even if |p| ≠ |q|.
  Take p=(3,0,0), q=(0,4,0), both signs positive. With the N,E from
  (1), c = 5 E + 7 i N makes the bracket zero. Collinearity and
  equal signed lengths alone would miss this cancellation.
* Equal-length planes cannot be omitted. In the binary example in
  the checker two tags collide. There is one zero from two positive
  input helicities of equal length. The reverse off-cycle survives
  before scaling and receives strictly positive weight. All eight
  intended entries are nonzero. Here the edge weights are i, 0, −i′
  on (i,j), (j′,k), (k′,i′), with binary indices.

## Scope and reproduction

The estimate concerns wave labels and their coefficients. It does
not rule out unrestricted linear encoders, arbitrary mixtures of the
two helicities on an input, packets of different waves, or alternative
cutoffs. It gives no claim of physical selection, dissipation or
dynamical reachability.

Run `python3 -B checks/verify_helical_waves.py` from the repository
root. The checker compares (1) with the unsimplified flux, checks
conic and plane counts, and exercises the collision and weighting
conditions. The incidence theorem is used as a cited result. Finite
tests cannot prove it.
