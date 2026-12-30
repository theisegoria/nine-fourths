# Sharp all-noise lower bound under a local multiplicity hypothesis

Use the [adaptive three-evaluation model](SPHERE_ADAPTIVE.md),
with unrestricted unknown states X, offsets of Frobenius norm
at most M>0 and adversarial errors of norm at most ε per answer.
For a deterministic strategy let D(X)=(d₁,d₂) denote the two
offsets on its exact trajectory at X. Measure distances between
pairs by the larger of the two Frobenius distances.

Suppose an integer B≥1 and a real C₀≥0 are fixed independently of N,M,ε. Put

    η=M N^(−55/46),      σ=M N^(−3/23)/√(log N).

Use closed balls in the space of offset pairs. At every X
suppose there is an open neighborhood U_X such that

    D(U_X) ⊂ ⋃_{j=1}^B Ball(T_{X,j}, C₀ σ).                        (1)

The centers T_{X,j} can vary with X,N,M,ε. No lower bound on
the neighborhood radii is needed. This includes continuous
policies and arbitrary switching between a fixed number of
continuous policies. It also includes locally finite piecewise
continuous maps D for which at most B piece closures meet at a point
and each piece extends continuously to its closure. Use C₀>0
in these examples. At C₀=0 the condition instead requires the
local image to have at most B distinct pairs.

Then for every ε>0 the optimal worst-case error has order

    Θ(N^(55/46) ε/M)

for sufficiently large N, with constants depending only on
B,C₀. The [fixed polar pair](SPHERE_POLAR_PAIR.md) gives the
upper bound. This improves the [general all-noise obstruction](SPHERE_SIGN_PACKETS.md)
under (1). No continuity of the decoder or of the offset
selection is assumed. The proof combines local covers with
disjoint packets and a single fixed point in the state space.

## Scope of the local assumption

For example, choose the first offset from a table indexed by
the integer part of the norm of the first answer, then use
zero for the second offset. The table can have infinitely many
different entries in the budget ball. The scalar being rounded
is continuous on exact inputs, so (1) holds with B=2 and C₀=0.

Conversely fix a unit physical offset e. At first answer y≠0,
take the first offset to be M sin(1/‖y‖)e, using zero at y=0,
and always take the second offset zero. Near the zero state the
first offsets fill the segment [−M,M]e. To see this, take the
spin matrices R=S₁, Z=S₃ and P=Z²−j(j+1)I/3 with j=(N−1)/2.
The spin commutation relations give LR=2R and
L(Z²)=4Z²−2(S₁²+S₂²)=6P. For N≥3, R has a nonzero entry
between consecutive Z eigenvalues whose squares differ. Thus

    Q(i(R+P))=−[R,P]/3 ≠ 0.

Rescaling this state by positive numbers tending to zero
realizes every phase of the sine arbitrarily close to zero.
Covering the segment needs B C₀ σ≥M, impossible for fixed
B,C₀ as N grows. This shows where the hypothesis fails.
The example gives no improved recovery guarantee.

## Robust good grid points

Use t=N^(−1/23), w=t⁷. For an arbitrary proposed pair T in
the budget ball Ω, take the smoothed stream gradients gᵢ(a,T)
on the fixed w/8-separated grid of the [adaptive obstruction](SPHERE_ADAPTIVE.md#from-variable-centers-to-a-fixed-grid).
Each is a tangent vector at grid point a. Let G²=Σᵢ |gᵢ|²
and s the smaller singular value of the two tangent rows.
For every T at least one row of this table applies, with
absolute constants c,C.

| type | number R | frequency k | tolerance b | guaranteed good points |
|---|---:|---:|---:|---|
| high | ceil(t⁻⁶) | t⁻¹⁰ | t³ | ≥ cR with G≤C and s≤Cb |
| low | grid size ≍ t⁻¹⁴ | t⁻⁸ | t | ≥ cR with G≤C and s≤Cb |

Indeed apply Markov's inequality to the two average estimates
there. Also the gradients are linear in T and satisfy

    |gᵢ(a,T)−gᵢ(a,T′)| ≤ C √(log N) dist(T,T′)/M.

For the unsmoothed stream of degree ≤√N, use Cauchy–Schwarz
with spectral weights λ_d², λ_d=d(d+1), and the normalized
H² bound applied to the difference. In an orthonormal degree-d
harmonic basis the sum of squared gradient lengths is the
constant λ_d(2d+1), by rotation invariance and integration.
Thus the squared evaluation cost is O(Σ_{1≤d≤√N} (2d+1)/λ_d)
=O(log N). Smoothing by rotations preserves this upper bound.
Consequently pairs at distance O(σ) have gradient differences
O(t³), hence O(b) in either type.

For each type use the tangent plane at each grid point. Round
each component of the larger row gᵢ in fixed orthonormal
coordinates to the nearest multiple of b. The resulting
vector is a mesh label L_a(T), with direction its normalized
vector or a fixed fallback when it vanishes. The set of
labels is finite since the gradient bound is uniform on Ω.
Break ties arbitrarily. No continuity in T is required. Two facts follow.

* For a good point of T every label L_a(T′) with
  dist(T,T′)≤2 C₀ σ has direction with oriented products
  of magnitude ≤C′b with both gᵢ(a,T). If G(T′)≤4b the
  gradient comparison suffices. Otherwise, the normalized
  larger row before rounding gives a product of size at most
  √2 s(T′) with the other row by the determinant identity.
  Rounding costs O(b/G(T′)) in unit direction, hence O(b)
  in each product. The gradient comparison and Lipschitz
  continuity of singular values give the assertion for T.
* In every ball of radius 2C₀ σ in Ω the possible labels
  number at most K=K(C₀) for large enough N.
  Indeed for each of the two rows the component variations
  are O(b), so there are O(1) rounding outcomes.
  This also holds on intersections with balls centered
  outside Ω by using the diameter bound.

## Encoding a bounded set of labels continuously

Write q=KB. At a point, suppose a probability vector p on the
mesh labels has at most q positive coordinates. For every
nonempty subset A of labels of size ≤q set

    λ_A(p)=|A| (min_{j∈A} p_j − max_{j∉A} p_j)₊,

taking the maximum over the empty set to be zero. These
functions are continuous. Positive λ_A occur only on a nested
chain of sets, with at most one at each size. Decreasingly
sort p and telescope the successive differences to obtain

    Σ_A λ_A=1,       p_j=Σ_{A∋j} λ_A/|A|.

Allocate slots indexed by (r,l), 1≤l≤r≤q. For each A with
|A|=r, offer λ_A times the packet of its lth label in a fixed
ordering to slot (r,l). More precisely sum these contributions
over A of size r. Each slot depends continuously on p and has
at most one nonzero contribution at any p. If a set of at most
K labels has total mass ≥1/B, some label in it has p_j≥1/q.
Then some A containing it has λ_A≥1/q². Thus there is a slot
of weight bounded below containing one of those labels.

## Fixed packets with independent signs

Give each grid point, type and slot one disk of radius γw,
with centers chosen so that doubled disks are disjoint and
all lie within w/40 of their grid point. Choose γ>0 small
depending only on q. Every mesh direction j at a defines
a possible packet on that disk. In normal coordinates y at
its center use the [fixed-probe packet](SPHERE_TWO_PROBES.md#constructing-the-packets)

    p_j = A χ(y/(γw)) cos(k ξ_j·y),     A=1/(w√R),

where ξ_j is the mesh direction transported to the center.
Here kγw tends to infinity, and kw²≤1. Use i T_{−Δp_j/k²}/√N
for the uncorrected physical state, where T_f denotes spin
quantization. Correct the Hermitian stream T_{p_j/k²} on
each disk by the [exact spin construction](SPHERE_SIGN_PACKETS.md#from-separated-supports-to-exact-cancellation),
then apply iL/√N. Use ρ=γ²w and the entire fixed disks for
the cell geometry, independent of the labels. Their enlarged
area is O(q² γ²), sufficiently small for the column budget
by the choice of γ, and Nρ² grows as a positive power of N.
The correction is linear on every disk and uniform since
‖p_j/k²‖∞≤Ct¹⁶. Thus any choice of labels, one per slot, and
coefficients of magnitude at most one incurs total Frobenius
error ≤N⁻⁸⁸ for large N. Write V_{a,type,slot,j} for the
corrected state. For contributions U,V from any two distinct
disks the construction gives [L⁻¹U,V]=0 exactly.

Fix T and one of its guaranteed types. Select ceil(cR)
good grid points, one slot per point, with labels satisfying
the oriented product bound C′b for T. Give the selected
packets any coefficients between 1/q² and 1. Their sum V
obeys

    c_q ≤ ‖V‖ ≤ C_q,       max_{d∈T} ‖J(d)V‖ ≤ C_q η.            (2)

Indeed the vorticity symbol has squared L² norm comparable
to R A²w²=1 by disjointness and the fixed lower bound on the
coefficients. Its gradient has L² norm ≤C_q k=o(√N), giving
the quantized norm bounds. In the Poisson estimate the
smoothed gradients give cost O(k(b+w)+1/w) by the product
bound, including the change of position within the grid ball.
Replacing them by the true gradients costs O(Akw) by
[the smoothing estimate (5)](SPHERE_TWO_PROBES.md#constructing-the-packets)
with bounded overlap. Both costs are O(t⁻⁷), while A≤t⁻⁴,
Ak≤Ct⁻¹⁴ and A/k²≤Ct¹⁶. Thus equation (4) there gives the
response bound. The correction cost is negligible since
the induced norm of J(d) is ≤2M. Constants here can also
depend on C₀.

## An exact trajectory despite discontinuities

Set δ=c₁ ε/η for a small positive c₁ to be chosen. Let K_X
be a sufficiently large closed state ball with radius
δ(1+Σ‖V_{a,type,slot,j}‖), summing all candidate states.
By compactness the cover by U_X has a Lebesgue number h>0
on K_X. Choose a finite cover by relatively open sets U_i of diameter <h/3
and a continuous partition of unity θ_i subordinate to it.

On each U_i choose at most B representatives T_{ij} among
actual D(Y), Y∈U_i, whose 2C₀ σ-balls cover D(U_i). This
uses (1) for some neighborhood containing U_i by selecting
one actual pair from each occupied ball. At X∈K_X define a
probability measure on pairs by giving each list weight θ_i(X)
and splitting its weight equally among its representatives.
All lists with θ_i(X)>0 come from sets containing X. Their
union has diameter <h and so lies in a single neighborhood
from (1). Consequently at each point and type the distribution
p of labels induced by this measure has support of size ≤q.
It is continuous in X, being a sum of fixed label masses times
θ_i(X). Moreover at least 1/B of the measure is within 2C₀ σ
of D(X), as each active list contains such a representative.

Use the continuous slot assignment on these distributions.
Define Φ(X) to be δ times the sum of all the resulting weighted
corrected states. This is a continuous self-map of K_X by
the radius choice, hence X=Φ(X) for some X by Brouwer. On
its exact trajectory T=D(X), take one good type as above.
At each good point the labels from pairs within 2C₀ σ of T
have total mass at least 1/B and satisfy the product bound.
They number at most K. By the slot argument some such label
appears with coefficient ≥1/q². Select the sum V in (2).

The state X′=X−2δV flips the selected slots, so Q(X′)=Q(X)
by exact independence. At the two offsets on the exact
trajectory the velocity differences have norm at most
2δ C_q η≤ε for sufficiently small c₁ by (2). Thus the same
transcript is admissible for both states. At least one error
is ≥δ‖V‖, proving the claim.

## Verification

Run `python3 -B checks/verify_sphere_local_switch.py`. It uses
standard-library rational arithmetic to check the nested-set
formula and slot lower bound on every nonzero five-label vector
with entries 0 through 4 after normalization, including ties.
It also checks perturbed and rounded tangent rows at unit
tolerance, the two packet scalings and the nonzero-velocity
example in the rational spin basis for N=2 through 16.
These are finite exact
tests. The local cover, uniform estimates and fixed-point
argument are written proofs.
