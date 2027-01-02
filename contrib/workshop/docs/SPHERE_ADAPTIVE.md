# Adaptive spherical velocity measurements

Use the [two-offset model](SPHERE_TWO_PROBES.md#lower-bound) on
traceless skew-Hermitian matrices. An unknown state W is queried
at W, W+t₁ and W+t₂. Each offset has Frobenius norm at most M>0
and can depend deterministically on all earlier noisy answers.
The field and its derivative are

    Q(W)=[L⁻¹W,W],      J(t)v=[L⁻¹t,v]+[L⁻¹v,t],

with L the positive Hoppe–Yau Laplacian. Each answer has an
adversarial Frobenius error of at most ε. States are unrestricted.

For sufficiently large N, the optimal worst-case error is

    Θ(N^(55/46) ε/M)

in each of these regimes.

* For arbitrary deterministic offset rules, 0 < ε ≤ M² N^(−37/46).
* For continuous deterministic offset rules, every ε > 0.

The [fixed polar pair](SPHERE_POLAR_PAIR.md) attains the upper
bound. Neither lower bound requires a continuous final decoder.
The [sign-packet construction](SPHERE_SIGN_PACKETS.md) gives a
lower bound of c N^(97/82) ε/M for arbitrary deterministic rules
at all noise levels. It also gives the sharp order above for
switching among a fixed number of continuous policies. The exact
order for unrestricted discontinuous rules at larger noise is
unresolved here.

Use the [spin quantization and commutator bounds](SPHERE_TWO_PROBES.md#spin-quantization-and-a-uniform-commutator-estimate)
and [packet construction](SPHERE_TWO_PROBES.md#constructing-the-packets)
from the fixed-probe obstruction, referring to its equations (1)–(5).
Thus T_g denotes the coherent quantization of a scalar symbol g,
Π the corresponding projection, D_g=[Π,M_g] for multiplication M_g,
and μ probability area on the unit sphere. Norms on matrices
without subscripts are Frobenius, and op denotes operator norm.

## Arbitrary deterministic offsets

For any proposed pair there is a physical unit state v satisfying
(1) and the stronger self-interaction estimate

    ‖Q(v)‖ ≤ C N^(−73/46).                                         (6)

Choose the offsets on the trajectory of the exact zero-state
answers. At δ=c N^(55/46) ε/M the answers for states ±δv at
each offset d=0,t₁,t₂ are

    Q(d) + δ² Q(v) ± δ J(d)v.

By (1) the last term has norm at most C c ε. By (6) the middle
term has norm at most C c² N^(37/46) ε²/M². For sufficiently
small absolute c their sum has norm at most ε in the stated
range, so both states admit the answers Q(d). The rules follow
the same trajectory. At least one reconstruction error is ≥δ.

To prove (6) take the two packet cases with t=N^(−1/23), w=t⁷,
amplitude A=1/(w√R) and (R,k) given by

    (ceil(t⁻⁶), t⁻¹⁰)     or     (R ≍ t⁻¹⁴, t⁻⁸).

Use the ambient linear phase φ(x)=ξₐ·x on the packet at a,
replacing ξₐ·y in the cosine. Here ξₐ is the same unit tangent
direction as before, viewed in three-space. In normal coordinates
the new phase is (sin|y|/|y|) ξₐ·y. It has gradient differing by
O(w) from the parallel translate of ξₐ with all fixed derivatives
bounded. The inner-disk lower bound still holds by integrating
along segments of length w/2 parallel to ξₐ in an inscribed
square in normal coordinates. The derivative
along each segment is between 1/2 and 2 and the phase range has
length at least c w. All preceding estimates therefore persist.

Write e=f−p, f=−Δp/k². On a single ball, with α=Aχ(y/w),
p=α cos(kφ), the part of e there is

    e = [−φ²α−(Δα)/k²] cos(kφ)
        + [2⟨∇α,∇φ⟩+αΔφ] sin(kφ)/k.

Indeed |∇φ|²=1−φ² and Δφ=−2φ. Each bracket, including its
displayed denominator, has sup norm ≤ C A/(kw) and gradient
sup norm ≤ C A/(kw²) since kw≥1, kw²≤1 and |φ|≤w on the
ball. All coefficients extend smoothly by zero.

We need the cancellation of the fast oscillations. On the same
ball consider any terms αb in p and βd in e, where b,d are
the sines or cosines above and β includes its denominator.
Then T_b,T_d commute exactly. Both are diagonal in the spin
basis for axis ξₐ by rotation covariance and the distinct
weights on the physical spin space. These two trigonometric
symbols are used on the entire sphere. For any smooth g,h
the earlier kernel estimates for D give

    ‖T_{gh}−T_g T_h‖ ≤ C ‖∇g‖₂ ‖∇h‖∞ /√N.

Insert I−Π and bound the two factors by the Hilbert–Schmidt
and operator estimates for the respective D. The same estimate
holds with g,h interchanged on the right, and hence with
the commutator [T_g,T_h] on the left (changing C).

We have ‖∇α‖₂ ≤ C A and ‖∇β‖₂ ≤ C A/(kw) by support.
Replacing T_{αb},T_{βd} by T_α T_b,T_β T_d in their
commutator costs at most C A²/(√N w) in Frobenius norm.
The two individual product errors are O(A k/√N) and
O(A/(√N w)), multiplied respectively by O(A/(kw)) and O(A)
from the opposite factors. Expand the product commutator.
The term [T_b,T_d] vanishes. For [T_b,T_β] the bound
is C A/(√N w), multiplied by O(A). For [T_α,T_d] it is
C A k/√N, multiplied by O(A/(kw)). The commutator of
the coefficients costs C A²/(√N k w²), also within the same bound.
This proves the single-ball estimate C A²/(√N w).

To combine balls, if g,h have supports separated by at least
2w, then ‖T_g T_h‖ is bounded by C N exp(−cNw²) ‖g‖∞ ‖h‖∞,
using the Hilbert–Schmidt norm of M_g Π M_h. This suppresses
all cross-ball products and also the inner products between
two different single-ball commutators. Expand the traces into
four original supported factors and apply the same estimate
to a neighboring cross-ball pair. All other factors, dimensions
and counts grow at most polynomially in N, while Nw²=N^(9/23).
Thus for the full sums

    ‖[T_p,T_f]‖=‖[T_p,T_e]‖ ≤ C √R A²/(√N w)= C A/(√N w²).

Set P=i T_{p−∫p}, W=LP=i k² T_f and v=W/‖W‖. Since
‖W‖ ≥ c√N k², we obtain

    ‖Q(v)‖ ≤ C A/(N^(3/2) k² w²) ≤ C N^(−73/46).

The last step uses A/k² ≤ C N^(−16/23) in both packet cases.
This proves (6) without assuming exact stationarity.

## All noise levels for continuous adaptive probes

We first show that the hard unit state v in (1) of the lower-bound
proof may be chosen **continuously** in the proposed pair of
offsets T=(t₁,t₂), in the product of their closed norm-M balls.
Use the same smoothed streams uᵢ and parameters t=N^(−1/23), w=t⁷.
The symbols hᵢ,uᵢ depend linearly on T.

### From variable centers to a fixed grid

Fix a maximal w/8-separated grid on the sphere. At each grid
point a let gᵢ=∇uᵢ(a), Gₐ²=|g₁|²+|g₂|² and let sₐ denote
the smaller singular value of the matrix of these two tangent
rows. These quantities are continuous in T. For every T one of the
following two types of subsets of this grid exists, with uniform
constants.

| type | size R | k | threshold b | required averages |
|---|---:|---:|---:|---|
| I | ceil(t⁻⁶) | t⁻¹⁰ | t³ | average Gₐ² ≤ C, average sₐ² ≤ C b² |
| II | entire grid | t⁻⁸ | t | average Gₐ² ≤ C, average sₐ² ≤ C b² |

For type I use the many-center case in the lower-bound proof.
Map the chosen centers to the nearest grid points, which are
distinct by separation. By (5) on intersecting w-balls, the
squared difference of smoothed gradients at a center and its
grid point is at most C times the integral of
Σᵢ (|∇²hᵢ|²+|∇hᵢ|²) over their union. Indeed their intersection
has area comparable to w² and both gradients can be compared
there with ∇hᵢ using ambient vectors. Summing gives O(1) since
the unions have bounded overlap. Hence the average squared error
is O(1/R)=O(t⁶). At the original centers G is bounded and the
smaller singular value vanishes, so both average bounds follow.
The ambient two-by-three row matrix has the same pair of singular
values as the tangent matrix, by its row Gram.

In the few-center case ∫|{u₁,u₂}| ≤ C t². On each w-ball of
the grid choose a point as in that case of the lower-bound proof.
These balls have bounded overlap and their count is comparable
to w⁻². At the chosen points the average s² is at most C t² by
the determinant bound and the average G² is bounded by the
mean oscillation estimates there. By disk Poincaré, (5) and
‖∇uᵢ−∇hᵢ‖₂ ≤ C w, the sum of squared differences between the
chosen point gradients and the grid gradients is O(1). Compare
both to the average of ∇uᵢ on the respective ball, then sum
with bounded overlap and divide by the common area. The average
squared error O(w²) is smaller than the required scale. This
gives type II.

### A continuous choice of packets

Use all subsets of these types, a finite family for each N.
Give each a continuous nonnegative weight
max(0,2C−max(average Gₐ²,average sₐ²/b²)), normalized so that
the weights sum to one. The denominator is positive by existence.
Distribute each weight equally over its centers, keeping the
types separate. Denote the resulting center masses by mₐ for
each type. Across both types they sum to one. In each type
mₐ ≤ 1/R and

    Σ mₐ Gₐ² ≤ 2C,          Σ mₐ sₐ² ≤ 2C b².

At each center and type further split mₐ among three directions,
two parallel to the individual rows g₁,g₂ and one fixed unit
tangent direction. Give these respective weights proportional to

    (|g₁|−Gₐ/3)₊,     (|g₂|−Gₐ/3)₊,     (b−Gₐ)₊.

At least one is positive. When a row vanishes its normalized
direction can be arbitrary because its weight vanishes. For
every active direction ξ the oriented products of ξ with both
rows are bounded by C(sₐ+b). Indeed for a row direction the
nonzero product has size |det(g₁,g₂)|/|gᵢ| ≤ 3sₐ using the
larger singular value ≤ Gₐ, and the fixed direction is active
only if Gₐ < b.

Give every one of the six choices at each center its own fixed
disjoint disk of radius c w inside distance w/20 of the center,
for a sufficiently small absolute c. Transport the chosen
direction to the disk center. As c is fixed, ckw tends to
infinity for both types. For a slot of resulting mass m put a
packet of amplitude A=√m/w, frequency k of its type
and cutoff at this disk scale, writing p_slot for the summand
as in the lower-bound proof. Zero mass gives a zero summand.
For fixed N the summands are continuous in T in every smooth
norm. At a vanishing row this follows from the vanishing
amplitude and uniform bounds over unit directions.

Sum the two types at **vorticity** scale by setting

    p = Σ p_slot/k²,      f=−Δp,      W=i T_f,      v=W/‖W‖,

where k is taken separately for each summand and T_f denotes
the spin quantization. We have ‖f‖₂ ≍ 1. Indeed each summand
after applying −Δ/k² has squared L² norm comparable to A²w²=m
by the packet estimates (integrate by parts against p_slot
for the lower bound), and supports are disjoint. Also
‖∇f‖₂ ≤ C t⁻¹⁰=o(√N). Thus ‖W‖ ≥ c √N by the same harmonic
cutoff and norm ratio. The normalization preserves continuity.

The response estimates follow from these uniform bounds.

    ‖p‖∞ ≤ C t¹⁶,       ‖f‖∞ ≤ C t⁻⁴,       ‖∇f‖∞ ≤ C t⁻¹⁴,
    ‖{hᵢ,f}‖₂ ≤ C t⁻⁷.

For the first line use A≤1/(w√R) in each type. For the second,
replacing ∇hᵢ by the smoothed gradients at grid points costs
O(w) in L² by (5) with bounded overlap, thus O(t⁻¹⁴ w)=O(t⁻⁷)
after the sup derivative bound. For each type the leading term
with the grid gradients costs at most

    C k (Σ mₐ (sₐ²+b²+w²Gₐ²))^(1/2) ≤ C k(b+w) ≤ C t⁻⁷,

including O(w) direction and position errors. The cutoff
term costs C(Σ mₐ Gₐ²)^(1/2)/w ≤ C t⁻⁷. Applying the same
commutator and high-stream estimates now gives

    ‖J(tᵢ)v‖/M ≤ C(N^(−3/2)(t⁻⁷+t⁻⁴)+N⁻² t⁻¹⁴+t¹⁶/√N)
                  ≤ C N^(−55/46).

Here ‖L⁻¹v‖op ≤ C t¹⁶/√N since the inverse removes only the
constant component of p. This completes the continuous selection.

### A self-consistent transcript

Write the two offset rules as A(y), B(y,z) where y is the
baseline answer and z the next answer. First suppose both are
continuous on their full answer spaces and take values in the
allowed ball. Let δ=c N^(55/46) ε/M and define

    y(T)=δ²Q(v(T)),        a(T)=A(y(T)),
    z(T)=y(T)+Q(a(T)),    Φ(T)=(a(T),B(y(T),z(T))).

By Brouwer's theorem this continuous self-map of a product of
two finite-dimensional closed balls has a fixed point T. On the
states ±δv(T) give the midpoint answer y(T)+Q(d) at each
d=0,t₁,t₂. The offset rules follow the selected pair by the
fixed-point equation and the required errors are ≤ε for small
enough absolute c. One reconstruction error is at least δ.
For rules defined everywhere it even suffices that
y ↦ (A(y),B(y,y+Q(A(y)))) be continuous on the compact set of
values y(T). Only that composite appears in Φ.

It also suffices that the rules be continuous only on reachable
noisy transcripts. For this argument restrict inputs W to the
sphere ‖W‖=δ. The reachable first answers are compact as the
continuous image of that sphere times the closed ε-noise ball.
The reachable first two answers are compact by the same argument
and continuity of A there. Extend each rule from its compact
domain by the Tietze extension theorem in real coordinates,
then project onto the closed budget ball. At a fixed point for
the extensions, y(T) is an exact attainable first answer for
both states, and z(T) is attainable under the original A by
the response estimate. Thus both rules coincide with their
extensions along the constructed transcript. The conclusion
holds without a continuity assumption on the final decoder.

## Verification

Run `python3 -B checks/verify_sphere_adaptive.py` with SymPy.
The checker derives the phase residual in axial coordinates
and tests polynomial surrogates for oscillating functions using
the [exact coherent integrals](../checks/verify_sphere_two_probes.py).
For N=4,…,10 it checks that axial factors commute, the transverse
product correction can be nonzero, and the Casimir, residual and
midpoint formulas agree for nonstationary physical states. It
also checks both regimes' exponents and 625 integer pairs of
gradient rows, including vanishing and collinear cases. These
are exact checks of identities and finite examples. The uniform
estimates and topological argument are written proofs.
