# A stability check for noisy local trace measurements

**Result.** Write $N=n^3$ and let $M=\sum_s\sqrt{a_s b_s c_s}$, using each
sensor's three input dimensions.
With calibration variance floor $v>0$, the relative mean squared error
of an additive reader is at least $vN/(M+vN)$. Equality forces aligned
product subspaces and a balanced sum of their projectors. A near
optimizer has a quantitative alignment bound. See [the flux
construction](TRACE_FLUX.md) for sharpness with one probe per input.

## Readout model

X,Y,Z are independent real n by n
matrices with independent standard Gaussian entries. The target is
T = tr(XYZ), with N = E T² = n³ for n ≥ 1. Each of finitely many
sensors returns an arbitrary square-integrable real f_s of fixed linear
measurements on the three inputs separately. Write A_s,B_s,C_s for
the three measurement subspaces, with Frobenius-orthogonal projections
P,Q,R and dimensions a,b,c. The reader adds (1+ξ_s) f_s across sensors.
The vector ξ is independent of the inputs, centered, with covariance
V ≥ v I, v>0. The same arguments allow conditional mean zero and
conditional covariance at least v I given the inputs.

## Exact gap

Set

    u_s = E[T | P X, Q Y, R Z] = tr((P X)(Q Y)(R Z)) ,
    q_s = E u_s² ,       m_s = √(abc) ,       M = Σ m_s ,
    t = N/(M+vN) ,       λ = M/(M+vN) ,       f = Σ f_s .

The conditional expectation holds by Gaussian orthogonal independence
and trilinearity, with no restriction on the local processing. The
squared-error risk ℛ admits the identity

    ℛ = v N²/(M+vN)
      + ‖f−λT‖²
      + v Σ ‖f_s−t u_s‖²
      + v t² Σ(m_s−q_s)
      + E [ (f_s)ᵀ(V−vI)(f_s) ] ,                             (1)

where the function norms are in L². Expand the squares using λ+v t=1
and ⟨f_s,T⟩=⟨f_s,u_s⟩. In particular the lower bound for
ℛ/N is correct once q_s≤m_s is proved. Equation (1) also gives the
separate deficits necessary to approach equality. When M=0 the optimum
is the zero estimator. If v=0 the shrinkage and stability conclusion
need not hold, even though ℛ≥0.

### The single-sensor bound has prior art

Realign P by grouping its row indices and its column indices,

    P̃_{ii',jj'} = P_{ij,i'j'} .

Since the conditional expectation is an orthogonal projection,

    q_s = E[T u_s] = tr(P̃ Q̃ R̃) ≤ ‖P̃‖_F ‖Q̃‖_F ‖R̃‖_F = √(abc).

Indeed expand T as Σ X_{ij} Y_{jk} Z_{ki} and use independent copies
of the summed indices in u_s. For the last estimate use Frobenius
Cauchy–Schwarz and the matrix norm product inequality. Also

    q_s ≤ min{n a, n b, n c, ab, bc, ca} .

Projecting only X retains squared norm n a. Projecting only X and Y,
expand in orthonormal bases of A and B and bound each matrix product's
squared Frobenius norm by one. The other cases follow by cycling.

The triangle bound is an instance of the **quantum Finner inequality**
of [Renou et al., Theorem 2](https://arxiv.org/pdf/1901.08287#page=3).
The unit tensor of T is three independent dimension-n maximally entangled
pairs on a triangle after permuting indices. Measuring P,Q,R gives joint
probability q_s/n³ and marginals a/n²,b/n²,c/n². The square root of
the marginal product therefore gives exactly the bound above. For
networks with bipartite sources see
[Boreiri, Brunner and Sekatski, Theorem 3](https://arxiv.org/pdf/2501.14027v1#page=3)
on exact saturation. The published paper also lists approximate Finner
rigidity in [Supplemental Material, Section IV](https://link.aps.org/supplemental/10.1103/bqwm-ll5y).
Here we give a direct quantitative argument for the real,
maximally entangled, three-projector setting. No priority claim
or comparison of optimal constants is made.

## Relative near equality forces shared product subspaces

Write a hat on a nonzero projector for normalization in Frobenius norm.
If m_s>0 and q_s≥(1−ε)m_s, there are nonzero real orthogonal
projectors I,J,K on ℝⁿ such that

    max{ ‖P̂−Î⊗Ĵ‖_F, ‖Q̂−Ĵ⊗K̂‖_F, ‖R̂−K̂⊗Î‖_F } ≤ 8√ε .      (2)

These are shared subspaces of the original index spaces. In matrix
language I⊗J denotes the map X ↦ I X J. The ranks of these approximate
product subspaces may differ from the sensor dimensions. If we write
i,j,k for the three projector ranks and d(x,y)=1−min(x,y)/max(x,y),
then

    max{d(a,ij), d(b,jk), d(c,ki)} ≤ 64 ε .                    (3)

For any two normalized projectors of ranks x,y their overlap is at most
√(min(x,y)/max(x,y)). Thus (3) follows from (2). In particular the
single-sensor inequality is strict if the equations a=ij,b=jk,c=ki
have no solution in positive integers at most n. One may subtract from
m_s the explicit penalty m_s/64 times the minimum left side of (3)
over those i,j,k. This penalty can be combined with the other bounds
above by taking the smallest upper bound.

### Proof

It suffices to consider 0≤ε≤1/10. For larger ε any three nonzero
projectors work in (2), since the distance of normalized positive
operators is at most √2. Let X₀,Y₀,Z₀ be the realignments of P̂,Q̂,R̂.
They have unit Frobenius norm. From tr(X₀Y₀Z₀)≥1−ε each of their
top singular values is at least 1−ε by cycling and using the operator
norm on that factor. The leading singular direction is simple because
2(1−ε)²>1. For X₀ write its left and right unit vectors as matrices
U,V with squared Frobenius norm one.

**Positivity.** We may take U,V positive semidefinite. Indeed the
realignment X₀ sends a matrix H to a sum of matrices L H Lᵀ with real L,
up to an overall positive factor. Use P=Σ vec(L) vec(L)ᵀ in an
orthonormal basis of its range. Thus it preserves adjoints and positivity
over complex matrices. In optimizing the norm ratio one can use a
Hermitian input because the squared norms split additively between
Hermitian and skew-Hermitian parts, including after applying the map.
Writing a Hermitian input as H₊−H₋ with orthogonal positive parts,
replacing the difference by H₊+H₋ preserves its norm and cannot reduce
the output norm. The image parts are positive with nonnegative overlap.
This gives a nonzero positive top right singular vector. Its entrywise
conjugate is also such a vector and averaging gives a nonzero real
positive vector, since the trace is positive and the top singular
subspace is linear. Normalize it and take the normalized image for U.

**Rounding.** Write ρ for the top singular value. Then

    ‖P̂−U⊗V‖_F² = 2(1−ρ) ≤ 2ε .

Let x_i,y_j be the eigenvalues of U,V, nonnegative and of unit ℓ²
norm. Put w_{ij}=√a x_i y_j. A nearest unrestricted orthogonal
projection to √a U⊗V is obtained by rounding each eigenvalue to zero
or one. To see it, expand the squared distance in the eigenbasis and
use that diagonal entries of a projector lie in [0,1]. Hence

    Σ_{i,j} min{ w_{ij}², (1−w_{ij})² } ≤ 2a ε .

For positive y_j divide the j-th inner sum by a y_j² and average with
weights y_j². For some j the resulting value is at most 2ε. Therefore
for a diagonal projector I in the eigenbasis of U,

    ‖U−I/(√a y_j)‖_F² ≤ 2ε .

I cannot vanish. Projecting U onto the line of I gives
1−⟨U,Î⟩²≤2ε and positivity gives ‖U−Î‖_F ≤ 2√ε.
The same reasoning applies independently to every leading factor.

**Alignment.** Let U' be the unit positive left factor of Y₀ and σ
its top singular value. Since ‖X₀Y₀‖_F≥1−ε,

    (1−ε)² ≤ tr((X₀ᵀX₀)(Y₀Y₀ᵀ))
             ≤ 1 − ρ²σ² (1−⟨V,U'⟩²) .

For the upper bound expand each positive trace-one matrix as a convex
combination of its eigenprojectors. Every overlap is at most one,
and the leading pair has overlap ⟨V,U'⟩². Since ⟨V,U'⟩≥0,

    ‖V−U'‖_F ≤ 2√ε/(1−ε)² .

Choose I,J,K by rounding only the left factors of X₀,Y₀,Z₀. The
triangle inequality for P̂ now gives an error at most

    (√2 + 2 + 2/(1−ε)² + 2) √ε ≤ 8√ε .

Cycling proves (2). The power 1/2 is optimal. In size two take P
to be the rank-one projection onto
√(1−ε) e₁⊗e₁ + √ε e₂⊗e₂ and Q,R both the rank-one projection
onto e₁⊗e₁. Then q_s=1−ε and m_s=1. Any rank-one product
projection has overlap at most 1−ε with P by the largest singular
value of the displayed vector reshaped as a matrix. A product projector
of higher rank has normalized overlap at most 1/√2. For ε≤1/10 this
proves a minimum distance of √(2ε), attained at e₁⊗e₁.

### Passing from risk to geometry

Let Δ_s be the minimum of the maximum in (2) over all I,J,K. With
zero-dimensional sensors omitted from the weighted sum, (1) implies

    ℛ/N ≥ vN/(M+vN) + v t²/(64 N) Σ_s m_s Δ_s² .               (4)

If the risk is at most 1+η times the baseline, the weighted mean
of Δ_s² is at most 64 η/λ where λ=M/(M+vN) and M>0. Near equality
therefore has geometric force when the baseline explains a nonvanishing
fraction λ. A noise level so high that λ approaches zero weakens this
conclusion, as it must.

## Exact minimizers need a balanced covering

Suppose V=vI and M>0. Equality holds exactly when every positive-budget
sensor has the aligned product form of (2) at zero error, uses
f_s=t u_s, every zero-budget sensor uses zero, and

    Σ_s I_s ⊗ J_s ⊗ K_s = (M/N) Id_{ℝⁿ⊗ℝⁿ⊗ℝⁿ} .              (5)

Indeed q_s=m_s forces those projectors, and (1) requires
Σ u_s=(M/N) T. To see (5), identify the coefficients of trilinear
polynomials in X,Y,Z with matrices on the three index spaces by
sending the coefficient of X_{ab} Y_{cd} Z_{ef} to the entry with
row (f,b,d) and column (a,c,e). This rearrangement maps T to the
identity. For a product sensor the coefficient of that monomial in
u_s is I_{fa} J_{bc} K_{de}, giving precisely (5). Conversely these
conditions kill every deficit in (1). For conditional V ≥ vI one also needs
(V−vI)(f_s)=0 almost surely.

Partitions into coordinate blocks, with equal replication, satisfy (5).
An orthogonal tiling is unnecessary. For n=2 take I_s to be the
line projectors at angles 0, π/3, 2π/3, and J_s=K_s=Id.
Their sum on the first leg is (3/2) Id, giving a nonintegral redundancy
M/N=3/2. Each sensor has dimensions (2,4,2). This demonstrates why
geometry inside each sensor and balance across sensors are separate.

## A refinement for a fixed placement

For V=vI no local nonlinearity beyond the trilinear Gaussian component
is needed to minimize the risk. In the Euclidean space of coefficient
arrays put H_s=P_s⊗Q_s⊗R_s, H=Σ H_s, and write τ for the tensor of T.
The minimizer and normalized optimum are

    f_s ↔ H_s (H+v Id)^(−1) τ ,
    ℛ_min/N = (v/N) ⟨τ,(H+v Id)^(−1) τ⟩ .

Indeed orthogonal projection onto the trilinear component preserves
the local subspace because the conditional expectation of each monomial
uses just the projected entries. Components outside it increase the
objective by nonnegative squared norms. In the remaining finite space
the first-order equations for the constrained least-squares problem are
H_s(Σ f_j−τ)+v f_s=0. The displayed solution is unique by strict
convexity. Substituting it proves the optimum. The same expression
lower bounds the risk for V≥vI.

With d=M/N this gives the exact split

    ℛ_min/N − v/(d+v)
       = v / [N(d+v)²] · [ Σ(m_s−q_s)
           + ‖(H+v Id)^(−1/2) (H−d Id) τ‖² ] .

This follows by expanding the scalar identity for 1/(x+v) around
x=d on the spectral decomposition of H. For product sensors the second
term controls the Frobenius imbalance in (5), with its square weighted
at least by 1/(v+number of sensors). For a concrete placement this can
be stronger than the count-only inequality.

## Independent checks and a boundary of the model

Run `python3 -B checks/verify_record_rigidity.py`. The script
checks 48 randomized triples of rational projectors, 21 sharp perturbations,
a nonintegral tight frame, and eight complete small risk and spectral
identities over the rationals. The companion `lean/core/RecordNoise.lean`
addresses the finite integer-coordinate triangle estimate and the
variance identity after clearing denominators. Gaussian projection
and the stability argument above are separate mathematical proofs.

The reader must sum contributions with fixed linear coefficients
(absorb these into the functions). Allowing nonlinear decoding after
the random multipliers can defeat even the positive covariance floor.
For example let each independent gain be 1 ± a with equal probabilities,
0 < a < 1. Encode a real local value by a known bijection onto
(1,1+η), with (1−a)(1+η)<1+a. The two gain-scaled intervals are
disjoint. With exact real observations, a nonlinear reader can recover
the gain, undo it and the encoding, and sum the original local values.
This concerns ideal arithmetic and a two-atom noise law.
