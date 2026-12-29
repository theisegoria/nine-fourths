# Two torus field values suffice for every target from size three

For [#202](https://github.com/todd866/nine-fourths/issues/202) and either
[torus symbol](https://github.com/todd866/workshop/blob/dd89ff7b1537c5123b92a3b954649188736da953/note/note.tex#L115-L125),
every traceless skew-Hermitian target at N ≥ 3 equals

    Q(W₁) + Q(W₂),    Q(W) = [L⁻¹W,W],

with both inputs traceless skew-Hermitian. This also holds over the
complexification. The summands can use independent states with no
orbit constraint. This is an additive inverse result. It does not
imply that one evaluation suffices or describe time evolution.

## Reduction to two steady streams

Write E(a,b) = UᵃVᵇ with UV = qVU and labels modulo N. Let S be the
first nonconstant shell spanned by E(±1,0), E(0,±1), and R the span
of all other nonconstant modes. Both are stable under adjoint. For
both symbols, and indeed any real even Fourier multiplier invertible
on traceless matrices with precisely S as one eigenspace of eigenvalue
λ, the operator L−λI maps R invertibly onto R. For the two symbols
this follows from strict increase of the one-index weight up to N/2.

In stream coordinates F(P) = Q(LP) = [P,LP]. For A,B in S both
fields vanish. The derivative of the sum at (A,B) on R × R has
the same range as

    (H,K) ↦ [A,H] + [B,K],

by absorbing L−λI into each variation. Full rank for even one complex
pair implies full rank for some real pair. In coordinates from real
skew-Hermitian bases, a nonzero polynomial minor cannot vanish on
all real tuples. In fact testing the grid 0 through N²−1 on the eight
real shell coordinates suffices by interpolation, since each entry
is linear. The submersion theorem then gives a neighbourhood of **zero**
in the real image. Any target can be scaled into that neighbourhood
by a positive factor, and dividing both inputs by its square root
restores the target. The same argument works over the complex numbers.

## All N ≥ 5

Start with A = U and B = V over the complex numbers. Commuting
E(a,b) with U on the left shifts the first index by one with factor
1−q⁻ᵇ. Commuting with V on the left shifts the second index by one
with factor q⁻ᵃ−1. For U this covers every output with second index
nonzero except (1,±1), since the input must be in R. For V it covers
every output with first index nonzero except (±1,1). Only (1,1)
is missed jointly.

Replace A by U + t U⁻¹. The input E(2,1) in the first slot now gives

    (1−q⁻¹) E(3,1) + t(1−q) E(1,1).

The second slot with E(3,0) supplies (q⁻³−1) E(3,1) independently
of t. Here 3 is neither zero nor ±1 modulo N. Thus the missing
direction is obtained by a linear combination for every t ≠ 0.
The projection onto all other coordinates remains onto for small t
by persistence of a nonzero minor at zero. Together these facts give
full rank. Equivalently one can append the constant column E(1,1)
to that minor before perturbing.

## Sizes three and four

Put A(a,b) = i(X+X*) with X = aU+bV. Take A(1,2) and A(3+i,4+3i).
The checker forms the two commutator blocks divided by i in matrix
entries. Within each block order R lexicographically by residues
0 through N−1, flatten outputs row by row and omit the final diagonal
entry. The following zero-based column selections have determinants

* N = 3, all eight columns, −3831624 i √3.
* N = 4, columns 0,1,2,3,4,5,7,8,9,11,12,13,14,16,18,
  −824633720832 (1+i).

At size three the construction is even linear in the target after
fixing the two shell components, because L is scalar on R so the
quadratic remainder vanishes. The [single-state rank bound](FIELD_JACOBIAN.md)
shows two are necessary in general there and for the size-four
double commutator. Indeed a polynomial map with everywhere deficient
derivative in characteristic zero has nondense algebraic image by
the Jacobian criterion. At size two no number suffices for the full
target. The first shell has dimension two and the remaining mode UV
brackets with it back into the first shell, so every sum misses UV.

## A fixed real pair and explicit inverse bound for N ≥ 5

The following construction avoids the grid search. Use unnormalized
Hilbert–Schmidt norms and the Euclidean product norm for a pair.
Put c = exp(iπ/(2N)) and take

    A = i(cU + conj(c)U⁻¹),    B = i(cV + conj(c)V⁻¹).

Call a residue outer if it is outside {0,1,−1}. First work over the
complex numbers in the orthonormal basis E(a,b)/√N. For fixed b,
the A commutator acts in the a coordinate as

    i c (1−q⁻ᵇ) shift(+1) + i conj(c) (1−qᵇ) shift(−1).

For fixed a the B commutator similarly shifts b, with factors
q⁻ᵃ−1 and qᵃ−1 in place of 1−q⁻ᵇ and 1−qᵇ. If the fixed label is
outer, the entire input line lies in R. Each line is invertible
with inverse norm at most

    C = 1/(4 sin(π/N) sin(π/(2N))).

Indeed the cyclic shift is unitarily diagonalizable with eigenvalues
qʲ. The absolute eigenvalues of the first commutator are
4 |sin(πb/N) sin((2j−b+1/2)π/N)|, and likewise for the second
with a replacing b. The half step keeps the second sine away from
zero. Thus we can solve every target supported on the outer lines:
assign all outer b to A, then the remaining outer a to B, padding
each assigned line with zeros. The split is orthogonal so the same
C bounds the joint inverse.

Eight inner modes remain. For ε,δ in {−1,1} use these input columns,
where the last column gives the only unwanted output.

| Target | Slot | Input | Spill |
|---|---|---|---|
| (ε,δ) | A | (2ε,δ) | (3ε,δ) |
| (0,δ) | A | (1,δ) | (2,δ) |
| (ε,0) | B | (ε,1) | (ε,2) |

All inputs are distinct within each slot and lie in R. All spills
are outer, including at N = 5. Divide by the desired coefficient,
of modulus 2 sin(π/N). The resulting map from inner target to input
has norm D = 1/(2 sin(π/N)). Each spill coefficient now has modulus
one and at most three land in any row, so the spill operator has
norm at most √3 by Cauchy–Schwarz. Subtract the spill before the
outer solve. For a unit target the corrected outer norm is at most
2 by Cauchy–Schwarz on the inner and outer norms. The full right
inverse therefore has norm at most D + 2C. For skew-Hermitian targets
project each input to its skew-Hermitian part. This preserves the
answer because A,B are skew-Hermitian, preserves R and cannot
increase norms.

Finally divide both variations by L−λI on R, mode by mode. The
derivative of the sum now has a real right inverse J with

    ‖J‖ ≤ a = (D + 2C)/g,

where g is the least absolute spectral gap from λ on R. For the
centred symbol g = 1. For the double commutator g = 4 sin²(π/N),
since the weight at 2 is at least twice that at 1 for N ≥ 5.
Thus a grows at most quadratically and quartically respectively.
This is a bound in stream coordinates.

## Iterating to an arbitrary real target

Write G(H) = F(H₁)+F(H₂) for a pair of stream corrections. With
β = 2‖L‖ (operator norm for Hilbert–Schmidt input), the commutator
inequality and Cauchy–Schwarz give

    ‖G(H)‖ ≤ β‖H‖²,
    ‖G(H)−G(K)‖ ≤ β(‖H‖+‖K‖)‖H−K‖.

For a target T take ρ = 1/(4aβ) and positive r with
r² ≥ 2a‖T‖/ρ. Starting at H = 0, iterate

    H ↦ J(T/r² − G(H)).

This maps the closed ρ-ball to the 3ρ/4-ball and contracts by at
most 1/2. The correction error is bounded by twice the norm of
the next step. At the limit, applying L separately to the two
streams r((A,B)+H) gives vorticities with field sum T, by the
exact quadratic expansion. The stream error bound scales by r.
The selected branch is unique within the ball in the range of J.
No uniqueness among all pairs is implied.

## Reproduction

Run `python3 checks/verify_torus_sum.py` with SymPy from the Workshop
root. It checks the small determinants directly and separately tests
the mode coverage and cancellation through size 32. It also checks the real-pair routing exactly and tests
the line inverses numerically at sizes 5 through 32. The all-size
conclusion uses the proof above.

With NumPy installed, add `--iterate` for an independent dense
pseudoinverse test of the contraction at sizes 5–8 for both symbols.
This uses the least-norm inverse, whose norm cannot exceed the bound
proved by construction. It checks five iterations on one seeded real
target per size with relative residual below 10⁻⁸. These floating-point
checks are diagnostics. Evaluating the field at large steady streams
can lose precision through cancellation.
