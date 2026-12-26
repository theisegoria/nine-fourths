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

## Reproduction

Run `python3 checks/verify_torus_sum.py` with SymPy from the Workshop
root. It checks the small determinants directly and separately tests
the mode coverage and cancellation through size 32. The all-size
conclusion uses the proof above.
