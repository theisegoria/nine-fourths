# Full torus differential rank at every larger size

For [#202](https://github.com/todd866/nine-fourths/issues/202), the
maximum rank of the **single-state** map Q(W) = [L⁻¹W,W] is N²−1
over both the real skew-Hermitian and complex traceless spaces for

* the centred symbol at every N ≥ 4,
* the double commutator at every N ≥ 5.

Thus both complex maps are dominant with generically finite fibres
and both real images have interior. This does not prove real
surjectivity. The exceptional double commutator at N = 4 has
[rank 14](TORUS_FOUR_FIBRE.md). See [the small ranks](FIELD_JACOBIAN.md)
for the two-shell obstruction at N = 2,3.

## Eliminating the off-diagonal directions

Use the [torus convention](https://github.com/todd866/workshop/blob/dd89ff7b1537c5123b92a3b954649188736da953/note/note.tex#L115-L125)
and put f(X) = −[X,LX] = Q(iLX). Work first over the complex numbers.
Normalize s(1) = 1 by dividing L by its first weight, which only
rescales f. Write E(a,b) = UᵃVᵇ and λ(a,b) = s(a)+s(b).
The differential at E(a,b) sends E(c,d) to E(a+c,b+d) times

    C((a,b),(c,d)) = (λ(a,b)−λ(c,d))(q^(−bc)−q^(−da)).

Split the space into traceless diagonals and all other bands.
For a generic traceless diagonal D the second block M of Df(D)
is invertible by [the band argument](TORUS_DIAGONAL.md).
The other three blocks vanish. Choose t coprime to N with
2 ≤ t < N/2. Set u = (0,t), v = (1,−t), Z = E(u)+E(v).
At D + εZ the differential has blocks

    [ 0    εB     ]
    [ εA   M + εK ]

where A, B, K come from Df(Z). It suffices to show BM⁻¹A is
invertible. The Schur complement divided by −ε² then has an
invertible limit.

Only bands ±t enter M⁻¹ between A and B. We can therefore test
this rational determinant at D = U, where those two blocks are
invertible since s(t) > 1. Even if M is singular elsewhere at U,
nonvanishing of the restricted determinant and generic invertibility
of M hold simultaneously on a nonempty Zariski open set of D.

## Two paths back to the diagonal

At U each inverse shifts the first index back by one. From (j,0),
1 ≤ j < N, the two intermediate labels after inversion are
l = (j−1,t) and r = (j,−t). Returning to the diagonal requires
opposite bands, and each path returns to (j,0). Write d = (1,0)
and J = (j,0). Multiplying the diagonal coefficient by the nonzero
denominator C(d,l) C(d,r) gives

    C(u,J) C(v,l) C(d,r) + C(v,J) C(u,r) C(d,l).

Set x = s(j), y = s(j−1), b = s(t). Substitution gives

    −(1−qᵗ) q^(t(j−1)) (1−q^(−tj))² b P,
    P = (x−b)(x−y) − y + 1 − b.

Indeed, after removing the phase including the minus sign the
two terms are (b−x)(1−y)(1−x−b) and (1+b−x)x(1−y−b).
Their sum is bP. Coprimality handles all phase factors.

## Uniform nonvanishing for N ≥ 61

Take t the least integer ≥ 2 coprime to N. We have t ≤ N/12.
The script checks 61 through 210. For larger N this is immediate
if t ≤ 11. Otherwise t is prime and N is divisible by all smaller
primes. Their product starts at 2310 for t = 13 and exceeds 12t
thereafter by induction, since the next prime is less than 2t
by Bertrand's postulate.

Put m = floor(N/2) and Δₖ = s(k)−s(k−1) for 1 ≤ k ≤ m.
For both symbols

    s(k) ≤ k²,    Δₖ ≥ 1,    Δₖ ≥ (4/5)(2k−1) for k ≤ 2t.

For centred squares this is immediate. For the other symbol put
h = π/N. Then s(k) = sin²(kh)/sin²(h) and
Δₖ = sin((2k−1)h)/sin(h). Use |sin(kh)| ≤ k sin(h),
and for the last bound use concavity on [0,π/3], where
sin(z) ≥ (3√3/(2π))z. Also b/s(2t) ≤ 1/3 by the double-angle
formula and th ≤ π/12, or directly for squares.

* For j = k ≤ m, P = (x−b+1)Δₖ−x+1−b.
  For k ≤ t use the original formula (x−b)Δₖ−y+1−b < 0.
  For t < k ≤ 2t we have b ≤ x−Δₖ, hence
  P ≥ Δₖ²+2Δₖ−2k²+1 > 0 since Δₖ+1 > √2 k.
  For k > 2t, b ≤ x/3. If Δₖ ≥ 2 then P > 0 directly.
  For the sine symbol at even N and k = m, Δₖ = 1, so
  P = 2−2b < 0. At odd N and k = m, Δₖ = 2 cos(h) < 2.
  Here b/x ≤ sin²(π/12)/cos²(h/2) < 1/5 and Δₖ > 3/2,
  giving P > 0. All remaining k > 2t have Δₖ ≥ 2 by
  sin(3h)/sin(h) = 3−4 sin²(h) > 2 or the square formula.
* For j = N−k with 1 ≤ k < m, put δ = Δₖ₊₁. Then
  P = (b−x−1)δ−x+1−b. It is negative when k ≥ t.
  Otherwise b ≥ x+δ, giving P ≥ (δ−1)²−2k².
  This is positive for k ≥ 2 since δ−1 ≥ (8k−1)/5 > √2 k.
  For k = 1 use δ ≥ 3−4 sin²(h) > 5/2 for the sine symbol
  or δ = 3 for squares.
* For odd N the remaining j = m+1 has x = y and P = 1−x−b < 0.

## Finite certificates and consequences

Run `python3 -B checks/verify_torus_dominance.py` with SymPy.
For sizes through 60 it uses the same least coprime t and checks
the cleared two-path numerator directly, except at centred 4,6
and double 6,9,12,18. For those cases it instead eliminates the
**entire** differential at the sparse Hermitian point below.
The script prints the prime, root and rank. It uses unnormalized
weights throughout, restoring s(1) in the homogeneous identity.
A primitive Nth root modulo a prime not dividing N gives a reduction
of the cyclotomic integers. Nonzero reductions certify nonzero
numerators or determinants in characteristic zero. No upper bound
is inferred from a failed modular test.

Finally iL identifies Hermitian traceless inputs with skew-Hermitian
vorticities. A nonzero complex determinant polynomial cannot vanish
on the whole real form. The inverse function theorem gives real
interior and complex dominance. Equal dimensions give generic fibre
dimension zero over the complex numbers. The proof gives neither a
global inversion algorithm nor a count of real roots.

## Regular points with at most eight modes

For each size and symbol covered above we can take a regular Hermitian
X supported on four labels and their negatives. Use the ordered list

    (1,0), (2,0), (0,t), (1,−t),

where t is the least integer ≥ 2 coprime to N, except take t = 1
at N = 4,6. Take X = Z₀ + Z₀* with Z₀ a complex linear combination
of those four modes. The vorticity iLX has the same support.

Indeed the earlier proof works with D restricted to the complex
span of U and U². For each nonzero band its determinant polynomial
is nonzero there by testing U or U², as in the diagonal note.
The two-path determinant test uses U itself. Thus the full Jacobian
determinant is nonzero somewhere in the four-mode complex span
whenever the two-path proof applies. Adding adjoints preserves
nonvanishing somewhere. The Hermitian real form spans this enlarged
space over the complex numbers, so its determinant polynomial in
the eight real parameters is nonzero. This concerns the full
differential at a sparse point. The variations need not be sparse.

For the six remaining cases the script certifies the Hermitian
point directly using coefficients

    1+2i, 3+5i, 7+11i, 13+17i.

It also checks these same coefficients for every covered case
through N = 12. The reduction sends a primitive lcm(N,4)th root
to the corresponding power of a primitive generator modulo p,
so the reductions of i and q are compatible. In particular the
coefficient of E(−a,−b) contributed by the adjoint of z E(a,b)
is conjugate(z) q^(−ab). Contributions add at self-opposite labels.

For arbitrary N one can search the integer grid 0 through N²−1
in each of the eight parameters, testing the full determinant in
the cyclotomic field. This terminates by polynomial interpolation
since its total degree is N²−1. A modular full rank certifies success
early. A modular failure alone cannot reject a point. We do not
assert the four displayed coefficients work for all N.

## A certified neighborhood with two inverse branches

Use the original unnormalized weights and Hilbert–Schmidt norms.
Given any such regular point X, let J = Df(X), choose a ≥ ‖J⁻¹‖,
β = 2‖L‖, ρ = 1/(4aβ) and η = ρ/(2a). For a traceless
skew-Hermitian perturbation e of norm at most η and sign σ = ±1,
start at h = 0 and iterate on traceless Hermitian matrices

    h ↦ σ J⁻¹(e − f(h)).

The commutator bound gives ‖f(h)‖ ≤ β‖h‖² and a Lipschitz bound
2βρ on the closed ρ-ball. Thus the update has norm at most 3ρ/4
there and contraction factor at most 1/2. Its unique fixed point
in that ball satisfies f(σX+h) = f(X)+e by quadratic expansion.
The two balls are disjoint since 1 ≤ a‖J‖ ≤ 2aβ‖X‖. The stream
error at any iterate is at most twice the next step length.
These local branches give no upper bound on other preimages.

At centred N = 4 the checker independently uses matrix entries.
The centred circulant has first row (3/2,−1,1/2,−1).
With B the matrix of vectorized Hermitian basis columns and
C their derivative images, it verifies R C = B exactly for
R = B(C* C)⁻¹ C* and ‖R‖_F < 1. Hence a = 1 works, β = 16,
ρ = 1/64 and η = 1/128. For e with entries i/256 at (0,1)
and (1,0) and zero elsewhere, three exact iterates on the positive
branch stay in the ball and strictly decrease the residual.
Convergence follows from the bound above.
