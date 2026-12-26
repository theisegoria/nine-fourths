# At least 100 real preimages for the centred size-four torus

For [#202](https://github.com/todd866/nine-fourths/issues/202), one open
set of targets has at least **100 distinct regular real preimages**
under a single evaluation of Q(W) = [L⁻¹W,W]. There are at least
50 even after identifying W with −W. The same lower bound of 100
holds for the generic complex degree. This is a lower bound only,
for the centred operator at N = 4. The double commutator at this
size has a [different rank and fibre structure](TORUS_FOUR_FIBRE.md).

## Target and coordinates

Follow the [clock and shift convention](https://github.com/todd866/workshop/blob/dd89ff7b1537c5123b92a3b954649188736da953/note/note.tex#L115-L125).
Write H(x) for a traceless Hermitian 4 by 4 matrix with real
coordinates x in the following order.

1. First three diagonal entries, with the fourth determined by trace.
2. Real parts of entries 10, 20, 21, 30, 31, 32 (zero-based).
3. Imaginary parts in that same order.

The vorticity is W = i L H(x). Define F by H(F(x)) = −2i Q(W).
The target in these coordinates is

    y = (20, −20, −12, −7, −12, −10, −18, 12, −7, −16, 2, 8, 12, −4, −16).

For **every** real e with ‖e‖∞ ≤ 10⁻⁸ the result applies to the
skew-Hermitian target i H(y+e)/2. The radius refers to these
coordinates. The preimages are unrestricted by any common spectrum
or orbit. One exact source at the center is
(1,−2,1,2,1,−2,1,0,−2,0,−1,2,−1,0,1).

## Certificate

Run `python3 -B checks/verify_torus_multiplicity.py` with SymPy from
the Workshop root. The companion [integer rows](../checks/torus_centres.txt)
give 50 rational centers c after division by 10¹². These were found
by exploratory Levenberg–Marquardt solves from 12,000 Gaussian starts
(NumPy default_rng seed 7, scale 2) and rounding. Replaying the
certificate requires neither the search nor floating-point arithmetic.

For the centred weights (0,1,4,1) the checker forms

    2L H = 6H + Σ_{g=U,V} (g² H g*² − 2g H g* − 2g* H g).

Indeed each summand together with 3H has multiplier
3 + (−1)ᵏ − 4 cos(πk/2) at frequency k. It computes
H(F(x)) = −i[(2L H(x)), H(x)] in matrix entries.
By polarization D F(x) h = F(x+h)−F(x)−F(h). Summing absolute
values of all ordered input coefficients for each output gives
the bound ‖D F(x) h‖∞ ≤ B ‖x‖∞ ‖h‖∞ with B = 160.
In particular ‖F(h)‖∞ ≤ B ‖h‖∞²/2.

At each c the checker verifies an exact inverse R of D F(c).
Set a = ‖R‖∞ (maximum absolute row sum), r = 1/(2aB). It checks

    ‖R(F(c)−y)‖∞ + a·10⁻⁸ < 3r/4.

Thus on the closed r-ball in h the update

    h ↦ R(y+e−F(c)−F(h))

maps strictly inside the ball, since the quadratic term contributes
at most aBr²/2 = r/4. The Lipschitz constant is at most aBr = 1/2.
The unique fixed point there solves F(c+h) = y+e. Its derivative
is invertible because ‖R D F(h)‖∞ ≤ 1/2, so the inverse branch
is regular. Evenness gives another ball at −c with the same radius.
All 4,950 pairs of signed centers have distance strictly greater
than the sum of their radii. The bijective linear change from x
to W therefore gives at least 100 distinct real solutions.

Finally the complexified map is dominant and generically finite
by [full rank](TORUS_DOMINANCE.md). Its generic fibre count holds
on a nonempty Zariski open set, which meets every real open ball
because a nonzero complex polynomial cannot vanish on such a ball.
This yields the generic complex lower bound without assuming the
specific central fibre is finite. No global real coverage follows.

## Distinct spectra and a single distinguishing acceleration

Throughout the same target ball the 100 certified solutions lie on
**100 distinct unitary orbits**. Even the cubic trace separates them.
Moreover the imaginary part of the (0,0) entry of W″ separates them.
Thus the instantaneous right hand side alone can conceal a difference
visible in its next derivative. These statements compare the certified
branches only.

Here are the exact bounds used by the checker. Put ε = 10⁻⁸.
For each signed center c shrink its certified radius to

    d = min(r, 2(‖R(F(c)−y)‖∞ + aε)).

This follows by summing the contraction steps from zero. Write
Z(x) = 2L H(x) = −2iW and let K be its matrix in the same real
coordinates, so H(Kx) = Z(x). We have ‖H(h)‖_F ≤ 6‖h‖∞
by counting entries (the last diagonal contributes at most 9
to the squared bound). The largest multiplier of 2L is 16.
Thus the Frobenius uncertainty in Z is at most D = 96d.

For z = Z(c) and S = ‖z‖_F², the cubic trace tr(Z³) differs
from tr(z³) by at most 6D(S+D²). Indeed the difference telescopes
into three terms bounded by D(√S+D)² each, by Frobenius
Cauchy–Schwarz and submultiplicativity. The checker separates every
pair of these intervals by more than 150. In particular the spectra
of W differ. The [isospectral evolution](https://github.com/todd866/workshop/blob/dd89ff7b1537c5123b92a3b954649188736da953/note/note.tex#L92-L100)
preserves each such trace for all time.

Along that evolution, K x′ = F(x), because W = i H(Kx)/2.
Hence −2iW″ = H(DF(x) K⁻¹ F(x)). Set v = K⁻¹y and J = DF(c).
For each solution the coordinates on the right differ from Jv
by at most

    Bd ‖v‖∞ + (‖J‖∞ + Bd) ‖K⁻¹‖∞ ε

in infinity norm, by linearity of DF and the same B = 160.
The checker separates the first-coordinate intervals by more than
1/25, giving a gap greater than 1/50 for Im W″₀₀.
Both the cubic and acceleration comparisons use all 4,950 pairs.
The signs reverse under c ↦ −c.

## A second observation at positive time

Start two branches with **the same** velocity V(0) = Q(W(0)).
For every 0 < t ≤ 4·10⁻¹² their Im V₀₀(t) values differ by
more than t/100 in the stated time convention.

Indeed 2(S+D²) < 2000² on every box, so ‖W‖_F < 1000 throughout
by isospectrality. Also ‖V(0)‖_F ≤ 3‖y+e‖∞ < 63.
Since ‖L⁻¹‖ = 1 on traceless matrices, the Frobenius commutator
bound gives ‖DQ(W)‖ ≤ 4000 and ‖D²Q‖ ≤ 4. Gronwall bounds
‖V(t)‖_F by 63 exp(4000t) < 126 on this interval. Differentiating
V′ = DQ(W)V gives ‖V″‖_F ≤ C = 4·126² + 4000²·126.
Taylor's formula for the two scalar readings gives a gap greater
than t/50 − Ct² > t/100. This conservative time interval is a
mathematical separation guarantee. It gives no practical measurement
precision or uniqueness among unexamined solutions.
