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
