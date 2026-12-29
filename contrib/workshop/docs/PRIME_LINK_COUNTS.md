# When does prime motion give Gaussian link counts?

For [the geometry question, item 5](https://github.com/todd866/nine-fourths/issues/414),
one explicit readout of the free motion has a sharp answer. A Gaussian
limit occurs exactly when no single oscillator retains a nonvanishing
fraction of the variance in any projection. Even with identity covariance,
the best metric error can decay as $m^{-1}$, $m^{-2}$, or faster. For
equal repetitions of a fixed tight frame, spherical designs determine
the exact order.

These are written proofs. Run `python3 -B checks/verify_prime_link_counts.py`
from the Workshop root for independent checks. The Lean references below
refer to Workshop `12ee25dc0340120aedd90e29d6cfc455306bcca3`.

## What moves and what is assumed

Use the angular flow and continuous time average from
[Whole.lean](../lean/dimensional-unification/DimensionalUnification/Whole.lean#L48-L56)
(`timeAvg` at line 178). In one finite row take distinct primes, arbitrary
starting phases and real $3\times2$ matrices. Set

    θₚ(t) = θₚ(0) + t log p     modulo 2π
    Z(t) = Σₚ Aₚ (cos θₚ(t), sin θₚ(t))ᵀ
    N_T(x) = T⁻¹ ∫₀ᵀ |Z(t)·x| dt,       N(x) = lim_{T→∞} N_T(x).

The linear readout of the fundamental harmonics and the interpretation
of its output as an exchange vector are assumptions. We use the full
vector, including its length, in
[linkCount](../lean/mathlib/Unification/RegistrationHeat/LinkCrofton.lean#L79).
The law is the image of uniform time measure on $[0,T]$. Sampling
uniformly in this parameter is a choice. It need not agree with the
timing of registrations. All vector norms are Euclidean.
The pairing with a three-dimensional
bivector and the physical identification of counts with areas are inputs.
No interaction law, Lorentz signature or gravitational field equation
follows here.

By [flow_uniform_haar](../lean/dimensional-unification/DimensionalUnification/Whole.lean#L377-L388),
the long-time law in each row is precisely the pushforward of independent
uniform phases, uniformly in the starting state. Indeed, a nonconstant
Fourier mode has frequency `log(a/b) ≠ 0` by unique factorization, hence
zero limiting average. Trigonometric approximation gives the continuous
case. No random initial phases are needed. Multiple gains at the same
prime must be combined, with their phase shifts, before testing the law.

## An if and only if test for the limiting law

Write $S=\tfrac12\sum_p A_p A_p^T$, the exact Haar covariance. Assume
along successive rows that $S\to S_*>0$ (positive definite). Discard
finitely many rows so that whitening is defined. For $x\ne0$ put

    σ² = xᵀSx,      rₚ = ‖Aₚᵀx‖/σ,      Mⱼ = Σₚ rₚʲ,      M₂ = 2,
    δ = maxₚ ‖S⁻¹ᐟ² Aₚ‖op = sup_{x≠0} maxₚ rₚ.

The normalized projection $X=Z\cdot x/\sigma$ under Haar has the law of
$\sum r_p\cos\theta_p$. Its characteristic function is
$\phi(t)=\prod_p J_0(r_pt)$ with

    J₀(z) = E exp(i z cos θ) = Σ_{j≥0} (−z²/4)ʲ/(j!)².

**Theorem.** The row laws converge to the centered Gaussian of covariance
$S_*$ if and only if $\delta\to0$.

Indeed, $\log J_0(z)=-z^2/4+O(z^4)$ near zero and
$M_4\le 2\delta^2$, giving the Gaussian characteristic function in
every fixed projection. For the converse,

    E X⁴ = 3 − (3/8) M₄,     E exp(tX) ≤ exp(t²/2).

The first identity uses the second and fourth cosine moments $1/2,3/8$.
The second follows termwise from the series for $J_0(it r_p)$. Thus
fourth moments converge under weak convergence. Testing the three
coordinate projections gives $\max_p\|A_p^T e_i\|\to0$ for each
$i$, hence the asserted operator bound by the Frobenius norm and
bounded inverse whitening.

When $\delta\to0$, bounded second moments also give uniform integrability
of lengths and equicontinuity of counts, so the counts converge uniformly
on bounded sets. By [LinkGaussian](../lean/mathlib/Unification/RegistrationHeat/LinkGaussian.lean#L117-L122)
and [its metric theorem](../lean/mathlib/Unification/RegistrationHeat/LinkGaussian.lean#L193-L198),
with $c=\sqrt{2/\pi}$, it is $c\sqrt{x^T S_*x}$ and the unique
metric is $c\,\operatorname{adj}(S_*)/\sqrt{\det S_*}$. Isotropy
was never required. The necessity statement concerns the **law**.
Absolute first moments by themselves do not identify a law.

## The first two corrections

Uniformly for all projections as $\delta\to0$, using the covariance
of the **current** row,

    N/(cσ)     = 1 + M₄/64 + M₆/192 − 15 M₄²/8192 + O(M₈),
    N²/(c²σ²)  = 1 + M₄/32 + M₆/96  −  7 M₄²/2048 + O(M₈).

Here and below the constants in these two estimates are absolute.
In particular the first excess over the Gaussian prediction is positive
and asymptotic to $M_4/64$ for the unsquared count.
Indeed $M_8\le\delta^2 M_6\le\delta^4 M_4$ and $M_4\le2\delta^2$.

**Proof.** The elementary identity
$\int_0^\infty (1-\cos u)u^{-2}du=\pi/2$ follows e.g. by inserting
$u^{-2}=\int_0^\infty s e^{-su}\,ds$ and using Tonelli. Apply it to
$X$ and to a standard Gaussian, then subtract to obtain

    N/(cσ) − 1 = c ∫₀^∞ (exp(−t²/2) − φ(t)) dt/t².

Near zero write $-\log J_0(z)=\sum_{j\ge1}a_j z^{2j}$. The series
for $J_0$ gives $J_0''+J_0'/z+J_0=0$, so

    a₁ = 1/4,    j² aⱼ = Σ_{i=1}^{j−1} i(j−i) aᵢ a_{j−i}   (j≥2).

All coefficients are positive, with $a_2=1/64$, $a_3=1/576$.
Fix a small positive $b<1$ strictly inside the log series disk. Up to
$t=b/\rho$, where $\rho=\max r_p$, write
$\phi=e^{-t^2/2}e^{-u}$ with

    u = a₂ M₄ t⁴ + a₃ M₆ t⁶ + O(M₈ t⁸),      0 ≤ u ≤ C M₄ t⁴.

Use $1-e^{-u}=u-u^2/2+O(u^3)$ for $u\ge0$. The discarded terms
inside the Gaussian factor are bounded by a constant times
$M_8(t^8+t^{10}+t^{12})$, since $M_4 M_6\le 2M_8$ and
$M_4^3\le4M_8$ by Hölder with weights $r_p^2/2$.

The rest of the integral is smaller than every power of $\rho$.
Indeed $|J_0(z)|\le\exp[-d\min(z^2,1)]$ for real $z$ and some
$d>0$, by the series near zero, strict inequality $|J_0(z)|<1$ for
$z\ne0$ and decay at infinity by the Riemann–Lebesgue lemma for the cosine
law's integrable density. For $t\ge b/\rho$ the sum of the minima
is at least $2b^2/\rho^2$. Integrate against $dt/t^2$. Gaussian
tails with any fixed polynomial obey the same conclusion, and
$\rho^8\le M_8$. Finally,
$c\int_0^\infty t^{2j-2} e^{-t^2/2}\,dt=(2j-3)!!$.
This gives the displayed coefficients, including the square term.

## Which errors can a different metric absorb?

Take a fixed multiset of $q$ unit vectors $v_i\in\mathbb R^3$ with
$\sum v_i v_i^T=(q/3)I$. Repeat each vector $m$ times, using a
different prime each time with cosine gain $\sqrt{6/(qm)}\,v_i$
and zero sine gain. Then $S=I$. Define on the unit sphere

    Fⱼ(x) = Σᵢ (vᵢ·x)^{2j},       Dₘ(x) = N(x)²/(2/π),
    Eₘ = inf_{H SPD} sup_{‖x‖=1} |Dₘ(x) − xᵀHx|.

This error concerns **squared counts divided by $2/\pi$**. Multiply
by $2/\pi$ for the original squared counts. All SPD forms are
legitimate competitors by
[areas_exist_iff](../lean/mathlib/Unification/RegistrationHeat/AreaMetric.lean#L140-L148).

**Design criterion.** Let $k\ge2$ be the first index with
$F_k$ nonconstant, and $\mathcal Q$ the restrictions of real
quadratic forms to the sphere. Then

    Eₘ = 2(2k−3)!! aₖ (6/q)ᵏ dist∞(Fₖ,𝒬) m^{1−k} + O(m^{−k}),

with strictly positive leading coefficient. In particular, for each
integer $s\ge1$, $E_m=O(m^{-s})$ **if and only if** the antipodal
multiset $\{\pm v_i\}$, with multiplicity, is a spherical $2s$-design.
The constants may depend on the fixed frame.

To see this, the spherical mean of $F_j$ is $q/(2j+1)$, by
integrating one coordinate with density $1/2$ on $[-1,1]$.
Constancy through $s$ therefore matches all even polynomial moments
through degree $2s$ by comparing coefficients in $x$. Odd moments
vanish by antipodal symmetry. This is exactly the design condition.
Some $F_k$ must fail since $F_j(v_1)\ge1$ for every $j$.

For two unit vectors $x,y$, compare the integrals above.
Here $M_{2j}=m^{1-j}(6/q)^j F_j$. On the common series range
$0\le t\le b\sqrt{qm/6}$ the first difference of the two
log corrections $u_x-u_y$ equals

    aₖ (6/q)ᵏ m^{1−k} t^{2k} (Fₖ(x)−Fₖ(y)) + O(m^{−k} t^{2k+2}).

In $e^{-u_y}-e^{-u_x}$ this difference is multiplied by
$1+O(t^4/m)$ by the mean value theorem. The same tail proof using
$\sqrt{6/(qm)}$ in place of $\rho$ gives exponentially small
tails. Integrate and square, using $N/c=1+O(1/m)$, to obtain

    Dₘ(x) = Cₘ + 2(2k−3)!! aₖ (6/q)ᵏ m^{1−k} Fₖ(x) + O(m^{−k})

uniformly, with $C_m\to1$ independent of $x$ (fix $y$).
The distance to $\mathcal Q$ is 1-Lipschitz. A best fitting form
exists by finite dimensionality and is positive for large $m$
since $D_m\to1$ uniformly. Finally the homogeneous polynomial

    Fₖ(x) − q ‖x‖^{2k}/(2k+1)

is nonzero and harmonic. Apply the Laplacian and use
$F_{k-1}(x)=q\|x\|^{2k-2}/(2k-1)$. Its restriction has degree
$2k\ge4$ as a spherical harmonic, orthogonal to degrees 0 and 2
and hence to every quadratic. This proves the positive distance.

## Three frames

Each frame below is invariant as lines under signed permutations.
Averaging any candidate form over this group preserves positivity
and cannot increase worst error. The optimal scalar is the midpoint
of the range of $D_m$, so the error is half that range.

* **Axes.** One copy per coordinate axis gives $q=3$ and
  $M_4=(4/m)\sum x_i^4$. The sum ranges from $1/3$ to 1, so
  $E_m=1/(24m)+O(m^{-2})$.
* **Axes and body diagonals.** Take 8 copies per axis and 9 per
  unoriented cube body diagonal, all unit, giving $q=60$.
  Expansion gives $F_2=12$ and
  $F_3=28/3-8s_2+88s_3$ where $s_2,s_3$ are the elementary
  symmetric polynomials in $x_1^2,x_2^2,x_3^2$. On the simplex
  boundary the range is $[22/3,28/3]$. Subtracting two interior
  stationarity equations gives $(x_i^2-x_j^2)(8-88x_k^2)=0$
  for distinct indices. The only interior candidates up to permutation
  are $(1,1,1)/3$ and $(1,1,9)/11$ in squared coordinates.
  The full range is $[22/3,268/27]$. Since $M_6=F_3/(1000m^2)$,
  $E_m=7/(518400m^2)+O(m^{-3})$. Fitting a common scale matters.
  The error against the fixed Gaussian form still has order $1/m$.
* **Add face diagonals.** With 40 copies per axis, 32 per unoriented
  face diagonal and 27 per unoriented body diagonal, $q=420$.
  These are the classical 26-point Lebedev weights in integer line
  multiplicities. Direct expansion gives $F_2=84$, $F_3=60$
  and $F_4(e_1)=148/3\ne420/9$. Hence $E_m=\Theta(m^{-3})$.

## How long must one observe?

The preceding results take the continuous time limit **in each row**.
Here are sufficient joint limits without any assumption of mixing.
For a row of $n$ primes bounded by $P$, put $B=\sum r_p\le\sqrt{2n}$.
The Fourier coefficient absolute sum of the normalized projection
is $B$. In its $j$-th power every nonconstant frequency is
$\log(a/b)$ with $a,b\le P^j$, so has magnitude at least
$P^{-j}$. The discrepancy of the $j$-th moment is at most
$2(BP)^j/T$ by integrating each exponential. Since $n\le P$, if
$\log T/\log P\to\infty$, all fixed projection moments match
Haar asymptotically, uniformly over starts. The Gaussian criterion
still holds. Sufficiency uses Gaussian moment determinacy and
projection convergence. Necessity uses bounded sixth moments to
pass fourth moments to the limit. Second moments again give uniform
convergence of counts on bounded sets in the Gaussian case.

For a direct rate, for each integer $L\ge1$,

    |N_T(x) − N(x)|/σ ≤ (4B/π) [1/(2L+1) + (3P)^{2L}/T].

Indeed the Chebyshev expansion of $|z|$ on $[-1,1]$, obtained by
cosine integration, has constant $2/\pi$ and coefficients
$(4/\pi)(-1)^{j+1}/(4j^2-1)$ at degree $2j$.
The tail after $L$ terms has absolute sum
$2/[\pi(2L+1)]$. Substitute $X/B$, whose Fourier absolute sum is
one. The Chebyshev recurrence bounds that sum at degree $d$ by
$3^d$. Apply the frequency estimate to the retained terms and pay
the tail twice. For the frames, taking $L=m^k$ and
$T\ge(3P)^{2L}m^k$ preserves the leading minimax constant. This
is a conservative sufficient window, with no optimality claim.

Simply sending $T\to\infty$ can fail. For each $m$, choose
$3m$ primes whose logs lie in an interval of width $m^{-2}$.
Such bins exist arbitrarily far out since bounded occupancy in all
late bins of that width would make the sum of reciprocal primes
converge by geometric comparison. In the axes example take zero
initial phases and $T=m$. On this interval the first projection
differs from $\sqrt{2m}\cos(t\log p_0)$ by at most
$\sqrt{2m}/m$ using any one of the primes $p_0$.
Its average absolute value grows as $(2/\pi)\sqrt{2m}$ despite
the exact Haar covariance $I$ and $\delta\to0$.

## Provenance and checks

The phase argument is the usual Kronecker–Weyl averaging. The series
uses [the Bessel integral](https://dlmf.nist.gov/10.9.E1).
The design convention follows Delsarte, Goethals and Seidel,
*Spherical codes and designs* (1977). The third example uses
Lebedev's sphere quadrature, with its moments checked directly here.
The companion [script](../checks/verify_prime_link_counts.py) checks
the algebra with rationals, Fourier modes on a small prime row and the
Chebyshev estimate against a two-prime Haar count of $8/\pi^2$.
Its numerical two-direction regressions use a midpoint integral cut
off at 12. The proof supplies the uniform estimates and minimax limits.
No new Lean result is claimed.
