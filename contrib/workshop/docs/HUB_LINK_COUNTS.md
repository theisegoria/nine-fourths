# Persistent clocks and exact Gaussian geometry

[The pair-energy calculation](PAIR_LINK_COUNTS.md) allows shared
clocks and proves a signed four-cycle criterion **assuming** small
individual gains. Can a Gaussian limit hide a single strong pair?
For a fixed number of influential clocks, the answer is no.
Can an exact limiting metric hide a non-Gaussian law? Even two
influential clocks suffice. Their limiting areas admit a sharp
test against every positive-definite metric.

These are written consequences of the centered pair-energy readout
for [the geometry question](https://github.com/todd866/nine-fourths/issues/414).
Use uniform continuous time in each row of the
[prime flow](../lean/dimensional-unification/DimensionalUnification/Whole.lean#L48-L56)
and [pair_energy](../lean/dimensional-unification/DimensionalUnification/Hangs/Alignment.lean#L66-L75)
at Workshop `12ee25dc0340120aedd90e29d6cfc455306bcca3`.
The gains, the subtraction of the mean, the readout and the physical
area interpretation remain assumptions. No clock interaction or
registration rule is derived. Run
`python3 -B checks/verify_hub_link_counts.py` from the Workshop root.

## A converse with finitely many hubs

In each finite simple graph the vertices are distinct primes,
the phases $\theta_i$ are independent uniform angles under the
long-time law and the edge gains $a_e$ are real three-vectors. Let

    Z = Σ_{ij edges} aᵢⱼ √2 cos(θⱼ−θᵢ),    S = Σₑ aₑ aₑᵀ → S_* > 0.

Choose at most a fixed number $h$ of vertices in each row as
**hubs**, depending only on the row. On the other vertices require

    max_{i outside hubs} Σ_{e incident to i} ‖S⁻¹ᐟ² aₑ‖² → 0.         (1)

The sum includes edges to hubs. A maximum over no vertices is zero.
There are no restrictions on the graph among the remaining vertices.
Write $c_e=x^T a_e/\sqrt{x^T S x}$ for a nonzero projection $x$ and
$C_4(x)$ for the sum of products of these four coefficients around
each simple unoriented four-cycle, counted once.

**Theorem.** Under (1), convergence in law to the centered Gaussian
of covariance $S_*$ is equivalent to **both** of the following.

* $\delta=\max_e\|S^{-1/2}a_e\|\to0$.
* $C_4(x)\to0$ at the 15 directions $(i,j,1)$ with $i,j$ nonnegative
  integers and $i+j\le4$.

The equivalence also holds for the [joint observation windows](PAIR_LINK_COUNTS.md#finite-observation-and-scope)
with $\log T/\log P\to\infty$ for largest prime $P$. The moment
comparison there is independent of the size of the gains after
projection normalization. Uniform bounds on all even moments and
Gaussian moment determinacy transfer Gaussian convergence in either
direction between the time-window and Haar laws.

Only the first condition's necessity needs proof, by the
[four-cycle theorem](PAIR_LINK_COUNTS.md#model-and-result).
We work projection by projection. The proof also gives a conditional
limit formula useful when the answer is non-Gaussian.

### Replacing the other clocks

Write $z_i=e^{i\theta_i}$ and $A_{ij}=c_{ij}/\sqrt2$, symmetric with
zero diagonal and zero on missing edges. The normalized projection
is $X=z^*Az$ and $\|A\|_F^2=1$. Split off the hubs first, padding with
isolated vertices if necessary, and write

    A = [ D  C  ]
        [ Cᵀ B  ].

Pass to a subsequence along which the fixed-size matrices $D,CC^T$
converge to $D_0,K$ and $\operatorname{tr} B^2\to v$. This is always
possible by boundedness. Write $u$ for the vector of hub phases
as complex units.

Replace all other $z_i$ one at a time by independent standard
circular complex Gaussians $g_i$ with $E|g_i|^2=1$. For fixed real
$s$ the characteristic function changes by $o(1)$. Indeed,
conditionally on the other variables, dependence on vertex $i$
is through $2\operatorname{Re}(\bar z_i b_i)$ with
$b_i=\sum_j A_{ij}z_j$, allowing previously replaced inputs in
that sum. The conditional moments through three agree, and the
fourth moments are at most $12|b_i|^4$. Independence and rotational
symmetry give $E|b_i|^4\le2d_i^2$, where $d_i=\sum_j A_{ij}^2$.
Taylor expansion through three therefore costs at most
$2|s|^4\sum_{\rm outside} d_i^2=o(1)$ in total by (1). Thus the
following Gaussian replacement has the same weak limit if one exists.

    Y = u*D u + 2 Re(u*C g) + g*B g.

### Why large eigenvalues cannot survive

Suppose $X$ tends to the standard normal. If an eigenvalue of $B$
tended to $\lambda\ne0$ along a further subsequence, condition on
the single corresponding complex Gaussian coordinate $g_1$ in an
orthonormal eigenbasis. Since $\operatorname{tr}B=0$ and the
hub mean is zero,

    E[Y | g₁] = λ₁ (|g₁|² − 1).

For any fixed $s$ with $s\lambda>1$, Jensen gives an infinite lower
bound for $E\exp(sY)$ eventually. To pass to the weak limit without
assuming convergence of exponential moments, use the convex functions

    f_R(y) = exp(sy)                           if sy ≤ R,
           = exp(R) (1 + sy − R)               otherwise.

These grow at most linearly for each fixed $R$. We have $EY^2=1$
by the same pairwise second-moment computation as for $X$.
Expectations of $f_R$ therefore pass to the limit, both for $Y$ and
for its conditional expectation. Letting $R\to\infty$ then contradicts
the finite Gaussian exponential moment, since $|g_1|^2$ is exponential
of mean one. Hence $\|B\|_{\rm op}\to0$.

### The remaining mixture

Whenever $\|B\|_{\rm op}\to0$ on this subsequence, the limiting law
is the mixture over $u$ of real Gaussians with

    M(u) = u*D₀ u,        V(u) = v + 2 u*K u.

Allow zero variance. Indeed in an eigenbasis of $B$ put $\beta=C^Tu$
in those coordinates. The conditional characteristic function after
centering by $u^*Du$ is

    Πⱼ exp(−isλⱼ)/(1−isλⱼ) · exp(−s² |βⱼ|²/(1−isλⱼ)),

where both factors belong to each term. This follows by integrating
the real and imaginary parts against the density
$\pi^{-1}e^{-|g_j|^2}$. Its logarithm differs from
$-s^2(\operatorname{tr} B^2/2+\|\beta\|^2)$ by at most
$O_s(\|B\|_{\rm op}(\operatorname{tr} B^2+\|\beta\|^2))$ by Taylor
expansion. Here $\|\beta\|^2\le h\|C\|_F^2$ and the trace of $B$
is zero. This proves the formula uniformly in the hub phases.

**Rigidity of this mixture.** If its law is standard normal, then
$M\equiv0$ and $V\equiv1$. The finite number of phases matters in
this step. For real $s$,

    E exp(F(s,u)) = 1,      F(s,u) = s M(u) − s²(1−V(u))/2.

In particular $V\le1$ by continuity, since otherwise the exponential
grows uniformly on an open set. Put $m(s)=\max_u F(s,u)$. Clearly
$m(s)\ge0$. Angular derivatives are bounded by $C(1+s^2)$, so a ball
of radius $c/(1+s^2)$ around a maximizing point has
$F\ge m(s)-1$ and measure at least $c'(1+s^2)^{-h}$. Consequently
$m(s)=O(\log(2+|s|))$.

In fact $m$ is bounded. In real and imaginary coordinates the
torus is algebraic and $F$ is polynomial. The graph of its maximum
is semialgebraic by [Tarski–Seidenberg, Coste, Theorem 2.6](https://perso.univ-rennes1.fr/michel.coste/polyens/SAG.pdf#page=29).
The defining formula says that some point attains the value and
all values are at most that large. A graph in the plane has no
interior, so every graph point is a zero of at least one of the
nonzero polynomials in its finite Boolean sign description.
Otherwise its signs persist in an open ball. Their product gives
a nonzero polynomial $P$ with $P(s,m(s))=0$. If $m$ were unbounded,
take a sequence with $m(s)\to\infty$, necessarily $|s|\to\infty$.
Divide by the highest power of $s$ in $P$. By the logarithmic bound
all lower terms vanish, leaving a nonzero polynomial in $m(s)$
tending to zero, impossible.

Thus the exponential is uniformly bounded. Where $V=1$, both signs
of $s$ force $M=0$. Elsewhere the exponential tends to zero as
$s\to+\infty$. Dominated convergence now forces $V=1$ almost surely,
hence everywhere by continuity, proving rigidity. This argument
uses polynomial dependence on finitely many circle coordinates.
It does not assert rigidity of arbitrary mean and variance mixtures.

By Fourier uniqueness $M\equiv0$ implies $D_0=0$, so every hub–hub
coefficient vanishes in the limit. Every subsequence admits this
argument. Test the three coordinate projections and use $S\to S_*>0$
to conclude that the largest whitened hub–hub gain vanishes. All
other gains vanish by (1). This proves the theorem.

## Four moments can still give a false positive

Keep one strong pair and use a disjoint equal-gain two-hub block
with $m$ leaves as in [the pair example](PAIR_LINK_COUNTS.md#two-hubs-with-the-same-covariance).
Give the strong pair gain $1/\sqrt2$ and each of the $2m$ other
edges gain $1/(2\sqrt m)$. This scalar projection has variance one.
In the limit it has the law

    cos α + √((1+cos β)/2) G

for independent uniform angles $\alpha,\beta$ and an independent
standard real normal $G$. It is symmetric. Its second and fourth
moments are 1 and 3, yet its sixth is $65/4$ instead of 15. The
negative fourth cumulant of the strong pair exactly cancels the
positive contribution of the shared clocks. Two further independent
coordinates can be supplied by disjoint equal-gain stars of variance
one. Then **every** projected fourth moment has the Gaussian limit.

## Metric test for a two-hub readout

Now take two hubs, no edge between them, and independent leaves
each linked to the hubs by real three-vectors $a_j,b_j$. Zero gains
are allowed. Require $\max_j(\|a_j\|+\|b_j\|)\to0$ and

    Σⱼ (aⱼ aⱼᵀ + bⱼ bⱼᵀ) → S > 0,
    Σⱼ (aⱼ bⱼᵀ + bⱼ aⱼᵀ) → R.

Condition on the hub difference $\Delta$. Each leaf sees a linear
combination of two cosines of the same uniform angle. The conditional
covariance sums to the first matrix plus the second times
$\cos\Delta$. Each summand is centered and uniformly small, so the
conditional limit is a centered Gaussian with covariance
$S+R\cos\Delta$ by the bounded triangular-array central limit theorem
in every projection, including a zero limit at zero variance.
Averaging gives the limiting law. Bounded second moments give
convergence of counts uniformly on bounded sets by equicontinuity.
This limit is Gaussian exactly when $R=0$, by the fourth moment of
a variance mixture.

Whiten using $S$ and denote $S^{-1/2}R S^{-1/2}$ by $H$. Its
eigenvalues lie in $[-1,1]$ since $S\pm R$ are limits of sums of
outer products of $a_j\pm b_j$. Write $l,u$ for the smallest and
largest eigenvalues. On unit vectors $x$ in these whitened coordinates,
the limiting **squared count divided by $2/\pi$** is

    D(x) = f(xᵀHx),       f(s) = (E √(1+s cos Δ))².

If $l=u$, the count fits a metric exactly. Otherwise let $p$ be
the secant joining the endpoints of $f$ on $[l,u]$ and put
$g=\max_{[l,u]}(f-p)$. Then the best possible error over all
metrics is

    inf_{Q positive definite} sup_{‖x‖=1} |D(x)−xᵀQx|
         = g/2 ≥ (u−l)²/64.

The competitor class follows from
[areas_exist_iff](../lean/mathlib/Unification/RegistrationHeat/AreaMetric.lean#L140-L148).
The inequality's constant is sharp as both endpoints approach zero.

**Proof.** More generally, replace $\cos\Delta$ by any bounded
nonconstant centered scalar $U$ in the affine covariance model
$I+UH\ge0$ almost surely. For $s$ interior to $[l,u]$ with $l<u$,
$1+sU$ is bounded away from zero by the endpoint constraints.
Differentiate the product of two expectations using an independent
copy $U'$ to obtain

    f″(s) = −(1/4) E [(U−U′)² / ((1+sU)(1+sU′))^(3/2)] < 0.

The endpoint values follow by continuity. For a symmetric $U$,
pair $(U,U')$ with $(-U,-U')$. The two reciprocal factors have
geometric mean at least one. Thus $f''\le-\operatorname{Var}(U)/2$,
equal at zero. For $U=\cos\Delta$ this is $-1/4$. Evaluating at
the midpoint gives $g\ge(u-l)^2/32$. Taylor expansion at zero
gives sharpness, for instance on $[-r,r]$ as $r\downarrow0$.

Work in an eigenbasis of $H$. Averaging a competitor over coordinate
sign flips cannot increase the error, so use a diagonal one.
On the plane spanned by the two extreme eigenvectors its values on
the unit circle are affine in $x^THx$. An affine fit of error $e$
is within $e$ of $p$ at both endpoints and thus throughout, so
$g\le2e$. Conversely $p(x^THx)+g/2$ on the unit sphere is a
positive-definite form with precisely the claimed error, since
$f>0$ and $0\le f-p\le g$. For any such affine covariance model
an exact metric is therefore equivalent to $H$ scalar.

**Realizability.** Any symmetric $H$ with eigenvalues $r_i\in[-1,1]$
occurs with $S=I$. In each eigenvector direction use two groups of
$m$ leaves. Give each leaf the two scalar gains

    (a,b) = √((1+rᵢ)/(4m)) (1,1)    or    √((1−rᵢ)/(4m)) (1,−1),

respectively. The two groups give variance one and cross coefficient
$r_i$ exactly. In particular $H=I$ gives a non-Gaussian law and a
perfect metric fit with $D\equiv8/\pi^2$. Thus Gaussianity and
metricity genuinely differ even with a fixed number of shared clocks.

## Checks and limits

The [checker](../checks/verify_hub_link_counts.py) uses exact moments
of the pair model, Gaussian replacements and the two-hub examples.
It also checks the affine curvature identity and the sharp secant
constant. The analytic convergence, semialgebraic step and minimax
proof above are separate from these finite checks. There is no new
Lean claim or converse here for infinitely many influential clocks.
