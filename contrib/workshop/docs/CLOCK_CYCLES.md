# When clock cycles change the first error in a metric fit

With the same three covariance perturbations, arranging three clock
pairs in a triangle gives a **cubic** obstruction to metricity.
Arranging them in a tree gives a **quartic** one. Both models have
identity covariance and their complete second-order squared counts
agree. More generally, there is a terminating algebraic test for the
first power at which a fixed finite graph departs from a metric.

This is a written calculation for
[the Gaussian geometry question](https://github.com/todd866/nine-fourths/issues/414)
extending [the two-hub test](HUB_LINK_COUNTS.md).
Use uniform continuous time on the
[prime flow](../lean/dimensional-unification/DimensionalUnification/Whole.lean#L48-L56)
and the [pair energy](../lean/dimensional-unification/DimensionalUnification/Hangs/Alignment.lean#L66-L75)
at Workshop `12ee25dc0340120aedd90e29d6cfc455306bcca3`.
The vector gains, centering, averaging convention and physical
interpretation of the count as an area remain assumptions. There
is no interaction or observer model here.

## Fixed graph and varying contrast

Fix a finite simple graph on hub clocks with independent uniform
angles $\theta_i$. An edge $e=ij$ specifies a covariance term
in their phase difference. Use real symmetric $3\times3$
matrices $R_e$. For a real contrast parameter $t$ put

    Cₑ = cos(θᵢ−θⱼ),        S(t) = I + t Σₑ Rₑ Cₑ.

At fixed angles take a centered Gaussian vector with covariance
$S(t)$. This is a mixture over angles, always with unconditional
covariance $I$. Work first with $|t|\sum_e\|R_e\|_{\rm op}<1$,
so every conditional covariance is positive definite.

**Realization by clock pairs.** Choose positive shares $w_e$ summing
to one on the nonzero edges, proportional to $\|R_e\|_{\rm op}$.
Diagonalize $tR_e/w_e$. For each eigenvalue $r$ and its unit
eigenvector use two groups of $m$ independent leaves. A leaf reads
the two centered pair energies $\sqrt2\cos(\theta_{\rm leaf}-\theta_i)$
and $\sqrt2\cos(\theta_{\rm leaf}-\theta_j)$ with gains parallel to
that eigenvector. Their respective scalar multipliers are

    √(wₑ(1+r)/(4m)) (1,1)     or     √(wₑ(1−r)/(4m)) (1,−1).

Each hub and leaf uses a distinct prime. In each finite row first
take the long-time law, which gives independent uniform **vertex**
phases by [flow_uniform_haar](../lean/dimensional-unification/DimensionalUnification/Whole.lean#L377-L388).
Conditioned on the hubs, each edge group has covariance $w_e I+tR_e C_e$
by cosine integration. Different groups then use independent leaves
and every summand is $O(m^{-1/2})$. For fixed $t$, the conditional
central limit theorem in every projection gives the claimed mixture
as $m\to\infty$, with count convergence by bounded second moments.
Ignore zero matrices. If no edges remain, use three disjoint
equal-gain stars of variance one.
The results below take $t\to0$ **after** this limit. No uniform rate
in the number of leaves or finite observation time is implied.

For unit $x$ set $q_e(x)=x^T R_e x$ and $Y_x=\sum_e q_e(x) C_e$.
By the absolute Gaussian moment, the limiting squared count divided
by $2/\pi$ and its best error are

    D(t,x) = (E √(1+t Yₓ))²,
    E(t) = inf_{H positive definite} sup_{‖x‖=1} |D(t,x)−xᵀHx|.

This is the full metric competition in three dimensions by
[areas_exist_iff](../lean/mathlib/Unification/RegistrationHeat/AreaMetric.lean#L140-L148).
Use Euclidean norms. Let $\mathcal Q$ denote the space of real
quadratic forms restricted to the sphere.

## The first nonmetric coefficient

Write $r(x)=x_1^2+x_2^2+x_3^2$. Compute the homogeneous polynomials

    Mⱼ(x) = E Yₓʲ,               bⱼ = binom(1/2,j),
    Pₙ(x) = Σ_{j=0}^n bⱼ b_{n−j} Mⱼ(x) M_{n−j}(x).

Set $M_0=1$. For each moment, expand the product of directed
exponentials. For each use of $C_{ij}$ choose either
orientation and include a factor $1/2$. Retain the terms with equal
incoming and outgoing counts at **every** vertex. This gives exact
finite arithmetic for rational matrices. In particular $P_0=1$, $P_1=0$.

**Theorem.** If every $R_e$ is scalar then $E(t)=0$ throughout the
stated range. Otherwise the following test terminates, assuming exact
coefficient arithmetic and equality testing. Starting at
$n=2$, take the first index at which $P_n$ is **not divisible**
by $r^{n-1}$ in $\mathbb R[x_1,x_2,x_3]$. Then

    E(t) = |t|ⁿ dist∞(Pₙ,𝒬) + O(|t|^{n+1}),      dist∞(Pₙ,𝒬)>0.

The divisibility test is equivalent to a finite system of linear
equations by comparing coefficients. It locates the order without
optimizing over directions. It need not be efficient.

**Proof of the order.** The binomial series for the square root
converges absolutely and uniformly in $x$ and the angles on compact
subintervals of the contrast range. Squaring its expectation gives
the coefficients above, with a uniform Taylor remainder. By
homogeneity of degree $2n$, $P_n$ is a quadratic on the sphere
exactly when $P_n=r^{n-1}Q$ for a homogeneous quadratic $Q$.
The distance to the finite-dimensional space $\mathcal Q$ is
1-Lipschitz and unchanged by adding an element of $\mathcal Q$.
A best fit exists and is positive definite for small $|t|$, since
$D(t,\cdot)\to1$ uniformly. This proves the formula whenever the
first failing index exists. Scalar gains make $D$ constant in $x$.

**Proof of termination.** We use one classical input for arbitrary
graphs. A forest has the elementary proof below.

| External result used | Source | Verification status |
| --- | --- | --- |
| If all positive powers of a nonzero complex Laurent polynomial have zero constant coefficient, the origin lies outside the convex hull of its support. | J. J. Duistermaat and W. van der Kallen, [*Constant terms in powers of a Laurent polynomial*](https://webspace.science.uu.nl/~kalle101/powers.pdf#page=2), Indag. Math. 9 (1998), 221–231. Statement p. 222, reduction in §3 and Theorem 5. | Published proof. Statement checked against the original paper. No Lean verification here. |

Suppose every test passed. Evaluate the polynomial identities at a
complex vector $x$ with $r(x)=0$. These are algebraic substitutions,
with no conjugation. Every $P_n(x)$ for $n\ge1$ is zero, so the
formal square of $\sum b_j M_j(x)t^j$ is one. Its constant term is
one and $b_j\ne0$ for every $j$. Hence $M_j(x)=0$ for every $j>0$.
But these are precisely the constant coefficients of powers of

    Fₓ(z) = Σ_{ij edges} qᵢⱼ(x) (zᵢ/zⱼ + zⱼ/zᵢ)/2.

Every nonempty support of this polynomial is centrally symmetric
and contains the origin in its convex hull. The external theorem
forces $F_x=0$. Since the graph is simple, every $q_e(x)$ is zero.
Applying this to the vectors $e_i+\mathrm i e_j$ for $i<j$ gives
equal diagonal entries and zero off-diagonal entries of every
$R_e$. This contradicts a nonscalar gain, proving termination.

In particular, exact metricity for a sequence of nonzero contrasts
tending to zero forces all the matrices to be scalar. This argument
does not classify an isolated larger contrast. Only the termination
argument uses the external theorem.

## Where cycles enter

Balancing the first few powers gives

    P₂ = −Σₑ qₑ² / 8,
    P₃ = (3/16) Σ_{triangles} qᵢⱼ qⱼₖ qₖᵢ,
    P₄ = −(5/64) M₄ + M₂²/64,
    M₄ = (3/4)(Σₑ qₑ²)² − (3/8) Σₑ qₑ⁴ + 3 Σ_{four-cycles} Πₑ qₑ.

The cycle sums use simple unoriented cycles counted once.
For example a triangle has two balanced orientations and six
orders, so contributes $12/8$ to $M_3$ before the binomial factor.

More generally if the graph has girth $g$, the moments through
$g-1$ equal those with independent edge cosines. At degree $g$
the additional terms in $M_g$ are
$2^{1-g}g!\sum_{g\text{-cycles}}\prod_e q_e$.
Indeed cancel opposite pairs in a balanced directed multiset.
If anything remains it contains a directed simple cycle, hence at
least $g$ edges. Equality permits just that cycle. At higher orders
cycles can overlap or repeat. The first cycle contribution need
not be nonmetric, which is why the divisibility test is useful.

If the span of the $R_e$ modulo scalar matrices has dimension one
or two, some nonscalar gain already forces a quadratic-order error.
On $r=0$, factor the sum of the $q_e^2$ as $p^2+q^2$ using a real
orthonormal change in the list of forms, leaving only scalar
multiples of $r$ in other slots. If $r$ divides this sum it divides
one of $p\pm\mathrm i q$ since it is irreducible over $\mathbb C$
(a product of two linear forms would have rank at most two).
Both real forms would then be scalar multiples of $r$, impossible.

## Three perturbations

Use three edge forms

    q₁=x₁²−x₂²−x₃²,     q₂=2x₁x₂,     q₃=2x₁x₃.

Their squares sum to $r^2$. On the unit sphere $q=(q_1,q_2,q_3)$
covers the entire sphere. Indeed take $x_1=\sqrt{(1+q_1)/2}$ and
$x_j=q_j/(2x_1)$ for $j=2,3$ when $q_1>-1$, and handle the
remaining pole by $x_1=0$. Thus $P_2=-1/8$ in both examples.

We can compute both errors exactly. First take $0<|t|<1/\sqrt3$,
since $|Y_x|\le\sqrt3$ by Cauchy–Schwarz. The constructions below
realize the triangle and the three-edge star on the full closed
interval by allowing each leaf to read several hubs.

Write $d=\sqrt{1-\sqrt3|t|}$ and
$A_t(q)=E\sqrt{1+t\sum q_i C_i}$. Then $D(t,x)=A_t(q(x))^2$
and $A_t\ge d$. Put $v=(1,1,1)/\sqrt3$. In both examples the
optimal squared-count error is half the range, with different
extremizers. The first nonmetric orders are three and four.

### Triangle

The error is even in $t$ in this example. We prove for $t>0$ that

    E_triangle(t) = (A_t(v)² − A_t(−v)²)/2 ≥ d t³/(16√3).

First find the range of $A_t$. By shifting individual hub phases by
$\pi$ one may flip any two signs of the three cosines. Permuting the
edges also preserves their joint law. Thus at ordered magnitudes
$a\ge c\ge b\ge0$ consider $(a,b,\pm c)$. The plus branch is at least
the minus branch because all moments at $(a,b,c)$ are nonnegative
by balanced expansion, all odd binomial coefficients are positive,
and the minus branch has the law obtained by reversing all signs.

Condition on the phase difference of the third edge. Write its cosine
as $C$. The first two cosines are projections of one remaining
uniform angle. Their combination has squared amplitude
$a^2+b^2+2abC$. Set

    p = 2ab,     R = 1 ± t c C,     z = t²(a²+b²+p C)/R²,
    H(z) = E_φ √(1+√z cos φ),      G(z) = −H′(z),

with $\phi$ uniform. We have $0\le z<1$ and $R>0$ by the uniform
positivity bound. The count is $E_C \sqrt R H(z)$. Vary $a,b$ at
fixed $a^2+b^2,c$. Its derivative with respect to $p$ is

    −t² E_C [C R^(−3/2) G(z)].

All derivatives are justified by compactness within the convergence
range of the power series. The coefficients $g_k$ of $G$ are positive.
Expanding the square root and using the even cosine moments gives

    g_{k+1}/g_k = (k+3/4)(k+5/4) / ((k+1)(k+2)) < 1.

Hence $(1-z)G'(z)\le G(z)$ coefficientwise. On the minus branch,
$R^{-3/2}G(z)$ is strictly increasing in $C$ when $c>0$. On the plus
branch it is strictly decreasing at the current $p$ when $c>0$.
Indeed its logarithmic derivative is

    −3tc/(2R) + (G′/G) (t²p/R² − 2tc z/R).

When the parentheses are nonpositive this is negative. Otherwise
using $G'/G\le1/(1-z)$ gives a negative result provided
$tp/c < R(3/2+z/2)$. This holds since $p/c\le2a$ and

    t(2a+3c/2) ≤ 5t/2 < 3/2.

Symmetry of $C$ now gives a strictly positive derivative of the
plus count with respect to $p$ and a strictly negative one for the
minus count whenever $c>0$ at the ordered point. If $a>b$, one
can increase $p$ infinitesimally by moving amplitude from $a$ to
$b$, holding $c$ fixed. The derivative uses the ordering only at
the starting point. This excludes all extrema in the desired
directions except $a=b=c$ and the coordinate axes. To exclude
the axes, follow $(a,b,c)=(\sqrt{1-2s^2},s,s)$ for
$0<s<1/\sqrt3$ on each branch. By permutation symmetry in the
magnitudes the derivative along this path is twice that obtained
by increasing just $b$ at fixed $c$, adjusting $a$ to stay on the
sphere. It has the strict signs already found. Thus the maximum
and minimum occur at $v$ and $-v$, respectively.

The constant midpoint of the two squared values gives the upper
bound on $E$. For the reverse bound apply the contractive projection
odd in each of $x_2,x_3$ to any fitting error. On quadratic forms
it leaves only a multiple of $x_2x_3$. By even sign-flip symmetry
on the edges, at preimages of $q=(\pm1,1,1)/\sqrt3$ the projected
squared count has opposite values of magnitude half the range.
At both preimages $x_2x_3>0$, so no multiple can reduce that error.
For $t<0$ reverse $q$ to interchange the extrema. The projected
values change sign and the same lower bound proves evenness.

Finally $E[(\sum v_iC_i)^3]=1/(2\sqrt3)$. For $t>0$ the odd part of $A_t(v)$ is
at least $t^3/(32\sqrt3)$ by positivity of every higher term, and
its even part is at least $d$. Factor the difference of squares to
obtain the stated lower bound. The difference is odd before taking its
absolute value, so $E(t)=|t|^3/(16\sqrt3)+O(|t|^5)$.

### Tree

Use the same notation $A_t$ with independent edge cosines.
Independence follows by integrating out leaf phases one by one,
since each leaf gives a fresh uniform difference given the rest.
Then

    E_tree(t) = (A_t(e₁)² − A_t(v)²)/2 ≥ d (5/512) t⁴.

Indeed the minimum and maximum of the count occur exactly at
equal magnitudes of the $q_i$ and at a single nonzero coordinate,
respectively. Hold $a^2+b^2$ fixed for two of the three amplitudes.
With independent uniform angles $\alpha,\beta$, condition on
$\alpha-\beta$. Then $a\cos\alpha+b\cos\beta$ is a uniform cosine
scaled by the square root of $a^2+b^2+2ab\cos(\alpha-\beta)$.
Each even moment of order at least four therefore increases strictly
with $a^2b^2$, by expansion of that integer power of the squared
amplitude. Variance is unchanged. Adding the independent third cosine
preserves these inequalities by the binomial formula. Every even
moment of $Y$ of order at least four is thus maximized at equal
squares (average any unequal pair to increase it) and minimized
when all mass is in one coordinate (merge any two nonzero coordinates).
Since all nonconstant even-order coefficients of the square root are
negative, the count order is reversed.

To see optimality, sign averaging permits a diagonal competitor,
and swapping $x_2,x_3$ permits equal last two diagonal entries.
On a meridian with fixed $(x_2,x_3)/\sqrt{1-x_1^2}$ the competitor
is therefore affine in $x_1^2$. Replace $x_1^2$ by $1-x_1^2$
on that meridian. This flips $q_1$ alone and preserves the target
because the cosines are independent and symmetric. Averaging the
two competitor values gives the same constant on every meridian
with no greater error. The endpoint cases follow by continuity.
Hence the best error is half the range.

For the inequality factor the difference of squares. Both counts are at
least $d$, and the difference of the unsquared normalized counts
is bounded below by its first nonzero coefficient at fourth order,
since all subsequent even coefficients have the same sign. At
$v$ and $e_1$ the fourth moments are $5/8$ and $3/8$, so that
coefficient is $(5/128)(5/8-3/8)=5/512$. This also gives
$E(t)=(5/512)t^4+O(t^6)$.

## Exact range when a leaf may read several hubs

The previous graph on hubs records the nonzero **covariance**
modulations. The full-range constructions here allow each leaf
clock to pair with any number of hubs. At this level the tree
we realize is specifically the three-edge star. The conditional
fit calculation was the same on any three-edge tree.

Let a leaf $l$ have vector gains $a_{li}$ to the fixed hubs.
Sum $\sqrt2\,a_{li}\cos(\theta_l-\theta_i)$ over all such pairs.
Conditionally on the hubs, cosine integration gives the covariance

    S = Σᵢ AᵢᵀAᵢ + Σ_{i<j} (AᵢᵀAⱼ + AⱼᵀAᵢ) cos(θᵢ−θⱼ),

where $A_i$ has rows $a_{li}^T$. Conversely any such list of matrices
can be realized. Repeat each row with $m$ fresh leaves scaling the
gains by $1/\sqrt m$. As $m\to\infty$ the conditional central limit
theorem gives this covariance, allowing zero-variance projections.
The formula remains necessary for limits in this leaf model with
bounded total variance. The block Gram matrix $(A_i^T A_j)_{ij}$
has fixed size and bounded trace, so a subsequence converges to a
positive-semidefinite matrix, which again has a Gram factorization.

**Necessity.** For the three forms above, $|t|\le1/\sqrt3$ is
necessary even for an abstract conditional covariance. Indeed all
three cosines can equal one at the same time. Choose $q(x)$ with
all components equal to $-\operatorname{sign}(t)/\sqrt3$. The
resulting variance is $1-\sqrt3|t|$, and a negative value would
persist on a set of positive measure.

**Star.** Choose the three symmetric, pairwise anticommuting
orthogonal matrices on $\mathbb R^4$ given by

    P(a,b,c,d)=(a,−b,−c,d),
    Q(a,b,c,d)=(b,a,d,c),
    R(a,b,c,d)=(c,−d,a,−b).

Their upper left three-by-three blocks are the matrices
$R_1,R_2,R_3$ defining $q_1,q_2,q_3$. Let $L$ include the first
three coordinates into four. At sign $\sigma=\pm1$ put

    A₀ = L/√2,     (A₁,A₂,A₃) = σ (PL,QL,RL)/√6.

The constant covariance is $I$. Each peripheral pair has zero
cross coefficient by anticommutation, and each center–peripheral
modulation is $\sigma R_i/\sqrt3$.

**Triangle.** Put $J=PQR$. This is skew, commutes with $P,Q,R$
and has square $-I$. For the same sign choices let
$U=(\sqrt3\,\sigma I-J)/2$. Then $U$ is orthogonal and $U^3=-J$,
so $(PU)(QU)(RU)=I$. Take

    A₁ = L/√3,     A₂ = PU L/√3,     A₃ = PU QU L/√3.

Again the constant covariance is $I$. The three successive relative
orthogonal matrices are $PU,QU,RU$. Their symmetric parts are
respectively $\sigma\sqrt3/2$ times $P,Q,R$ since $J$ is skew and
commutes with them. Thus the three cosine coefficients are exactly
$\sigma R_i/\sqrt3$ in cyclic order.

For either graph, concatenate the two endpoint stacks of rows after
scaling them by $\sqrt{\lambda}$ and $\sqrt{1-\lambda}$, where
$\lambda=(1+\sqrt3\,t)/2$. This realizes the entire closed interval.
The construction with separate groups for each pair already gives
$|t|\le1/3$, including equality by allowing zero gains. We do not
assert that this smaller range is sharp under a two-hub limit on
each leaf.

**At the endpoints.** For $|t|=1/\sqrt3$ a conditional covariance
can be singular. The formulas for the two exact errors still hold
by uniform continuity on the compact product of the parameter
interval, the directions and the angle torus. Distance to any
fixed competitor class is 1-Lipschitz. The optimal midpoint is
positive because each conditional variance is nonnegative and
averages to one. The bounds containing $d$ become trivial there,
but both errors remain strictly positive. Indeed the unsquared
count gaps in the proofs are bounded below by their first positive
terms, which persist by continuity to the endpoints. At $t=0$
both errors vanish.

## Finite bound on a forest

With arbitrary real symmetric gains on a forest, let $m$ be the
number of nonscalar edges. If $m>0$ the test terminates by order
$2m$ without the external Laurent polynomial theorem. Indeed if
every test through $2m$ passed, the complex null-vector argument
would give $M_j(x)=0$ there for $1\le j\le2m$. Use independence
of the edge cosines and write $-\log J_0(s)=\sum_{j\ge1} a_j s^{2j}$
as below. Taking the formal log of the product of the Bessel
functions $J_0(s q_e(x))$ and using $a_j>0$
would give $\sum_e(q_e(x)^2)^j=0$ for $1\le j\le m$.
Scalar gains vanish on the null cone. Newton's identities imply
all the remaining $m$ values $q_e(x)^2$ vanish, which again forces
scalar gains.

## How long can the cancellations last?

The first error need not occur by fourth order. On any forest
assign $q_e(x)=v_e\cdot q(x)$ with fixed unit vectors $v_e$.
The cosine variables are independent. If $k$ is the first index
for which $F_k(y)=\sum_e(v_e\cdot y)^{2k}$ is nonconstant on the
unit sphere, the first nonmetric order is exactly $2k$.

Indeed the characteristic function of $Y_x$ is a product of
$J_0$ factors. Near zero its log is
$-\sum_{j\ge1} a_j s^{2j} F_j(q(x))$ on unit vectors,
with $a_j>0$ by the
[Bessel series recurrence](PRIME_LINK_COUNTS.md#the-first-two-corrections).
Exponentiating shows that moments through $2k-1$ are constant and
the angular part of $M_{2k}$ is
$(-1)^{k+1}(2k)!\,a_k F_k(q(x))$. Its coefficient in $P_{2k}$
is $2b_{2k}\ne0$.

For completeness, a nonconstant even function of $q(x)$ here
cannot be quadratic in $x$ on the unit sphere. The equator $x_1=0$
maps to a point, so any such quadratic has the last two diagonal
entries equal and no $x_2x_3$ term. It must therefore be affine
in $q_1,q_2,q_3$. Surjectivity and evenness in $q$ force it to be
constant. Thus the first error is at order $2k$, as claimed.
The index exists for a nonempty forest since the mean of $F_j$
is the number of edges divided by $2j+1$, whereas $F_j(v_e)\ge1$.

For example take [the 60-line or 420-line multiset](PRIME_LINK_COUNTS.md#three-frames)
as the edge directions on a tree. Their first failures occur
respectively at $k=3$ and $k=4$, giving sixth and eighth orders.
The parameter here is the covariance contrast after taking the
leaf limit. In the single-mode design calculation the parameter
was the number of independent repetitions.

## Reproduction

Run `python3 -B checks/verify_clock_cycles.py` from the Workshop root.
The [checker](../checks/verify_clock_cycles.py) uses rational
coefficient identities and no random samples. It checks the two
signs of both Gram constructions over $\mathbb Q(\sqrt3)$, including
the peripheral zeros and an endpoint null vector. The exact metric-fit
formulas rely on the arguments above. No Lean result is claimed.
