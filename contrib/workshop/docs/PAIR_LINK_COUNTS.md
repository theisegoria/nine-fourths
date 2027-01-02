# Pair energies and the four-cycle test

Two clocks give the actual pair energy in
[Alignment.pair_energy](../lean/dimensional-unification/DimensionalUnification/Hangs/Alignment.lean#L66-L75).
What happens if a link vector reads many of those energies, with the
same clocks shared between pairs? There is a test using **signed
four-cycles**. It allows even a clock involved in every pair.
A sparse counterexample with two shared clocks gives areas that no
metric matches, although the covariance is the identity and every
individual pair is weak.

This is a written model calculation for
[the Gaussian geometry question](https://github.com/todd866/nine-fourths/issues/414),
following [the single-mode calculation](PRIME_LINK_COUNTS.md).
The Workshop source revision is
`12ee25dc0340120aedd90e29d6cfc455306bcca3`. Run
`python3 -B checks/verify_pair_link_counts.py` from the Workshop root.

## Model and result

Each finite row is a simple undirected graph. The vertices are distinct
primes. Put a real three-vector $a_e$ on each edge. For the
[prime flow](../lean/dimensional-unification/DimensionalUnification/Whole.lean#L48-L56)
with arbitrary starting phases, use

    θᵢ(t) = θᵢ(0) + t log pᵢ,
    Yᵢⱼ = √2 (pair energy − 1) = √2 cos(θⱼ − θᵢ),
    Z = Σₑ aₑ Yₑ,            N(x) = E |x·Z|.

Here $E$ is the continuous long-time average in **each row**.
[Uniform Haar averaging](../lean/dimensional-unification/DimensionalUnification/Whole.lean#L377-L388)
makes the vertex phases independent uniform angles for this calculation.
Incident edge readings have the same pairwise independence (condition
on the common phase), but around a cycle the phase differences sum
to zero. Repeated or reversed pairs must first be combined. Centering,
the linear readout of pair energies, the choice of uniform time and
the interpretation of $N$ as a physical area are assumptions.
This calculation uses free motion, without a transfer or recording
rule. See also [When.lean](../lean/dimensional-unification/DimensionalUnification/Hangs/When.lean#L26-L30).

The covariance is $S=\sum a_e a_e^T$. Assume that along the rows
$S\to S_*>0$ is positive definite and

    δ = maxₑ ‖S⁻¹ᐟ² aₑ‖ → 0.

For a nonzero $x$ in a row where $S>0$, define

    σ² = xᵀ S x,       cₑ = x·aₑ / σ,      X = x·Z / σ,
    C₄(x) = Σ_{unoriented simple four-cycles Q} Π_{e in Q} cₑ.

Count each cycle once, including cycles with chords. Thus
$\sum c_e^2=1$, $\max|c_e|\le\delta\le1$. All vector norms are
Euclidean.

**Theorem.** The following are equivalent under these assumptions.

1. $Z$ converges in law to the centered Gaussian of covariance $S_*$.
2. $C_4(x)\to0$ for every nonzero $x$.
3. $C_4(x)\to0$ for the 15 fixed vectors $(i,j,1)$ with nonnegative
   integer $i,j$ and $i+j\le4$.

The following bound holds even in an individual row, with $c=\sqrt{2/\pi}$.

    |N(x)/(cσ) − 1| ≤ √(6 C₄(x) + 14 δ).

The signed expression under the square root is nonnegative.
Thus in the Gaussian regime the counts converge uniformly on
bounded sets to $c\sqrt{x^T S_*x}$, with unique limiting metric
$c\,\operatorname{adj}(S_*)/\sqrt{\det S_*}$ by
[LinkGaussian](../lean/mathlib/Unification/RegistrationHeat/LinkGaussian.lean#L193-L198).
The equivalence concerns convergence of the **law**. Counts do
not in general identify a law. No claim is made about necessity
of the small-edge hypothesis.

For equal-magnitude scalar gains on $m$ edges the condition is that
the signed cycle sum with unit signs is $o(m^2)$. In particular every
forest passes, as do sequences with $o(m^2)$ unsigned four-cycles.
This conclusion for scalar gains assumes $m\to\infty$ and projection
variance normalized to one.

## Fourth moment and necessity

Using the two orientations of an edge in the exponential expansion,
only terms balanced at every vertex survive averaging. Four edges
must be two matched pairs (allowing repeats) or a simple four-cycle.
One edge has fourth moment $3/2$. Two distinct doubled edges have
product expectation one. A cycle contributes $2/(\sqrt2)^4=1/2$
for each of its $4!$ orders. Consequently

    E X⁴ = 3 − (3/2) Σₑ cₑ⁴ + 12 C₄(x).

All fixed even moments are uniformly bounded at this normalization.
Indeed let $A$ be real symmetric with $A_{ij}=c_{ij}/\sqrt2$ on
edges, zero elsewhere, and let $z_i=e^{i\theta_i}$. Then
$X=z^*Az$, $\|A\|_F^2=1$. In the moment expansion take absolute
coefficients, then replace $z$ by independent standard circular
complex Gaussians $g$ with $E|g_i|^2=1$. Each balanced monomial
acquires a multiplier $\prod_i n_i!\ge1$ for its incoming counts
$n_i$. Unbalanced ones still vanish. For the entrywise absolute
matrix the resulting quadratic form has law
$\sum\lambda_i(|g_i|^2-1)$ by unitary invariance and zero trace,
with $\sum\lambda_i^2=1$. Its moment generating function at
$|s|\le1/2$ has log
$\sum_i[-s\lambda_i-\log(1-s\lambda_i)]\le2s^2$.
This proves the moment bound, hence uniform integrability of fourth
powers. The moment identity and $\sum c_e^4\le\delta^2$ prove
necessity.

For the finite set of tests multiply $C_4(x)$ by $\sigma^4$ to
obtain a homogeneous quartic. Its restriction to $x_3=1$ has total
degree at most four. Values on the stated triangle determine its
coefficients by successive differences in the basis
$\binom{x_1}{r}\binom{x_2}{s}$, $r+s\le4$. The interpolation map
is fixed. As $S\to S_*>0$, convergence to zero at the test points
therefore gives uniform convergence of $C_4$ to zero on the sphere.

## Sufficiency without a small-degree assumption

Write $d_i=\sum_j A_{ij}^2$ and order vertices into low rows
$d_i\le\delta$ followed by high rows. There are at most $1/\delta$
high rows. Use the two block matrices

    A = [ B   Cᵀ ]        T = [ B   2Cᵀ ]
        [ C    D ]            [ 0    D  ].

The symmetric part of $T$ is $A$. This choice differentiates every
low–high term at the low end alone. A star may have a central row of
order one, which is why differentiating both ends can be costly.

For $U=A,T$ write $h_i(U)=\bar z_i(Uz)_i$ and
$b_i(U)=\operatorname{Im}h_i(U)$. The zero diagonal gives
$-\sum_i\partial_i b_i(T)=X$ and $\partial_i X=2b_i(A)$ in the
angular coordinates. Integration by parts on the torus gives for
smooth $f$

    E X f(X) = E Γ f′(X),        E Γ = E X² = 1,
    Γ = 2 Σᵢ bᵢ(T) bᵢ(A)
      = Re(z* A T z) − Re Σᵢ z̄ᵢ² (Az)ᵢ (Tz)ᵢ.

Here $z^*$ is the conjugate transpose. The nonconstant frequencies
of the first term have one $+1$ and one $-1$. Each term inside
the second sum has $-2$ at $i$, and the two positive units lie
elsewhere. Thus those sums for distinct $i$ are orthogonal before
taking real parts, and their real sum is orthogonal to the first
term. Write $\operatorname{off}$ for removal of a matrix diagonal.
With $t_i=\sum_j T_{ij}^2$, Parseval and Cauchy–Schwarz give

    Var Γ ≤ ‖off(AT)‖F² + 2 Σᵢ dᵢ tᵢ.

Indeed $E|\sum v_j z_j|^4=2\|v\|^4-\sum|v_j|^4$ by balancing.
For low rows $t_i\le4d_i$. For high rows $t_i\le\delta/2$ since
each entry of $D$ has square at most $\delta^2/2$.
As $\sum d_i=1$, the second term is at most $8\delta$.

### Closed walks bound the first term

For high rows set $e_i=(CC^T)_{ii}$ in block coordinates, so
$d_i-e_i=t_i\le\delta/2$. Thus
$\sum d_i^2-\sum_{\rm high} e_i^2\le\delta$ by bounding each
difference by $\delta d_i$ and using $d_i\le\delta$ on low rows.
Classifying length-four closed walks according to their repeated
vertices gives

    tr A⁴ = 2 Σᵢ dᵢ² − Σᵢⱼ Aᵢⱼ⁴ + 2 C₄(x).

Indeed repeats can occur only at opposite positions and their
intersection is subtracted once. Each four-cycle has eight starts
and directions and a factor $1/4$ from normalization.

All matrix norms below are Frobenius. Expanding $\|A^2\|^2$ in
blocks and subtracting the potentially large diagonal yields

    R = tr A⁴ − 2 Σ_{high} eᵢ² ≤ 2 C₄(x) + 2 δ,
    R = ‖B²‖² + 2‖CB‖² + 2‖off(CCᵀ)‖²
        + 2‖CB+DC‖² + 2‖DC‖² + ‖D²‖².

For example $\langle B^2,C^TC\rangle=\|CB\|^2$. Meanwhile

    AT = [ B²      (CB)ᵀ+(CB+DC)ᵀ ]
         [ CB            2CCᵀ+D²  ].

The upper right block costs at most $2\|CB\|^2+2\|CB+DC\|^2$
in squared norm. The lower right with diagonal removed costs at
most $3(2\|\operatorname{off}(CC^T)\|^2+\|D^2\|^2)$ by weighted
Cauchy–Schwarz. Hence $\|\operatorname{off}(AT)\|^2\le3R$ and

    Var Γ ≤ 6 C₄(x) + 14 δ.

### From the angular identity to counts

Put $\phi(s)=E e^{isX}$. The integration by parts identity gives

    |φ′(s) + s φ(s)| ≤ |s| √Var Γ.

Multiply by $\exp(s^2/2)$ and integrate from zero to get
$|\phi(s)-e^{-s^2/2}|\le(1-e^{-s^2/2})\sqrt{\operatorname{Var}\Gamma}$.
This proves Gaussian convergence projection by projection and
hence jointly. Integrating the same estimate with weight
$(2/\pi)s^{-2}$ over the positive half-line proves the stated
count bound by the [absolute moment identity](PRIME_LINK_COUNTS.md#the-first-two-corrections).
Take real parts since $X$ need not be symmetric.

## Two hubs with the same covariance

On the complete bipartite graph $K_{2,m}$ take all $2m$ coefficients
equal to $1/\sqrt{2m}$. The largest tends to zero and the number
of edges is only linear in the number of vertices. Nevertheless

    C₄ = (m−1)/(8m),       E X⁴ = 9/2 − 9/(4m).

Condition on the two hub phases. Their difference $\Delta$ is
uniform, and the $m$ leaf terms are independent centered bounded
summands after extracting $1/\sqrt m$. The conditional variance
of $X$ is $V=1+\cos\Delta$. The ordinary central limit theorem,
including a zero limit at zero variance, gives a Gaussian mixture.
Bounded second moments give convergence of counts with

    lim E|X|/c = E √V = 2√2/π < 1.

Use this as coordinate one and disjoint stars with $m$ equal
edges of gain $1/\sqrt m$ for coordinates two and three. Then
$S=I$, but the limiting count divided by $c$ is

    L(x) = E √(V x₁² + x₂² + x₃²).

It fails the squared parallelogram identity since strict convexity
of $s\mapsto\sqrt{1+s^2}$ gives
$L(e_1\pm e_2)^2>1+(E\sqrt V)^2=L(e_1)^2+L(e_2)^2$.
Thus no metric fits these limiting areas.

Now take even $m$ and reverse the sign of half of the gains at
the second hub. Writing $s_j=\pm1$ for those signs gives
$\sum_{i<j}s_i s_j=-m/2$, hence $C_4=-1/(8m)$ on the first
coordinate. The signed test passes in every projection and gives
the Gaussian limit with identity covariance. The unsigned cycle
count is unchanged.

## Finite observation and scope

For a row of $m$ edges on primes at most $P$, each exponential in
the $j$-th power of $X$ has frequency $\log(a/b)$ with $a,b\le P^j$.
Every nonzero frequency has magnitude at least $P^{-j}$. The
absolute coefficient sum before collecting terms is at most
$(\sqrt{2m})^j$. Thus time averaging over $[0,T]$ changes the
$j$-th Haar moment by at most $2(P\sqrt{2m})^j/T$, uniformly in
starting phases. Since $m\le P^2$, $\log T/\log P\to\infty$
suffices for all fixed moments to match asymptotically. Under
that joint limit the law criterion still holds, by Gaussian
moment determinacy in the forward construction and bounded sixth
moments for necessity. The one-row count bound above is for Haar.

Unrestricted joint limits can fail already for a star. Choose
$m+1$ primes in a log interval of width $m^{-2}$, possible by
[divergence of the sum of reciprocal primes](PRIME_LINK_COUNTS.md#how-long-must-one-observe).
Start at zero and average through $T=m$. Every phase difference
has size at most $1/m$, so the normalized equal-gain first
projection is uniformly asymptotic to $\sqrt{2m}$ despite zero
four-cycle sum.

## Related results and verification

The general setting of conditionally centered two-input kernels is
classical. See [de Jong's central limit theorem for generalized
quadratic forms](https://doi.org/10.1007/BF00354037). For related
four-cycle and fourth-moment results in other models see
[Bhattacharya, Diaconis and Mukherjee on graph coloring](https://arxiv.org/abs/1310.2336)
and [Bhattacharya, Das, Mukherjee and Mukherjee on quadratic chaos](https://arxiv.org/abs/2203.02850).
The proof here works directly with the angular kernel and real
signed projections. No novelty or new Lean result is claimed.

The [checker](../checks/verify_pair_link_counts.py) uses exact
rational Fourier coefficients and block products for finite graphs,
tests the triangle of directions and checks the two hub examples.
The convergence and uniform inequalities rely on the proof above.
