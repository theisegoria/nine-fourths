# Reading the prime evolution at a fixed step

Take a single step τ ≠ 0 in the label of the
[prime evolution](../lean/dimensional-unification/DimensionalUnification/Whole.lean#L48-L56).
At integer ticks j ≥ 1 read the phases in turns

    xᵢ(j) = frac(j αᵢ),    αᵢ = τ log(pᵢ)/(2π).

Both records use N ≥ 1 equal windows. The k distinct primes are the
union of the two lists. A repeated prime repeats its digit. Compare
the [core floor](https://github.com/todd866/dimensional-unification/blob/1fef1424a502c1cf667b154dde56a313e6859d15/DimensionalUnification/Whole.lean#L161-L175)
with [Workshop's reset to zero on each edge](../lean/dimensional-unification/DimensionalUnification/Hangs/WholeJoin.lean#L28-L38).
These are single-tick records. A rule sees the current source word,
without a tick index or earlier words. Nothing here fixes how physical
registrations are timed.

**Example.** Use primes 2,3,5 and τ = 2π/log(6/5). Then x₃ = x₁+x₂
modulo one. For N ≥ 2 the first two digits leave exactly two equally
likely choices for the last digit in the limiting law. Every pair of
digits is independent uniform, yet only 2N² joint words occur. For
N = 2 these are all words. At N > 2, sampling has reduced the exact
carrier size even though none of the pairwise tests detects a change.

## Exact capacities on every positive tail

Use the group of integer relations

    L = {h ∈ ℤᵏ : h·α ∈ ℤ}.

The map h ↦ h·α is injective on integer vectors by
[`frequency_ne_zero`](../lean/dimensional-unification/DimensionalUnification/Whole.lean#L121-L125).
Its restriction embeds L into ℤ, so either L = 0 or L = ℤh for a
generator h unique up to sign. Use the generator of **L**. Dividing
out a common factor may change the answer. For instance the step
2π/(2 log(2)) gives 2e₁ on a list starting with 2. Conversely every
nonzero integer h occurs, up to sign, by taking τ = 2π/|Σ hᵢ log pᵢ|.
Then h·α = ±1.

Count distinct joint words on j ≥ J for any integer J ≥ 1. This is
also the least size of a carrier with two deterministic decoders
covering these words. The equalities hold for arbitrarily late J.

* **L = 0.** All N^k words occur, uniformly in the limit. This also
  covers no modes. Only countably many steps have a nonzero relation.
* **One active coordinate.** Write h = d eᵢ, d > 0. The other
  coordinates are independent uniform in the limit and give a
  factor N^(k−1). Multiply this by min(N,d) for the floor convention,
  or by min(N,d−gcd(N,d)+1) for the reset convention.
* **At least two active coordinates.** Let r count nonzero hᵢ. Put
  A = Σ |hᵢ| and g = gcd(N,h₁,…,hₖ). In both conventions the count is

      N^(k−1) min(N, A−g).

These are statements about a progression starting from zero. Adding
the initial tick j = 0 adds the all-zero word if absent. Step zero
would give only that word. Arbitrary changes to the initial phases
are outside these formulas.

### Why the tail matters

A character with integer frequency u averages along the progression
to 1 for u ∈ L and 0 otherwise, by a geometric sum. These are exactly
the Fourier coefficients of Haar probability on the whole torus for
L = 0 or on

    H = {x ∈ (ℝ/ℤ)^k : h·x = 0 mod 1}

otherwise. Indeed an invertible integer change of coordinates takes
h·x to d times one coordinate, d the gcd of all coefficients.
Haar then takes that coordinate uniformly on the d solutions and
the rest independently uniform. The trivial characters on H are
precisely L. Trigonometric polynomial approximation gives convergence
for continuous functions and hence for cells with null boundaries.

With h = d eᵢ the special coordinate cycles over all multiples of
1/d since d is minimal. Even on each residue class of j modulo d
the other coordinates equidistribute by the same character test.
At those multiples the floor digits have min(N,d) values. The
gcd(N,d) hits on grid edges all reset to digit zero in Workshop.
If d < N all d floor digits were distinct. For d > N every cell
has a point and any cell starting with a grid hit contains the
next point strictly inside. When d = N all hits reset. These give
the stated minimum, using d−gcd(N,d) ≥ N for d > N.

For r ≥ 2 every coordinate has uniform marginal, since no vector
supported on one coordinate belongs to L except zero. In fact,
dropping any one active coordinate leaves independent uniform turns.
At every positive tick all coordinates avoid rational edges, since
a rational αᵢ would supply a one-coordinate relation. These same edge
facts hold for L = 0. Thus each word that ever occurs in these cases
contains a nonempty relatively open subset of the supporting group
and has positive limiting probability. It occurs arbitrarily late.
The one-coordinate case follows separately from its residue classes.

## Exact frequencies for r ≥ 2

Let B = Σ_{hᵢ<0} |hᵢ|. Write f for the density of a sum of r
independent uniforms on intervals [0,wᵢ], wᵢ = |hᵢ| > 0, omitting
zero coefficients. Define the periodic sum F(v) = Σ_{q ≡ v mod N} f(q)
over integers q. Only 0 < q < A contributes. Then the limiting mass
of the digit tuple y is

    N^(1−k) F(B − h·y).

To see this, start with uniform independent turns conditioned to
have h·x within δ of zero modulo one. As δ decreases to zero this law
tends to Haar on H, by the integer change of coordinates above.
Digit boundaries are null there. Before conditioning, y has mass
N^(−k) and x = (y+U)/N within that cell for independent unit uniforms
U. Reflect Uᵢ ↦ 1−Uᵢ at negative coefficients, so h·U has the law
of the sum with density f minus B. The conditioning event has total
mass 2δ for δ < 1/2. Within the cell its probability divided by 2δ
tends to N F(B−h·y) by continuity of f. This proves the formula.

In particular B−h·y runs through multiples of g modulo N, each
with g N^(k−1) preimages. The strictly positive values of f inside
(0,A) give min(N/g, A/g−1) attained classes, proving the count.
For computation, inclusion-exclusion on the simplex of nonnegative
summands with sum ≤ t, followed by differentiation, gives

    f(t) = Σ_{S} (−1)^|S| max(0,t−Σ_{i∈S} wᵢ)^(r−1)
           / ((r−1)! ∏ wᵢ).

In the opening example the weights are all one, so f(1)=f(2)=1/2.
The two last digits are the source sum and the source sum plus one,
taken modulo N.

### When are all digits independent uniform?

For r ≥ 2 the full word is uniform on all N^k possibilities exactly
when at least one of these conditions holds:

1. Some **nonzero** hᵢ is divisible by N.
2. N/g = 2 and r is odd.

In the first case shifting that coordinate by 1/N preserves H, so
its digit is uniform conditional on the others, which already have
uniform product law. Otherwise put n = N/g ≥ 2 and vᵢ = wᵢ/g. No
vᵢ is divisible by n. If n = 2 and r is odd the vᵢ are all odd.
Symmetry of the sum around half its total exchanges even and odd
integer slices, giving equal mass.

For necessity, let p be the density for weights vᵢ, and periodize
it with period n. Uniform digits require the periodized values at
0,…,n−1 to be equal by the mass formula and f(gt) = p(t)/g.
The Fourier transform of p at ξ ≠ 0 is the product of

    (1−exp(−2πi vᵢ ξ))/(2πi vᵢ ξ).

The periodic Fourier series converges absolutely since r ≥ 2.
Taking the discrete Fourier coefficient at index one of the n
sampled values selects frequencies ξ = 1/n + j for j ∈ ℤ. Thus
the coefficient is a nonzero constant times Σⱼ (1+j·n)^(−r).
This sum is positive for even r. For odd r and n > 2, pair
denominators 1+j·n and −(n−1+j·n) for j ≥ 0.
Each pair has positive sum. Uniformity therefore fails in both cases.

## Predicting all new digits

Let b be the number of distinct target primes absent from the source.
For b = 0 or N = 1 success is certain. In the following cases b ≥ 1
and N ≥ 2. Randomization cannot improve the best limiting fraction of
correct answers, since it averages choices for each source word.

* With L = 0, or with all active coordinates already in the source,
  best success is N^(−b).
* For h = d eᵢ with i new, best success is N^(1−b)/d times the most
  frequent digit count in one period. This count is ceil(d/N) for
  core and ceil(d/N)+gcd(d,N)−1 for Workshop, since digit zero already
  has the maximum count before resetting. Translation on every tick
  of a positive tail requires and suffices that b = 1 and d = 1
  (core) or b = 1 and d divides N (Workshop).
* For r ≥ 2 with at least one new active coordinate, put
  e = gcd(N, hᵢ for new coordinates i). The best fraction is

      (g/e) N^(1−b) Σ_{u=0,g,…,e−g} max_{v ≡ u mod e} F(v).

  For a fixed source, varying new digits in the mass formula gives
  precisely the indicated residue class modulo e. Each of the e/g
  classes occurs equally often among source words by the linear map
  modulo e. Sum the maximal joint mass over all sources. Exact
  translation is possible precisely when b = 1 and A = 2. Indeed the
  source has all N^(k−b) words, so the joint count must match it.
  Since A ≥ 2g this forces g = 1 and A = 2. Conversely such a
  relation makes the new digit a copy of a source digit or its
  complement N−1−y.

All positive-tail words have positive limiting mass here. Thus success
one and exact translation agree, unlike the continuous-label edge
example in [Mixed resolutions](MIXED_RESOLUTION_JOINS.md).

## Check

Run `python3 -B checks/verify_sampled_prime_joins.py` with Python 3.10+.
The checker compares the slice formula to independent exact integration:
choose all turns but one uniformly, then choose uniformly among the
solutions for the last active turn. Scale the free active coordinates
by N times their weights and split into unit intervals. The integer
part of the sum of their fractional parts counts descents in the
successive fractional partial sums. Those partial sums modulo one
are independent uniforms by the triangular change of variables,
so every ordering has equal weight. This yields rational masses
without evaluating the simplex formula. The tests check every source
subset in the sampled cases, plus both edge conventions for finite
rational periods. They exercise the finite calculations. The orbit
and all-size results above are written proofs.
