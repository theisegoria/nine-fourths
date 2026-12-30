# Identical increment and transfer laws can hide a constant versus cubic budget

This note uses the six-coordinate signed perturbation proved in
[Three common-base vector increments](TRANSFER_COUPLING.md).
The cost is the minimum number d of fixed real nonlinear output
directions supplementing an arbitrary affine function of the whole
input, at prescribed mean squared error. Scalar features are free.
The update is the positive convective term N(u) with solenoidal
projection and cubical Fourier cutoff. Energy means half the
spatial squared norm. The error uses the full squared norm.

## The result

For each integer n=2ᴶ with J≥0, take a periodic solenoidal Fourier cube of
radius K=256n−1, with normalized spatial measure. There are two
homogeneous real mean-free input laws, each invariant under every
signed coordinate permutation, such that

* for **every** choice of two common-base displacements the full
  joint laws of their vector increments agree,
* all Fourier moments through degree three agree, as do the law of
  the input kinetic energy and the energy law of each individual
  shell |k|∞=j,
* the entire vector of complex nonlinear modal transfers admits a
  coupling with **identical values in every paired realization**,
* the expected kinetic energy on every dyadic shell
  s≤|k|∞<2s is exactly C s^(−2/3), for fixed C=1024,
* the common expected outward energy flux across **every** cut
  |k|∞≤m, 1≤m<43n, is the same strictly positive constant F,
  independent of n and m,
* the expected squared update norms agree and grow as Θ(n^(2/3)),
* second and absolute third moments of vector increments are
  comparable to r^(2/3) and r respectively for 1/K≤r≤1,
* the spherical averages of the signed mixed and longitudinal
  third moments satisfy the 4/3 and 4/5 laws, respectively, with
  explicit relative errors O(r²+(nr)^(−2)).

These agreements concern different statistics separately. A
single coupling matching every statistic simultaneously is not
asserted.

At **10% relative root-mean-square error** (relative squared
error 1/100), the first law needs exactly 24 output directions
and can use at most 48 products of fixed real linear forms.
The other needs at least

    M / 4096 ,                  M=24n³ .

Thus the required budgets can be O(1) and Θ(K³) respectively.
This lower bound even allows arbitrary scalar features per
output direction. It also applies to arithmetic circuits
counting binary multiplication gates with free affine operations.
The input covariance is positive definite. All assertions
concern equal-time statistics.

The mechanism is a small but fixed redistribution of the variance
of the nonlinear term between a shared low frequency and many
disjoint high frequencies. The tolerance lies inside the resulting
gap. A field can be sparse in every sample even though a fixed
set of directions must cover many different samples.

The constants can also be located. Put $n=2^J$, $M=24n^3$, $\delta=1/2048$ and let $D_n$ denote the earlier
flux-branch energy $D$. Measure squared energies in units of $n^{2/3}$.
Let $d_\pm$ be the smallest number of fixed real nonlinear output
directions at relative squared error $1/100$, with arbitrary affine part.

The hard side satisfies

$$
 \lim_{J\to\infty} \frac{d_+}{n^3}
 =32\left(\delta-2F^2-\frac{D_\infty}{100}\right),
 \qquad
 D_\infty=\frac{8\cdot32^{1/3}(F/2)^{4/3}}{2^{5/9}-1}.
$$

This constant is positive and less than $1/64$. It is for the
statistical output dimension. For binary multiplication gates it is
a lower bound on the limiting inferior. An arbitrary-feature
projection does not automatically give a circuit using that many gates.

## Six-coordinate input law

Use the coordinates, notation and proved determinant identity of the
companion note. In particular

    X(ξ)=Σ_{s∈{−2,−1,1,2}} x_s exp(isξ),     x_{−s}=conjugate(x_s),
    Y(ξ,υ)=Σ_{t∈{−1,0,1,2}} y_t exp(i(tξ+υ)) + complex conjugate,
    B_r=Σ_{s+t=r} x_s y_t .

Take φ₁ the independent complex standard Gaussian density, ν the
signed fourth derivative Pφ_{3/2}, S(x,y)=(q x,y/√q) for q=9/8.
Define ε=1/256, η=2^(−24), δ=ε(q−1)=1/2048,

    G = 2 Re(i conjugate(y_{−1}) x_{−1} y₀),
    μ_± = (1+η tanh G) φ₁ ± ε(S_*ν−ν).                       (1)

Two changes from the companion note are deliberate. Use opposite
signs of the perturbation to straddle the tolerance, and bias by
one triadic contribution of the low-frequency pair. G is invariant under
translations of (ξ,υ), odd under reversal of the whole velocity,
and unchanged by S. Inequality (6) there proves positivity for both
signs, and all other normalization and matching arguments apply.
For a direct coupling of μ₋ to μ₊, pair z with Sz on 2ε ν⁺,
pair Sz with z on 2ε ν⁻, and couple the common remainder
(1+η tanh G)φ₁−ε(|ν|+|S_*ν|) identically.

## A geometry with one shared frequency

Draw independent uniform integers i,j,l in {0,…,n−1}. Set

    c=(1,0,0),
    p=(42n+3i, 24n+3j, 9n+3l),          q₀=p+nc,
    a=(c−p(p·c)/|p|²) / |c−p(p·c)/|p|²|²,
    b=(p×c)/|p×c| .

Then a·p=b·p=b·q₀=0, a·q₀=n, |b|=1 and
|a|²=1+p₁²/(p₂²+p₃²)≤5. For spatial position x set

    u(x) = n^(−1/3) [a X(p·x) + b Y(p·x,q₀·x)] .

This is a fixed linear transformation of the two velocity
components after a torus pullback. Conditional on p this preserves
homogeneity and agreement on every pair of common-base increments.
The fields are real, mean-free and solenoidal. Direct differentiation
gives

    N(u) = (u·∇)u = n^(1/3) b X(p·x) ∂₂Y(p·x,q₀·x) .

The possibly nonzero frequencies and their conjugates are

    k_r=(r+1)p+nc,       N_{k_r}=i n^(1/3) b B_r,  −3≤r≤4 .

The Leray projection leaves these terms unchanged. All satisfy
|k_r|∞≤5·45n+n<K, so the Galerkin projection retains every
product frequency. In particular **k_{−1}=nc is shared by every
choice of p**.

Finally apply a uniform random signed permutation matrix R,
sending u(x) to R u(Rᵀx). This gives full cubic symmetry and
rotates N in the same way. Use the same p,R on both sides of
the coupling (1). This is the terminal branch, selected
with probability 1/4. Additional common branches are described
below.

## Matching the additional statistics

At an occupied y mode the complex modal transfer is
i conjugate(y_r) B_r. The x modes have zero nonlinear transfer.
All these values are unchanged under S. Under φ₁ every other triad has
zero mean after multiplication by tanh G, since it contains an
independent unused phase. More explicitly, a nonzero term must
use only x₁, y_{−1}, y₀ and their conjugates. The only two
possibilities among occupied y transfers are the term defining
G at r=−1 and its opposite at r=0, counting conjugate modes. The additive perturbation
annihilates all cubic moments. The flux is the sum of real
transfers on the low side, with ∂_t u=−N(u).

The occupied low pair has |k_{−1}|∞=n and the companion pair
has |k₀|∞=p₁+n≥43n. Thus the terminal branch contributes the same
positive mean outward flux at every cut n≤m<43n, including its
branch probability,

    F = (η/4) E_{φ₁}[G tanh G] ,          0<F≤η/2 .

The bound follows from E|G|≤2 by independence and Cauchy–Schwarz.
The contribution is zero at lower cuts.

Conditional on p, the normalized input kinetic energy is
n^(−2/3)(|a|² A+B), where A=|x₁|²+|x₂|², B=Σ_t |y_t|². Its law matches
by the companion proof concerning (A,B). An x mode has shell
index a multiple of 3, while each y index is ±n modulo 3, nonzero
because n is a power of two.
The separate whole x and whole y marginal laws agree, hence
the energy law of any single shell agrees. Joint energy laws
across all shells are not required.

## Disjointness away from the common mode

For h=r+1≠0 the three absolute coordinates of h p+nc are strictly
decreasing and positive. Their maximum is |h|p₁+n sign h. Its
residue modulo 3 recovers sign h. Subtracting n times that
sign recovers |h|p₁. The intervals [42nd,45nd) for d=1,…,5
are disjoint since 45d≤42(d+1) for d≤5. Thus the maximum determines h and
p₁, and the two smaller magnitudes recover p₂,p₃. For a given
p,h, a signed permutation taking the wave to a specified pair
{±k} is unique up to overall negation. The two such rotations
give the same real polarization line.

It follows that there are M=24n³ equally weighted blocks with
seven distinct high-frequency pairs in each, disjoint between
blocks. The low-frequency pairs, after rotation, are on the
three coordinate axes. Together their transverse real sine and
cosine modes span a space of dimension at most 3·2·2=12.

## Spectral calculation on the terminal branch

The full convolution extends the companion table to

    r                  −3  −2  −1   0   1   2   3   4
    c_r=E_{φ₁}|B_r|²     1   2   2   3   3   2   2   1
    v_r=P|B_r|²         0   0  −2   0   0   2   0   0 .

The same permutation rule gives the derivative row for every r.
The odd bias leaves the even moments unchanged. Thus
E_{μ_±}|B_r|²=c_r±δ v_r and the expected total squared output
norm is 2 n^(2/3) Σ_r c_r=32 n^(2/3). In the next three
paragraphs measure squared energies in units of n^(2/3).

Under μ₋ the low-frequency projection captures 4+4δ. Its
complement has energy 28−4δ, so using at most 12 directions
suffices for the target 28. Under μ₊ the *entire* low-frequency
space captures only 4−4δ. By homogeneity distinct frequencies
up to sign are uncorrelated, and each normalized real sine and
cosine pair has identical eigenvalues. Disjointness therefore
bounds every high-frequency eigenvalue by 3/M.

The entire affine regression improvement is at most 32η²<δ.
For clarity, take as reference the joint law of p,R and φ₁
coordinates. Both actual laws preserve the reference input
covariance, and E[N⊗u]=η E_ref[(N tanh G)⊗u] by parity and
the order-four signed perturbation conditional on p,R. Both
variables are centered by homogeneity and mean-freeness. The
squared regression norm is bounded by η² E_ref ‖N tanh G‖²
by orthogonal projection. This argument permits singular input
covariance.

For any d-dimensional output subspace, even giving it credit for
the whole low-frequency space in addition, its raw captured energy
is at most 4−4δ+3d/M. The affine part can only increase this by
δ. Hence the minimum absolute squared error for μ₊ is at least

    28 + 3δ − 3d/M .

## Filling the earlier flux cuts

Use extra branches common to both laws. For each dyadic
s=1,2,…,n/2 (powers of two only), take the branch with probability

    π_s = [(s/n)^(1/3)+s^(−1/3)]/32,    t_s = (F/(2s π_s))^(1/3) .

The sum of these probabilities is less than 9/32 by the geometric
series with ratio 2^(−1/3)<4/5. Take a real field whose positive
Fourier coefficients and their complex conjugates are specified by

    P=(−s,2s,0),   Q=(s,0,0),
    u_P=t_s(1,1/2,0),   u_Q=i t_s e_z,   u_{P+Q}=t_s e_z .

Randomize by a uniform torus translation and a uniform signed
permutation. Only the ±P waves advect, with derivative magnitude
s on all the other four modes. The eight distinct output waves are
±Q, ±(Q+P), ±(Q−P), ±(Q+2P), with polarization e_z and coefficient
magnitudes s t_s². All survive the projections. The only nonzero
real transfers are the contributions +2s t_s³ at the Q pair and
−2s t_s³ at the Q+P pair. Multiplication by π_s therefore supplies
exactly F across each cut s≤m<2s, and zero outside this interval.

Write D n^(2/3) for the total expected squared output norm of all
these branches, including their probabilities. Then

    D = 8 (F/2)^(4/3) Σ_s (s/n)^(2/3) π_s^(−1/3)
      ≤ 8·32^(1/3) (F/2)^(4/3) Σ_s (s/n)^(5/9)
      < 8·4·(2^(−26))^(4/3)·3 < δ/4 .

Here the geometric ratio 2^(−5/9) is less than 3/4. The expected
kinetic energy of branch s, including its probability, is

    (13/4) π_s t_s² ≤ 4π_s^(1/3) (F/2)^(2/3) s^(−2/3) < s^(−2/3) .

It contributes only to the dyadic shells beginning at s and 2s.

## Setting the relative accuracy scale

A common branch with no modal work moves the relative squared
tolerance from 7/8 to 1/100. With probability 1/8 take waves
p₀=n e₂, q₁=n e₁ with real coefficients

    u_{p₀}=α n^(−1/3)e₁,     u_{q₁}=α n^(−1/3)e₃,
    α=(2·692)^(1/4) .

Add the conjugates, then randomize by translation and a signed
permutation. Here exactly four output waves ±p₀±q₁ have
coefficient magnitude α²n^(1/3), all transverse. Their supports
are disjoint from the inputs, so all modal transfers are zero.
The contribution to the squared norm is 692 n^(2/3), contained
in a fixed real subspace of dimension at most 24 (six unoriented
wave pairs, two transverse components and two quadratures).
The input contributes less than 10 n^(−2/3) in shell n.

Omitting this branch gives the same separation at relative
squared error 7/8, with even smaller upper bounds. In either case
the tolerance is selected inside a narrow interval. It is not a
claim that a single pair of laws separates at all tolerances.

## Completing the exact energy profile

In the terminal branch the unconditional expected input energy is
at most (2·5+4)n^(−2/3)/4, since the coordinate variances remain
one. On every dyadic shell beginning at s≤128n this is at most
112 s^(−2/3), using 128^(2/3)<32. The earlier flux branches
contribute at most 3 s^(−2/3) to each such shell since at most
two neighboring branches can contribute. Hence all remaining
amounts to reach 1024 s^(−2/3) are strictly positive.

Use probability 1/8 for a single-wave branch. Choose a dyadic
shell with probabilities proportional to 1/s, then a uniform wave
pair there, a uniform unit real transverse polarization on its
circle, a uniform phase and coefficient magnitude one. Add the
conjugate. This contributes ≤1/(8s) to each required shell.
Every wave pair and transverse direction has positive variance
in each real quadrature, so the combined input covariance is
positive definite.

Write L_s for the remaining energy deficit on each shell, so
898 s^(−2/3)≤L_s≤1024 s^(−2/3). Use the entire remaining probability
π>7/32 for a shear on one uniform coordinate axis e_j with
a uniform unit real transverse polarization b. At each positive
wave s e_j give it coefficient √(L_s/π) exp(i θ_s)b with independent
uniform phases, and add the conjugates. Both new branches have N=0
identically. They are homogeneous and cubic symmetric, and the
last branch attains the exact energy target on every dyadic shell.

These additional branches are coupled identically. They do not
change the equalities of measured laws. Across all branches the
common expected squared update norm is (700+D)n^(2/3).

## Comparing the budgets

Use n^(2/3) as the squared-energy unit. The target threshold is
(700+D)/100=7+D/100. For the easy law capture the entire common
four-wave output on its branch and the low-frequency axis modes
on the terminal branch. Output zero on the other branches. This
uses at most 24+12=36 directions by this crude count, and 24
when the polarizations are taken into account. A fixed quadratic algorithm
achieving this without a branch label is given below. Its overall
error is

    (28−4δ)/4+D = 7−δ+D < 7+D/100 .

For μ₊ discard the nonnegative error of every common branch.
Whatever directions and affine map are chosen, the terminal
branch alone contributes at least

    (28+3δ−3d/M)/4 = 7+3δ/4−3d/(4M) .

For d≤Mδ/2 this exceeds the threshold since D<δ/4. This proves
the claimed separation. The margin is uniform in n. For example
the same conclusions hold if the relative squared tolerance
changes by at most δ/10000 in either direction.

## Twelve common directions and twelve more

At the common four-wave branch there are six unoriented output pairs.
At each one the polarization can only point along the **missing**
coordinate axis. Signed permutations act transitively on the pairs.
Translation invariance makes the two quadratures orthogonal and
equally weighted. Thus the common branch has exactly twelve eigenvalues
$692/12$, including its probability.

The terminal axis outputs have three pairs, two transverse axes and two
quadratures. Signed permutations preserving each axis give scalar
covariance on the transverse plane. Thus their twelve eigenvalues on
the easy law are $(1+\delta)/12$ after including the branch probability.
They are larger than all the terminal high eigenvalues, bounded by
$3/(4M)\le1/32$. The two sets of twelve directions are orthogonal.

Discard other branches' nonnegative errors. The common branch gives
zero affine improvement because input and output supports are disjoint
and the field is homogeneous. Terminal affine improvement is at most
$8\eta^2$ in the unconditional energy units, by the reference regression
bound. With 23 directions the raw combined error is at least
$7-\delta+(1+\delta)/12$. Even after subtracting $8\eta^2$ this exceeds
$7+D_n/100$. The 24-direction upper bound follows by the circuit below.

## A real circuit

At an unordered pair of axes take $p=ne_i,q=ne_j$ with $i<j$ and let
$m$ be the remaining axis. Set

$$
 a=e_j\cdot u_p,\quad b=e_m\cdot u_q,\quad
 c=e_m\cdot u_p,\quad d=e_i\cdot u_q,\qquad
 A=a+\mathrm{i}c,\qquad B=b-\mathrm{i}d .
$$

With the Fourier convention of the note the $e_m$ components of
$N_{p+q}$ and $N_{p-q}$ are respectively

$$
 \mathrm{i}n(ab+cd),\qquad
 \mathrm{i}n(-a\overline b+c\overline d).
$$

On the common branch only $(a,b)$ or only $(c,d)$ can be active.
The two parentheses therefore equal $AB$ and $-A\overline B$.
On all other branches at least one of $u_p,u_q$ is zero, so the same
circuit returns zero. Four real products of the real and imaginary
parts of $A$ and $B$ produce both quantities. The three unordered
pairs use twelve real products.

For the terminal low mode n e_j, use all blocks (p,R) with
Rc=e_j, choosing the signed representative of each unoriented
block that has this property. Put P=Rp, A=Ra, B=Rb. On that
block define the linear probes

    U_s = e_j·u_{−sP} ,
    V_{s,m} = e_m·u_{sP+n e_j},           s=1,2,   m≠j .

Every X input pair {±sP} is exclusive to its block, since
absolute sorted coordinates recover s and p as before and
there are no ties. Every V pair is exclusive by the high-wave
disjointness argument. The U and V sets are disjoint by their
residues modulo 3. Thus on a terminal sample only probes in one
block can be nonzero. Direct convolution gives the low output
component in direction e_m, m≠j, by the fixed expression

    i n Σ_{s=1,2} [ Σ_blocks U_s ] [ Σ_blocks V_{s,m} ] .     (5)

In fact, only the two decompositions
−sP+(sP+n e_j)=n e_j arise, and A·(sP+n e_j)=n,
A·e_j=1 and B·e_j=0. If the actual
rotation is the negative of its representative, both observed
polarizations are sign-reversed and the coefficients conjugated.
The contraction still holds because both signs enter the product.
The observed Fourier coefficients already include the n^(−1/3)
factors. The earlier flux, four-wave and last shear branches
occupy only modes with a zero coordinate, whereas the probes
here require three nonzero coordinates. A single-wave branch
cannot hit both U and V. Thus (5) vanishes off the terminal branch.

The terminal low output formula needs $3\cdot2\cdot2=12$ complex
products. For each use the three real products $ac,bd,(a+b)(c+d)$ to
multiply $(a+\mathrm{i}b)(c+\mathrm{i}d)$. Total cost is $12+36=48$.
The direction and linear-operation conventions are unchanged. In
particular the long linear sums still touch a cubic number of modes.

Conversely any circuit whose only nonlinear operations are d
binary scalar multiplications has an affine-plus-d-directions
output, by expressing all intermediate values in the affine
span of the inputs and the product-gate values. Hence the same
lower bound applies to that circuit class, irrespective of depth.
An O(K³) multiplicative upper bound for every input follows from
evaluating the velocity and its derivatives on a (4K+1)³ grid,
multiplying pointwise and recovering the projected Fourier
coefficients by linear operations. The grid resolves the full
degree-2K product exactly.

## Hard law, including affine improvement

Let $H$ be the orthogonal span of all seven high pairs per terminal
block and their polarizations. No other branch contributes to the
update on $H$ as the earlier and common waves have a zero coordinate.
The single-wave and shear branches have zero update. No frequencies
need be distinguished by the affine decoder beyond the usual Fourier
decomposition. Homogeneity makes all covariance blocks diagonal across
wave pairs. At any given nonzero frequency, the complex covariance
with conjugation has the same diagonal entries as either real normalized
quadrature for a single real polarization. The mixed covariance in
this calculation is real, so there is no quadrature mixing.

Only the companion high frequency $k_0=p+nc$ and its rotated copies
admit nonzero mixed covariance with the input in $H$. Indeed the one
triad bias has nonzero expectations only on the low mode and $k_0$.
For one oriented $k_0$ in a fixed block, in the terminal polarization,

$$
 E_{\,\rm block}\big[\overline{u_{k_0}}\,N_{k_0}\big]=-2F.
$$

To see the factor, the low pair contributes $4F$ before the terminal
branch probability. The opposite transfer at the companion pair
equals $-4F$, split equally over the two signs. The imaginary part
vanishes under conjugation of the Gaussian coordinates in the biased
integral, since the imaginary integrand before the bias is even and
$\tanh G$ is odd. The signed fourth derivative has zero action on
cubic moments. The same real covariance holds for either representative
of a signed block. Both stated factors of $n$ in $u,N$ cancel.

Thus the unconditional scalar cross covariance is $-F/(2M)$. Input
variance in the terminal polarization is $n^{-2/3}/(4M)+c_n$, where
the single-wave contribution $c_n$ is

$$
  c_n=\frac{1}{16(32n)P_n Z_n},\quad
  P_n=\frac{(128n-1)^3-(64n-1)^3}{2},\quad
  Z_n=\sum_{s=1,2,4,\ldots,128n}\frac1s.
$$

Indeed all $k_0$ lie in the dyadic shell starting at $32n$, and uniform
polarization contributes $1/2$ to a specified transverse component.
The covariance is diagonal on that line and its orthogonal complement.
No earlier or common inputs occur at $k_0$, and no other terminal
coordinates occupy it. The regression correction, summed over two
quadratures per block in $M$ blocks and divided by $n^{2/3}$, equals

$$
  A_n=\frac{2F^2}{1+4M n^{2/3}c_n}=2F^2+O(n^{-1/3}).
$$

Before this correction the hard high energy is $7+\delta$.
Every high residual eigenvalue is at most $3/(4M)$. At $r=1$ both
quadratures per block still attain this value as their cross
covariances vanish. This gives at least $2M$ top directions.

Put

$$
 q_n=\left\lceil\frac{4M}{3}\left(\delta-A_n-D_n/100\right)\right\rceil .
$$

It lies between 1 and $2M$ by the existing bounds on $F,D_n$.
Projecting just onto $H$ gives $d_+\ge q_n$. Conversely take $q_n$
of the $r=1$ high directions and all occupied output coordinates outside $H$,
using the optimal affine fit on $H$. This gives

$$
  q_n\le d_+\le q_n+24+48J.
$$

Indeed each earlier scale adds at most twelve real axis directions
at each of the scales $s,2s$, twelve directions at $(2s,-2s,0)$
up to signed permutations, and twenty-four at $(-s,4s,0)$. Axis
directions are shared between neighbors. Counting the terminal axis
at $n$ and the common branch as well gives the bound. Only the
$O(1+J)$ remainder is needed.

Finally write $s=n2^{-l}$ for $l=1,\ldots,J$. Each summand of $D_n$
is bounded by $8\cdot32^{1/3}(F/2)^{4/3}2^{-5l/9}$ and tends to that
value for fixed $l$. Summing the geometric limit proves the stated
constant. No dynamical stationarity or physical scaling is used.


### Exact large-cutoff count

In fact for this ensemble and every $J\ge 15$,

$$
 d_+=q_n+12+48J .
$$

Here is why the logarithmic correction has that size. Put
$e_s=(F/2)^{4/3}(s/n)^{2/3}\pi_s^{-1/3}$. Before affine
regression, each of the four unoriented output pairs on an earlier
branch contributes $2e_s$ across its cubic orbit, in the units above.
Uniform translation gives equal sine and cosine variance and zero
cross-frequency covariance. For an axis the stabilizer includes the
two transverse sign changes and the swap of transverse coordinates,
giving two equal transverse variances. On a two-coordinate output
only the missing axis is polarized. There are therefore

* $12(J+1)$ dimensions on the axes from 1 to $n$, including the
  terminal axis,
* $12J$ dimensions from pairs of type $(2s,-2s,0)$, and
* $24J$ from pairs of type $(-s,4s,0)$.

The common four-wave branch adds no dimension here when $J\ge1$.
It occupies precisely the first two-coordinate type at $2s=n$.
Every listed raw eigenvalue is at least
$(F/2)^{4/3}n^{-2/3}/12$ since each orbit of a pair has at most
24 real directions and $\pi_s\le1$.

Only the axial pairs can correlate with inputs outside the high
space. On each such pair, signed permutations imply that the
cross-covariance is scalar transverse, and central inversion
makes it real. Its trace is determined by the signed work. The
earlier transfers cancel successively, including at the terminal
axis, leaving only the unit axis. Even there at least half the raw
variance survives affine regression. To see this, only the branch
$s=1$ contributes output on this axis. Its input energy there is
less than one, whereas the final shear alone contributes at least
898. Both input covariances on the axis are scalar in the same
twelve real coordinates. Cauchy–Schwarz on the contributing branch
bounds the fraction removed by the ratio of its input variance to
the whole input variance.

This count has an exact threshold. Let
$\lambda=3/(4M)=1/(32n^3)$ and $b_n=\delta-A_n-D_n/100$.
Let $z_i$ list the positive residual eigenvalues outside the high
space in the scaled units. The following formula also covers $J=0$,

$$
 d_+=\left\lceil\frac{b_n+\sum_i\min(z_i,\lambda)}
                              {\lambda}\right\rceil .         \tag{6}
$$

Indeed the high residual energy exceeds the target by $b_n>0$.
Keep the $z_i>\lambda$ first. Then the $2M$ high eigenvalues
at $\lambda$ suffice to cover the remaining excess. There are
at most $24+48J$ outside eigenvalues and $b_n/\lambda<n^3/64$,
so even $24+48J+q_n\le 2M$ for all $J\ge0$. The ordered tail
formula in [the increment proof](INCREMENT_BUDGET.md) proves (6).

For direct evaluation take $e_t=0$ when $t$ is not an earlier
dyadic scale, and put $V_1=2(1024-10/(13\cdot8Z_n))$.
The table gives multiplicities and the **sum** of the eigenvalues
in each group. A bracket is one if the condition holds and zero
otherwise. Use each dyadic $t$ in the indicated set once.

| Type | Indices | Multiplicity | Sum |
|---|---|---:|---|
| Axis | $1\le t\le n$ | 12 | $2e_t+2e_{t/2}+(1-\delta)[t=n]-F^2[t=1]/(V_1 n^{2/3})$ |
| Diagonal | $\{2,4,\ldots,n\}\cup\{n\}$ for $n\ge2$, just $1$ at $n=1$ | 12 | $2e_{t/2}+692[t=n]$ |
| Unequal nonzero components | $1\le t<n$ | 24 | $2e_t$ |

Indeed $V_1$ is the expected input squared norm on the unit
axis pairs. The only nonaxial contribution in the first shell
comes from the single-wave branch, selecting ten of the thirteen
pairs. The covariance on the twelve axial directions equals
$V_1/12$ times identity and the mixed covariance there equals
$F/12$ times identity. This gives the regression subtraction
in the table, including at $J=0$.

For $J\ge1$, every outside eigenvalue after regression is at least
$\min_s e_s/12$. On each axis one contributing pair already has
orbit size 12 and contributes $2e_s$, so the possible loss of half
there is harmless. For the other pairs use their maximum orbit size
24. To quantify this, the three independent circular Gaussians
give $\mathbb E|G|=\sqrt\pi/2$ by integrating their radii and
the combined phase. Hence

$$
 2^{-27}<F<2^{-26}.
$$

Indeed the mean modulus is between $7/8$ and 1, and
$x(1-\tanh x)\le2xe^{-2x}\le1/e<3/8$ for $x\ge0$.
For $J\ge 15$, using $\pi_s\le1/16$,

$$
 n^3 e_s\ge n^{7/3}(F/2)^{4/3}16^{1/3}>1/2>3/8.
$$

Thus all $z_i>\lambda$. For $1\le J\le14$, the 24 directions of
type $(-1,4,0)$ each have $z_i=e_1/12$ with

$$
 \frac{z_i}{\lambda}
 <\frac83\,2^{-5/3}<\frac{23}{24}
$$

by $\pi_1>1/32$. Their combined discount in (6) is more than
one direction. So $q_n+12+48J$ is first attained at $J=15$
among $J\ge1$. For $J=0$ only the common branch and the terminal
axis contribute outside, their 24 eigenvalues still exceed
$\lambda$ after regression and $d_+=24+q_1=25$.
The onset at $J=15$ corresponds to $K=8{,}388{,}607$ and only
concerns the exact lower-order correction. The cubic lower bound
holds for every $J$, with a small coefficient.

## Increment moment estimates

For displacement h with r=|h| in [1/K,1], the exact shell
energies and |exp(i k·h)−1|≤min(2,|k|r) bound the second moment
by a constant times

    Σ_s s^(−2/3) min(1,sr)² = O(r^(2/3)) .

For the lower bound choose the largest dyadic s≤1/r and a
coordinate j with |h_j|≥r/√3. Such a shell is available because
1/r≤K. Then 1/(2√3)≤s|h_j|≤1. The last shear branch alone
contributes at least (4/3)L_s [1−cos(1/(2√3))], giving the
matching lower bound. Jensen then bounds the absolute third
moment from below by a positive constant times r.

For the matching upper bound, the final shear branch has
deterministic increment bound C Σ_s s^(−1/3) min(1,sr)≤C′ r^(1/3).
The one-wave branch contributes O(Σ_s s^(−1) min(1,sr)³)=O(r)
to the absolute third moment. So do the earlier flux branches,
since π_s t_s³=F/(2s) and only finitely many modes occur in
each. The common four-wave branch and the terminal branch each
contribute O(n^(−1) min(1,nr)³)
since α is fixed and the terminal branch has |a|≤√5 and uniformly
bounded moments in its six coordinates. All geometric sum estimates follow by splitting at 1/r.

## The signed spherical third moments

Write σ for probability measure on the unit sphere, Δ=u(x+re)−u(x),
and

    Y(r) = ∫ E[(Δ·e)|Δ|²] dσ(e),
    L(r) = ∫ E[(Δ·e)³] dσ(e).

For every r>0 the following bounds hold,

    |Y(r)/(−4Fr/3) − 1| ≤ r²/10 + 6/(43nr)² ,
    |L(r)/(−4Fr/5) − 1| ≤ r²/14 + 10/(43nr)² .              (2)

Only individual equal-time averages are involved. These estimates
use no dynamical balance equation. To derive them, define
T_k = E Re(conjugate(u_k)·N_k). After rotations, the gain and
loss of each earlier branch lie on coordinate axes of lengths
s and 2s. The adjacent branches therefore cancel exactly in the
expected radial transfer measure, including the last transition
at n. The terminal remaining negative transfer is at length
|p+nc|≥43n. More precisely, for any real radial test f,

    Σ_k T_k f(|k|) = F [f(1) − E_p f(|p+nc|)] .              (3)

For a homogeneous solenoidal smooth field, setting
d=u(x+h)−u(x), differentiation gives

    div_h E[d |d|²] = −4 Σ_k T_k cos(k·h) .

Indeed in the expansion the terms with scalar |u|² at one
point and the vector u at the other have zero divergence by
homogeneity and incompressibility. The two mixed products leave
−2 times each of E[u(x)·(u·∇u)(x+h)] and the correlation with
the points interchanged. The velocity can absorb the two
orthogonal projections in Fourier space. Integrating on the
ball and dividing by its surface area gives

    Y(r) = −(4r/3) Σ_k T_k B(|k|r) ,
    B(t) = 3(sin t−t cos t)/t³,      B(0)=1 .

This is the normalized unit-ball cosine average. In particular
|1−B(t)|≤t²/10 from the unit ball coordinate second moment 1/5,
and |B(t)|≤6/t² by the explicit formula for t≥1 and |B|≤1
otherwise. Equation (3) proves the first estimate.

For completeness, the kinematic identity connecting the two
averages is

    L(r) = 3 r^(−4) ∫₀ʳ s³ Y(s) ds .                        (4)

One can regard the periodic field as a homogeneous field on
Euclidean space and average over O(3) rotations and reflections.
This produces precisely the two spherical averages above. For the
averaged field the tensor E[u_i(x)u_j(x)u_k(x+re)] has the form

    A e_i e_j e_k + B₀ δ_{ij}e_k + C (δ_{ik}e_j+δ_{jk}e_i)

by the stabilizer of e and symmetry in i,j. Its trace on i,j
is a bounded divergence-free radial vector, so A+3B₀+2C=0.
Divergence in k gives B₀′+2(B₀+C)/r=0 in the δ_{ij} component.
Expanding the increment cube and using oddness of this tensor
under e↦−e yields L=−12 B₀ and the moment with one longitudinal
and two identical transverse factors is 2(B₀+2C)=(rL)′/6.
Thus Y=L+(rL)′/3, proving (4). Integrating the first error
bound proves the second one in (2). The field ensemble itself
requires only the finite cubic symmetry used above.

### Scope

The construction has a dyadic expected energy law and a constant
mean transfer over a growing range. Both are ensemble properties.
It uses sparse realizations, with pure shear branches and a separate
branch for each earlier transfer scale. The terminal interactions
can have frequency ratios of order 45 or larger. The signed
third-moment laws concern **angular averages**. No stationarity,
continuous rotational symmetry, Navier–Stokes dynamics or
universal turbulence mechanism is asserted. The cost concerns fixed output directions across
samples. A decoder selecting its output support adaptively could
avoid this argument. For fixed arithmetic circuits only binary
multiplication gates are charged, and linear operations are free. The tolerance is a fixed fraction inside a narrow
spectral gap.

Run `python3 -B checks/verify_cubic_gap.py` for direct checks of the
convolution, transfer-preserving scaling, uncut variance split,
signed permutation orbits for four sizes, earlier transfer shells,
threshold arithmetic, and spherical third moments through order
seven by direct angular polynomial integration on two sample
triads. The independent circuit checks use both orientations,
96 common phase cases, 3,504 terminal inputs, 21 regression scales
and the orbit counts. The proof of the gap applies to all n=2ᴶ.

The separate core module `lean/core/IncrementGap.lean` states the
three-site determinant identity in a commutative ring, the signed
test-weight response, scale cancellation and integer budget
implications. Here is the link to real-valued losses. In the
notation of that module take q=1, extra=M. The easy side's
worst slack is at D=1/8192, where the loss bound scaled by
8192 M is 57341 M. On the hard side use the floor of 8192 M
times the scaled loss. Its lower bound 57347 M−6144 d is
already integral, and using the largest allowed D on the right
of the accuracy condition is conservative. This justifies the
two integer tests without requiring rational physical energies.
The probability, projection and dynamics arguments here are
mathematical proofs outside Lean.

[Paired time observations](TIME_INCREMENT.md) break the ambiguity
at the first nonzero order of a lag covariance. In contrast, for
these special shears under untruncated Euler, the simultaneous
two-increment laws continue to match at every single time.
