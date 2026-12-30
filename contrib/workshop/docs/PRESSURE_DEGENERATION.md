# The extra product disappears at arbitrarily small error

Use the finite real arithmetic model of [Pressure and modal
curvature](PRESSURE_CURVATURE.md#exact-cost-including-the-extra-product).
For each odd $m\ge3$, put $D=m^3$. On the hard law, $D$ real
products suffice for **arbitrarily small** error, even uniform
error on the finite sample space. They do not attain zero error.
Consequently the least number in the closure is exactly $D$,
by the positive last covariance eigenvalue. Both measured targets
have this property, with or without the additional fixed observations.
Only the three measured markers are needed.

## A perturbed gate and two chains

Use the real affine readings $a=\epsilon a_1(s_1)$,
$b=\eta b_2(s_2)$ and $c=c_3(s_3)$ as in the exact construction.
Choose $c$ injective and the projections $a,b$ so that $p=ab$ is
never zero and $P=p^2$ takes $N=m^2$ distinct positive values as
$(s_1,s_2)$ varies. Indeed the vectors of the $m$ roots are
distinct even up to sign. The equality of two products of
squared real projections for two different sites is a proper
polynomial condition on the two projection vectors. One can
annihilate a discrepant first factor without annihilating the
other, or do the same at the second marker. Avoid the finite
union of these zero sets. The signs cancel in $P$.

Write $c_i$ for the values on the $m$ slices of the last
coordinate, indexed from zero. Use a real polynomial $G$ of
degree exactly $m-2$ such that $G(c_0)\ne0$ and the numbers
$G(c_i)$ for $i\ge1$ are positive, with the intervals

$$
 [G(c_i)\min P,\ G(c_i)\max P]\quad(1\le i<m)
$$

pairwise disjoint. To obtain one, interpolate the $m-1$
values $G(c_i)=R^{i-1}$ at $i\ge1$. Take $R>\max P/\min P$.
The leading coefficient and $G(c_0)$ are nonzero polynomials
in $R$, since the Lagrange cardinal polynomials have degree
$m-2$ and are nonzero at $c_0$. Avoid their finitely many roots.
Write $H=P G(c)$.

The first $m-1$ products give $p,pc,\ldots,pc^{m-2}$.
For a real parameter $\delta\ne0$ spend one more product on

$$
       r_\delta=(pG(c))(c+\delta p)=p cG(c)+\delta H.
$$

Only this gate will retain a component of the wrong sign parity.
For any set $S$ of at most $m-1$ slices, interpolate $cG(c)$
on $S$ by a polynomial $I_S$ of degree at most $m-2$. The
free linear reading

$$
       R_S=(r_\delta-pI_S(c))/\delta
$$

then equals $H$ on $S$. It may diverge elsewhere. Whenever
an available function $Q$ vanishes off $S$, multiplying by
$R_S$ gives **exactly** $HQ$ on the entire sample space.
Iteration thus gives $H^j Q$ for one product per step.

Use these two chains.

1. For $S=\{1,\ldots,m-1\}$ take $Q=p(c-c_0)$. Form
   $H^j Q$ for $1\le j\le (m-1)(N-1)$.
2. For $S=\{0,1\}$ take $Q'=p\prod_{i=2}^{m-1}(c-c_i)$.
   Form $H^j Q'$ for $1\le j\le N-1$.

Both seeds are free readings of the first $m-1$ gates, including
when $m=3$. Neither needs a separate multiplication. The count
is $m+(m-1)(N-1)+(N-1)=D$.

## Why these gates suffice in the limit

All chain outputs are independent of $\delta$. In the limit,
$r_0$ and the first $m-1$ gates span $p$ times arbitrary functions
of the slice, since $cG(c)$ has degree $m-1$. Divide the limiting
gate functions by $p$ for this proof of independence only.

Consider the first chain together with arbitrary slice constants.
A dependence would make a polynomial
$B(X)=\sum_{j=1}^{(m-1)(N-1)}b_j X^j$ constant on each of the
$m-1$ sets $G(c_i)P$, since $c_i-c_0\ne0$ there. Each set has
$N$ distinct points and the containing intervals are disjoint.
Rolle's theorem gives at least $(m-1)(N-1)$ distinct roots of
$B'$ unless $B$ is constant. The degree bound forces $B=0$
since $B(0)=0$. These functions therefore span all values on
slices $1,\ldots,m-1$ and constants on slice zero.

The second chain modulo this span is a nonzero constant times
the first $N-1$ positive powers of $G(c_0)P$ on slice zero.
Together with constants they span it, by ordinary polynomial
interpolation. Restoring the factor $p$, the limiting functions
form a basis of all $\epsilon\eta f(s)$, since $a_1 b_2$ never
vanishes.

Take the fixed real output vectors expressing the hidden target
in this **limiting** basis and add the free affine baseline.
At nonzero $\delta$, only the $r_\delta$ column changes. If
its output vector is $v$, the entire prediction error is
$\delta H v$. It tends to zero uniformly as $\delta\to0$ for
each fixed $m$. The readouts $R_S$ contain $1/\delta$. There is
no claim about bounded coefficients, numerical stability or
uniformity in $m$. Under any fixed bound on all coefficients of
a normalized finite circuit architecture the parameter set is
compact, so nonattainment implies a strictly positive error floor
there.

## Reproduction

Run `python3 -B checks/verify_pressure_degeneration.py` from the
repository root. The finite controls use rational surrogate readings
with the same noncollision hypotheses, and exact modular tests for
the root-based readings. The general proof above uses real
projections of the actual markers and the order structure of the
real line.
