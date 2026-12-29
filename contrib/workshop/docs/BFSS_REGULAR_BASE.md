# Half-size products inside the BFSS double commutator

At Workshop `12ee25dc0340120aedd90e29d6cfc455306bcca3`, the
[manuscript](../note/note.tex#L631-L640) and
[classification note](BRACKET_CLASSIFICATION.md#L46-L53) use three
blocks and a fixed background. Lean proves the
[unrestricted](../lean/mathlib/Unification/BracketClassification.lean#L690-L704)
and [Hermitian](../lean/mathlib/Unification/BracketClassification.lean#L830-L842)
identities and a [separated-rank bound](../lean/mathlib/Unification/BracketClassification.lean#L950-L967)
for the former linearised interaction. Here is a two-block written
argument. It also deals with rational programs that cannot be run on
the fixed slice. The [prior-art survey](ZEITLIN_PRIOR_ART.md#L83)
already discusses the exponent for unrestricted inputs.

## Statement

Let $F(X,Y)=[X,[X,Y]]$ on $N$ by $N$ matrices, $N\ge2$, and
$m=\lfloor N/2\rfloor$. One evaluation, with affine encoding, yields
the product $AB$ of two arbitrary $m$ by $m$ matrices in each model.

* On all matrices the identity works over every field $K$.
  Trace-free inputs work too, except at $N=2$ in characteristic two.
* On complex Hermitian matrices viewed as a **real** vector space, the
  product is of arbitrary **real** matrices. The inputs may be trace-free.

In each allowed case over an infinite field ($K=\mathbb R$ in the
Hermitian model), suppose a rational straight-line program computes
$F$ formally, with $L$ nonscalar products or divisions
and free affine operations as in the
[manuscript](../note/note.tex#L129-L149). Then

$$ R_K(\mathrm{MM}_m) \le 2L. $$

Indeed there is an affine substitution at a common regular point of
the program whose readout equals $AB$ up to a free affine correction.
Both statements extend to a component $\sum_i c_i F(X_i,Y)$ with
independent coordinates and at least one nonzero $c_i$, hence to the
summed bosonic force with either overall sign. Scale that coefficient
to one. Other $X_i$ can be held fixed, giving only affine terms in the
encoded inputs because $F$ is linear in $Y$. The self term $F(Y,Y)$
is identically zero.

## Two blocks

Use blocks of sizes $m,m,N-2m$. Omit an empty last block. At a base
$(H,Z)$ encode $X=H+U,\ Y=Z+V$, with $U_{12}=P$, $V_{21}=Q$ and
all other perturbation blocks zero for now. In

$$ F(X,Y)=X^2Y-2XYX+YX^2 $$

discard the constant and linear terms in $U,V$. In block $(1,1)$
the pure $U$ term vanishes since $U^2=0$ and $UZU$ has only column
block 2. The same holds for the cubic term with $V$ replacing $Z$.
The remaining mixed term is

$$ \big((HU+UH)V-2(HVU+UVH)+V(HU+UH)\big)_{11}
   = (H_{11}P+PH_{22})Q-2PQH_{11}. $$

Thus if $H_{11}=tI$, $D=H_{22}-tI$ invertible, take
$P=AD^{-1},\ Q=B$. The result is $AB$. The discarded affine part
is precisely block $(1,1)$ of

$$ F(H,Z)+[H,[U,Z]]+[U,[H,Z]]+F(H,V). $$

For a single evaluation take $H=\operatorname{diag}(0,I,0)$,
$Z=0$. The discarded block is zero. To impose zero trace, use
an invertible trace-zero second block when $m\ge2$ (a cyclic
permutation), or use the padding to balance the trace at $N=3$.
At $N=2$ use $\operatorname{diag}(-1,1)$ and $D=2$. In characteristic
two any trace-zero $2$ by $2$ matrix $X$ has scalar square, so
$F(X,Y)=0$ for every $Y$ in this exceptional model.

### Choosing a regular base

A formal rational program can divide by an expression that vanishes
identically on the fixed slice, even if the final answer is polynomial.
For example, on unrestricted inputs one can multiply the answer by the
first entry of $X_{21}$ and divide it back out. That entry is zero
on the displayed unrestricted slice.
Over an infinite field, exclude the zeros of the finitely many wire
denominators and divisor numerators, all nonzero polynomials in
independent input coordinates. Further nonzero polynomial conditions
may be imposed together with these. Their product is nonzero and cannot
vanish on the entire grid, by induction and univariate root counting.

Let $W$ be the first $m$ standard columns and $E$ the last $N-2m$.
Require both

$$ \det[W, HW, E]\ne0,\qquad \det[W,H^2W,E]\ne0. $$

Witness this with $H_{21}=I,\ H_{22}=D$ and all other blocks zero,
using the choices above to balance trace if needed. At $N=3$ put
the balancing entry in the padding. For trace-free $N=2$ instead
just require $H_{22}-H_{11}\ne0$, witnessed by the diagonal example
when allowed.

In the basis $[W,HW,E]$, $H_{11}=0$. The second block of coordinates
of $H^2W$ is $H_{22}$, invertible by the second determinant. Change
both inputs and the output by this same similarity. All such maps
are linear and preserve trace and commutators. At $N=2$ with just
the scalar difference condition, use the original basis. In every
case the affine substitution sends zero to a common regular input.

## Hermitian inputs without scalar extension

Take $H_{11}=tI,\ H_{22}=tI+D$ with $t$ real and $D$ real diagonal
invertible. Reflect the perturbations by setting $U_{21}=P^*$ and
$V_{12}=Q^*$. The cubic term again has zero $(1,1)$ block since three
off-diagonal factors switch blocks an odd number of times. The
quadratic part of this block becomes

$$ PDQ+(PDQ)^*+PP^*Z_{11}+Z_{11}PP^*-2PZ_{22}P^*. $$

Indeed the two mixed terms are adjoints, and the last three terms
come from $F(U,Z)$. Choose the real-linear maps

$$ P=AD^{-1},\qquad
Q=(1+i)B+D^{-1}(Z_{22}P^*-P^*Z_{11}). $$

The correction cancels the entire pure-$A$ quadratic term. Subtract
the same affine part as before. The remaining block $C$ is

$$ (1+i)AB+(1-i)(AB)^{\mathsf T},\qquad
AB=(\operatorname{Re}C+\operatorname{Im}C)/2. $$

Both operations on $C$ are entrywise. For a single evaluation use
the first diagonal example, subtracting its mean times the identity
if necessary, and $Z=0$. Again there is no affine remainder.

For a rational program in real coordinates choose a common regular
base where $H$ has simple spectrum. Its spectral discriminant is
a nonzero real polynomial even on trace-free Hermitian matrices,
as witnessed by a diagonal matrix with distinct centred entries.
Pair the $m$ smallest eigenvalues $\lambda_j$ with the $m$ largest
$\mu_j$. Choose $t$ strictly between the two groups and different
from every $(\lambda_j+\mu_j)/2$. In each orthogonal eigenplane
choose a unit vector of expectation $t$ by mixing the eigenvectors
with squared weights $(\mu_j-t)/(\mu_j-\lambda_j)$ and
$(t-\lambda_j)/(\mu_j-\lambda_j)$. Put those vectors first,
their orthogonal partners second, and any unused vector last.
In this unitary basis the required blocks hold with
$D_{jj}=\lambda_j+\mu_j-2t\ne0$. The perturbations have zero
trace and all coefficient choices use freely available exact real
constants. No Hermitian input is replaced by a non-Hermitian one.

## From a regular substitution to rank

The resulting circuit computes $AB$ and runs at $A=B=0$. Replace
$(A,B)$ by $(sA,sB)$ and work modulo $s^3$. Each wire has constant,
linear and quadratic coefficients. A multiplication $uv$ appends
just the pair $u_1,v_1$ of linear forms to a shared list spanning
all quadratic coefficients, since the other terms are
$u_2v_0+u_0v_2$. At a division $z=u/v$, $v_0\ne0$ and

$$ z_2=(u_2-z_0v_2-v_1z_1)/v_0. $$

Append the pair $v_1,z_1$. Free affine maps only combine existing
terms. The output quadratic coefficient is $AB$. Taking its mixed
part sends each product $pq$ to the two separated products
$p(A,0)q(0,B)+q(A,0)p(0,B)$, proving the stated bound. This is the
[Strassen argument in the manuscript](../note/note.tex#L263-L273).

The identity alone says nothing about executing an arbitrary program
on the fixed background. The regular-base argument uses an infinite
field and formal equality. Neither the factor two nor the half side
is asserted optimal. No claim concerns constrained trajectories,
approximation cost, or a proof in Lean.

Run `python3 -B checks/verify_bfss_regular_base.py` for
[finite exact controls](../checks/verify_bfss_regular_base.py).
They use nested commutators directly, with rational realifications
for Hermitian matrices and a negative control omitting the correction.
