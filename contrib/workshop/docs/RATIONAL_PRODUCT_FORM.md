# From a rational straight-line program to one shared product list

The [note's complexity model](../note/note.tex#L129-L149) charges
nonscalar multiplications and divisions, with exact field constants
and free linear operations. The
[Lean normal form](../lean/mathlib/Whole/ZeitlinHardness.lean#L39-L54)
counts products of linear forms. This is a written derivation of the
missing implication for **input-dependent denominators**, including
what changes when a division has a pole at the origin. See the
[note's proof of Theorem A(ii)](../note/note.tex#L263-L273),
which cites Strassen (1973) and Bürgisser, Clausen and Shokrollahi
(1997). All local anchors refer to Workshop
`12ee25dc0340120aedd90e29d6cfc455306bcca3`.

## Statement

Let $K$ be a field, $V,W$ finite-dimensional $K$-spaces, and let
a finite straight-line program with $L$ charged gates compute a
vector of rational functions $G$ on $V$. A division must have
denominator nonzero **as a rational function**. Choose a common
regular input $b\in V$ at which the program can be executed, with
all divisors nonzero at their actual gates. Then the degree-two
coefficient in a formal parameter $s$ has one shared product list

    [s²] G(b+s x) = Σ_{j=1}^L pⱼ(x) qⱼ(x) wⱼ,                   (1)

for linear forms $p_j,q_j$ on $V$ and vectors $w_j\in W$, over
$K$ itself. Zero-weight slots are harmless. If $G$ agrees formally
with a polynomial of degree at most two, (1) gives its homogeneous
quadratic part, independent of $b$.

For an infinite field the common point always exists. Express all
operands as rational functions in independent coordinates. Avoid
the zeros of the denominators of all wires and the numerators of
all division operands used as divisors. Their finite product is
a nonzero polynomial, and such a polynomial cannot vanish on an
entire infinite-field grid by univariate root counting and induction.
This works even if the input coordinates range over an infinite
subfield of the coefficient field. Execution then gives the indicated
rational functions by induction. This proves the regularity claim
for the manuscript's $\mathbb C$ and $\mathbb C(h)$.

## Proof with sharing

Order the paid gates topologically. Before each gate its two
operands can be written

    U(X) = c + ℓ(X) + Σ_{j<i} aⱼ Zⱼ(X),

and likewise for $V'(X)$, where $Z_j$ are previous paid outputs.
This follows by substitution through free affine operations. A
multiplication by a field constant and division by a nonzero field
constant are free. A constant divided by a variable is charged.
Constants here mean elements of the coefficient field, even if
computed indirectly. The output is a vector-valued affine readout
of the inputs and the same gate outputs. One paid result may feed
arbitrarily many later operands or output coordinates.

Work modulo $s^3$ after substituting $X=b+s x$. The coefficients
$U_0,U_1,U_2$ are respectively scalar, linear, and a linear
combination of products already on the list, initially empty.
Write $V_0,V_1,V_2$ for the second operand's coefficients.
Affine combinations preserve the invariant. A multiplication gives

    Z₀ = U₀ V₀,       Z₁ = U₁ V₀ + U₀ V₁,
    Z₂ = V₀ U₂ + U₀ V₂ + U₁ V₁.

Append $(U_1,V_1)$. At a quotient $Z=U/V'$ use $U=V' Z$.
Since $V_0\ne0$,

    Z₀ = U₀/V₀,       Z₁ = (U₁ − V₁ Z₀)/V₀,
    Z₂ = (U₂ − V₂ Z₀ − V₁ Z₁)/V₀.

Append $(V_1,Z_1)$ with multiplier $-1/V_0$ in the new coefficient
row. In particular, one division needs only **one** additional
product even though expanding $Z_1$ inside the last product might
suggest two. Pad every previous row with zero. The degree-two part
of the vector readout combines these rows into the output vectors
$w_j$. This proves (1), including $L=0$. No derivative factorials,
division by two, or duplication of shared subprograms enter.

For a tuple or direct sum of outputs use the **same** list and take
$w_j$ in the full output space. Conversely, separate programs can be
concatenated for an upper bound by adding their lengths. This gives
no direct-sum lower bound or additivity of rank.

## Exact handoff to the algebra in Lean

For a homogeneous quadratic polynomial map $Q$ the preceding result
has precisely the data of `Whole.ProductForm K Q (Fin L)`.
The converse is immediate by computing the two linear forms, paying
once for their product and using the common linear readout. Over
an infinite field the two minima coincide. Both minima are attained
because a coordinate monomial expansion is a finite witness.

Let $E:A\to V$, $F:B\to V$, $D:W\to C$ be linear. If

    T(a,b) = D(Q(Ea+Fb) − Q(Ea) − Q(Fb)),

then the two contributions for slot $j$ are

    pⱼ(Ea) qⱼ(Fb) D(wⱼ) + qⱼ(Ea) pⱼ(Fb) D(wⱼ).

This is exactly
[side_polar_product_count](../lean/mathlib/Whole/ZeitlinSide.lean#L582-L597)
and yields `Whole.Separated K T (Fin L ⊕ Fin L)`. For matrix
multiplication apply the infimum bound as in
[zeitlin_hardness](../lean/mathlib/Whole/ZeitlinHardness.lean#L153-L177).
For an arbitrary bilinear map evaluated on a joint input, set
$Q(a,b)=T(a,b)$, use the two canonical inclusions and $D=1$.
The argument works in characteristic two as well.

In the manuscript, Theorem A assumes $N\ge3$, $m=\lfloor N/2\rfloor$,
complex trace-free inputs and one of the three specified Laplacians.
On that input space $Q_N(W)=[\mathcal L^{-1}W,W]$ is homogeneous
quadratic. The [lift reduction](../note/note.tex#L234-L261) supplies
the polar restriction with both inputs in the trace-free space.
Thus an $L$-gate rational program yields $R(\mathrm{MM}_m)\le2L$.
The other direction uses a free linear stream solve and two matrix
products. In Lean the general
[Hardness predicate](../lean/mathlib/Whole/ZeitlinHardness.lean#L60-L72)
is on full matrices. A decomposition on a subspace may be used
directly with the restricted encodings, or pulled back along a linear
projection to that subspace for the projected map. Extending it that
way need not agree with an arbitrary full-space field. Keep the
[note's deviations](../note/note.tex#L1082-L1095) and any concrete
lift or inverse hypotheses separate. Total scalar arithmetic,
border-rank comparison and the physical real form are distinct steps.

## Polynomial time steps with singular internal divisions

For the [polynomial step proposition](../note/note.tex#L507-L526)
one needs care about the expansion point. A nonlinear polynomial
of higher degree generally has a different quadratic coefficient
after translation. For example $X^3/X$ computes $X^2$ as a rational
function but cannot be executed at zero. Over $\mathbb C$, adding
$X^3$ changes the quadratic coefficient at $b$ to $1+3b$.

Suppose $\Phi_h(W)=W+h Q_N(W)+h^2 R(W,h)$ with $R$ polynomial
in both variables and $\Phi_h$ computed over $\mathbb C(h)$. Choose one
**constant** regular $b$ in the complex input space by the infinite
subfield argument above. Then (1) yields a length-$L$ product list
over $\mathbb C(h)$ for

    [s²] Φ_h(b+s x) = h Q_N(x) + h² [s²] R(b+s x,h).

This translated coefficient suffices. Its polar form divided by
$h$ has a $2L$-term separated decomposition at every specialization
away from the finitely many poles and $h=0$. The total tensor
extends to $h=0$ with value $B_{Q_N}$. This gives the same border
bound. The individual factors can have poles. No exact rank
specialization at $h=0$ is needed. Choosing an $h$-dependent base
with a pole could destroy the displayed remainder estimate.

There is a related domain issue over $\mathbb C$ for an affine restriction of a
higher-degree map. Substituting the restricted inputs directly into
a rational program is valid if its divisors remain nonzero rational
functions there. If the target on the slice has degree at most two
but a divisor vanishes identically there, approximate the base by
regular bases, retaining the same direction maps. For a polynomial
target the extracted quadratic coefficients converge to those of
the restricted polynomial, giving a border bound by continuity.
This argument alone does not promise exact rank on that slice.

## Finite fields and Boolean gates

* Formal equality plus a common regular point suffices over any field.
  In particular division-free formal programs admit $b=0$.
* A formal nonzero divisor may vanish at every input of a finite field.
  For example $X^q-X$ over $\mathbb F_q$ can occur in a cancellable
  quotient. A regular point exists after passing to an infinite
  extension. A decomposition over that extension does not automatically
  give the same finite-size rank bound over the ground field.
* [BoolGates](../lean/mathlib/Whole/BoolGates.lean#L23-L32) writes any
  binary Boolean gate as a constant, two linear terms and a multiple
  of $xy$. After composition, equality on all bit strings need not
  be formal equality. Over $\mathbb F_2$, $X^2Y$ agrees with $XY$ on
  all four inputs but the extracted quadratic part at zero vanishes.
  More sharply $X^2$ is a nonzero homogeneous quadratic polynomial
  computed pointwise by the zero-gate wire $X$. It has no empty
  product list as a function. This invalidates the unrestricted
  pointwise product-form implication. Its polar is zero, so this
  example says nothing against a separate bilinear bound.
* A sufficient extra condition for polynomial programs is that every
  output polynomial and the target have degree less than $q$ in each
  variable. Grid interpolation then makes pointwise equality formal.
  For a rational program apply such a bound to the cleared difference,
  and require that the tested inputs avoid the denominators.

## What the existing files already prove

| Source | Scope |
| --- | --- |
| [MidpointUnroll](../lean/mathlib/Unification/MidpointUnroll.lean#L722-L804) and [its product-form theorem](../lean/mathlib/Unification/MidpointUnroll.lean#L903-L914) | Division-free programs with affine inputs and fan-out. Coefficient extraction over commutative rings, then a matrix product form from scale evaluations over infinite integral domains. A rational **coefficient field** does not allow divisions by input-dependent wires. |
| [OmegaNetworks.RationalCircuit](../lean/mathlib/Unification/OmegaNetworks/RationalCircuit.lean#L37-L45) and [bilinearize](../lean/mathlib/Unification/OmegaNetworks/RationalCircuit.lean#L235-L293) | Formal matrix multiplication with rational divisions counts every binary operation. Mixed derivatives give rank over the rational function field. [Exponent](../lean/mathlib/Unification/OmegaNetworks/Exponent.lean#L89-L119) passes to an exponent statement. |
| [PhysicalMatMulFloor](../lean/mathlib/Unification/PhysicalMatMulFloor.lean#L318-L350) | A linear readout of a binary cross-jet circuit has at most two separated terms per jet. |

The [exact checker](../checks/verify_rational_product_form.py) compares
the shared forward recurrence with independently cleared polynomial
identities. Run `python3 -B checks/verify_rational_product_form.py`.
These checks do not formalize existence of regular points, asymptotic
bounds or an implication between the existing Lean definitions.
