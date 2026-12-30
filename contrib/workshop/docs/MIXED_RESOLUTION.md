# An increment measured at two resolutions

Use either version of [the stationary filter construction](STATIONARY_FILTER.md).
For every fixed time, site $x$ and unit vector $v$ write

$$
 F=n^{1/3}v\cdot[U(x+h,t)-U(x,t)],\qquad
 G=n^{1/3}v\cdot[L(x+h,t)-L(x,t)].
$$

The separate laws of $F$ and $G$ agree. For the three example masks
with centers $0,2\pi/3,4\pi/3$ in the fast variable, choose
$h=\pi e_1/(468n)$ and $v=e_1$. Then

$$
 \Delta\mathbb E F^2 G^2 := \mathbb E_+ F^2 G^2-\mathbb E_- F^2 G^2
                         <-1/4000.                              \tag{1}
$$

Both channels use the **same** realization. A single residual
increment $F-G$ already distinguishes the two laws. By contrast,
for the same masks and $|h|\le 1/(2000n)$ the joint law of
the two vector increments agrees. The entire **joint** time series
of $U,L$ at one site agrees too. These results use the geometry
of the particular construction.

## A common real-coordinate calculation

Write $\xi=p\cdot R^Tx+\alpha$. With row and column indices
starting at zero, put

$$
 \begin{aligned}
 q(\xi)&=(\cos(\xi/2),\sin(\xi/2),\cos(3\xi/2),\sin(3\xi/2)),\\
 D_0&=(1,-r,0,-r),\qquad D_1=(-r,1,r,0),\quad r=1/\sqrt2,\\
 S_i(\xi)&=2q_i(\xi)q(\xi)-D_i,\qquad i=0,1 .
 \end{aligned}
$$

Let $O_i$ denote the $i$th row of $O$, and $e_i'$ the corresponding
standard row in $\mathbb R^4$. Expanding $W=COC^*$ as in the construction
gives

$$
 \begin{aligned}
 c_0 &= \sum_{i=0}^1 (D_i-e_i')\cdot O_i,\qquad
 P_i(\xi)=S_i(\xi)\cdot O_i,\\
 \sum_{s=\pm1,\pm2} x_s e^{is\xi}
     &=\sum_{i=0}^1 (2q_i(\xi)q(\xi)-e_i')\cdot O_i,\\
 Q(\xi)&=e^{3i\xi/2}(O_2+iO_3)\cdot q(\xi).
 \end{aligned}
$$

The half angles cancel in the physical quantities. The full active
and passive profiles are $A(c_0+m_0P_0+m_1P_1)$ and $B m_2 Q$.

Condition on the arm, geometry and phases, using the current uniform
carrier phase for single-time increments and the initial phase for
the whole time series. The following couplings reverse the determinant
of $O$ while preserving the indicated data.

* **Projected increments.** At up to three sites reflect on the right
  fixing the span of the $q$ vectors. This preserves the projected
  active differences since the $-e_i'$ terms cancel. It preserves
  **all passive values at these sites in both resolutions** at the
  given current phase.
* **One site over time.** Fix both top rows of $O$ and the right
  vector $q(\xi)$ by a right reflection. Their span has dimension at
  most three. This keeps the full and projected active values, both
  passive profiles and $c$, hence both trajectories at that site.
* **Full increments.** The common $Ac_0$ cancels. Among three
  sites, if a top mask is unused, flip its row. Otherwise at most
  one passive site occurs. Fix both top rows and that right vector
  by a right reflection, as above.
* **Both increments.** For two sites, if the two top masks are
  not both used, fix both $q$ vectors and the one used top row
  (if any). This keeps both vector increments simultaneously.

For a reflection depending on prescribed top rows, first condition
on these rows. The remaining rows are a uniform orthonormal frame
of their complement with the prescribed orientation. The reflection
depends only on the conditioned data and reverses that orientation.
A measurable choice is to reflect along the first coordinate vector
having nonzero projection onto the orthogonal complement of the span,
using its normalized projection as normal. The common branches are
coupled identically.

For the example masks any two distinct supports in the fast coordinate
are separated by at least $\pi(2/3-1/2-1/50)$. If $|h|\le1/(2000n)$
the change of fast coordinate is at most
$13\sqrt{45^2+27^2+12^2}/2000$, strictly smaller. The last coupling
therefore proves local joint equality in every direction.

## The mixed fourth moment

Put $a_*=v\cdot Ra$, $b_*=v\cdot Rb$, $d=p\cdot R^Th$,
$\omega=ne\cdot R^Th$, $\eta=\xi+d$, and

$$
 \overline W(d)=\int_0^{2\pi}
  (m_0(\xi)m_1(\xi+d)+m_1(\xi)m_0(\xi+d))\,\frac{d\xi}{2\pi}.
$$

For any admissible masks, $h$ and $v$, the contrast is

$$
 \boxed{\displaystyle
 \Delta\mathbb E F^2G^2 =
 -\frac5{32}\mathbb E_{p,R}
 [a_*^2 b_*^2\sin(\omega+3d/2)\sin d\cos(d/2)\overline W(d)] .}       \tag{2}
$$

In fact $\Delta\mathbb E (G+zF)^4=6z^2\Delta\mathbb E F^2G^2$
for every real $z$. Setting $z=-1$ gives the residual test.
All polynomial moments of total degree at most three agree. The
contrast persists with any independent additive noise common in
law to the two hypotheses, allowing correlated channels and assuming
finite fourth moments. Expansion shows that all lower-degree terms
cancel.

To prove (2), write $H:O=\sum_{ij}H_{ij}O_{ij}$. The Haar identity is

$$
   \mathbb E_{\det+}(H:O)^4-\mathbb E_{\det-}(H:O)^4=2\det H .
$$

Only products using every row and column once survive. Their signed
expectations are alternating by permutation symmetry and normalized
by $\Delta\mathbb E\det O=2$. There are $24$ orders per product.
Flipping an unused row gives cancellation at every lower degree.

Condition as above. Drop the deterministic marker in $G+zF$ by
lower-degree cancellation. Strip $Aa_*$ from each top row of the
coefficient matrix and $2Bb_*$ from each bottom row, interpreting
zero factors by multilinearity. Its two remaining top rows are

$$
 T_i=S_i(\eta)-S_i(\xi)+z[m_i(\eta)S_i(\eta)-m_i(\xi)S_i(\xi)].
$$

The remaining bottom block is
$w_\eta^\top(1+zm_2(\eta))q(\eta)-w_\xi^\top(1+zm_2(\xi))q(\xi)$,
where $w_\xi=(\cos\theta,-\sin\theta)$ and $w_\eta$ uses
$\theta+\omega+3d/2$. Here $\theta$ is the current carrier phase at
$x$ plus $3\xi/2$. The wedge of these two rows is

$$
 \sin(\omega+3d/2)(1+zm_2(\xi))(1+zm_2(\eta))\,q(\xi)\wedge q(\eta).
$$

Modulo $q(\xi),q(\eta)$, each $T_i$ reduces to
$-z(m_i(\eta)-m_i(\xi))D_i$. By disjointness the product of
the two mask differences is the **negative** of the integrand
in $\overline W$. Wherever it is nonzero the two passive mask
values vanish. Thus only $z^2$ survives in the determinant.

The remaining slow determinant $\det(D_0,D_1,q(\xi),q(\xi+d))$
has integer frequencies of magnitude at most three in $\xi$.
Since the masks have harmonics in $13\mathbb Z$, its mean against
the mask product factors. Its mean alone is

$$
 \tfrac12[\sin(d/2)+\sin(3d/2)]=\sin d\cos(d/2).
$$

Indeed the two diagonal $2\times 2$ column minors of the $D$ rows
are $1/2$, and cross-frequency terms average to zero. The two
arms have probabilities $1/8$, squared scales $A^2B^2$ equal to
$1$ and $1/16$, and opposite determinant signs. Restoring all factors
and extracting the mixed coefficient gives
$4\cdot(2/6)\cdot(1/8)\cdot(1-1/16)=5/32$, proving (2).

## Exact criterion for short axial offsets

Take $h=\rho e_1/n$ with $0<|\rho|<2\pi/137$. Then
$\omega$ is zero or has the sign of $d$, and
$0<|\omega+3d/2|\le(1+3\cdot45/2)|\rho|<\pi$.
Thus the sine product in (2) is positive and $\cos(d/2)>0$.
The joint **vector** increments have identical laws if and only
if $\overline W(d)=0$ for every geometry. The forward implication
uses (2) with $v=(1,\sqrt2,\sqrt3)/\sqrt6$. Neither polarization
is perpendicular to this vector since each rotated polarization
is proportional to a nonzero rational vector. The reverse implication
uses nonnegativity and the last coupling above.

For (1), use $v=e_1$. With probability $1/3$ the second original
axis maps to $\pm e_1$. Then $a_*^2\ge (42\cdot24/(27^2+12^2))^2>1$,
$b_*^2\ge9^2/(27^2+9^2)=1/10$ and $\omega=0$. Also
$2\pi/39\le |d|\le3\pi/52$, so
$|\sin(3d/2)|>1/5$ and $|\sin d|\cos(d/2)>3/20$ by
$\sin x\ge x-x^3/6$, $\cos x\ge 1-x^2/2$ on this positive range.
The change $13|d|$ differs from $2\pi/3$ by at most $\pi/12$.
On an interval of length at least $\pi(1/2-1/50-1/12)$ in the
fast variable the two relevant masks both equal four. This gives
$\overline W(d)\ge8(1/2-1/50-1/12)>3$. The other orientations
cannot cancel the contribution. Hence the magnitude exceeds
$(5/32)(1/3)(1/10)(1/5)(3/20)3=3/6400>1/4000$.

The companion check `python3 -B checks/verify_mixed_resolution.py`
expands the coefficient identities, Laurent determinants and rational
margins. The couplings and conclusions for arbitrary masks use
the proof above.
