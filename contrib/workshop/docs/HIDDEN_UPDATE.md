# Same resolved snapshot, different cost of the true update

Can identical turbulence measurements hide different computational
costs? Even the **law of the entire resolved velocity field** can do
so, if the task is to predict how it changes under the full equations.
Here are two stationary ensembles of smooth Euler flows. For one
ensemble the exact cost at 10% relative RMS error is **14 real
products**. For the other, every such circuit needs a
number of products proportional to the number of resolved modes.
Their input distributions are identical.

If **one** predictor must serve both laws, even unlimited computation
and arbitrarily many independent snapshots of the resolved velocity
cannot push the worst-case relative RMS error below $15/\sqrt{481}$,
about 68%. One sufficiently close earlier snapshot on the same path
reduces the error below 10% using only a linear operation. An additional
spatial frequency band gives a different exact test.

The ensembles are deliberately special. There is no forcing, viscosity
or mean energy flux. This is an information and arithmetic comparison
for an exact fluid equation. No assumption that turbulent flows in
nature sample these ensembles enters the result.

## 1. The question and the answer

Use the $2\pi$-periodic three-torus with normalized measure. Write
$N(U)=\mathbb P[(U\cdot\nabla)U]$ with Leray projection and the
positive sign. Take

$$
 n=2^J,\quad J\ge0,\qquad K=128n-1,\qquad M=24n^3.
$$

Let $P$ retain $\|k\|_\infty\le K$. For a solution $U$ of incompressible
Euler define

$$
 L=PU,\qquad Y=PN(U)=-\partial_t L,\qquad Z=PN(L).
$$

The input is the current snapshot of $L$. The main target is $Y$.
A Galerkin code applied to these same data evaluates $Z$. It must have
**identical** optimal performance for $Z$ in both ensembles, since
$Z$ is the same function of identically distributed data.

A width-$d$ estimate consists of one affine map of $L$ plus $d$ fixed
real output vectors multiplied by arbitrary measurable scalar functions
of $L$. Loss is expected squared spatial error divided by expected
squared target norm. RMS tolerance $\eta$ means loss at most $\eta^2$.
A real arithmetic circuit using binary products and free affine maps
has width at most its number of product gates. Indeed, inductively
every output is affine in the inputs and all scalar gate values.
We charge no data access, routing or preparation of the linear maps.

**Theorem.** There are two translation-invariant, signed-permutation
invariant, stationary laws $\sigma=\pm1$ of smooth samplewise mean-free
Euler fields. Every sample moves. At each time the following hold.

* The entire field $L$ has the same law. The entire process
  $(U,L,N(U),Y,Z)$ at any one fixed site has the same law, jointly
  with the five spatial squared norms of these fields.
* For any three sites, the two simultaneous full velocity increments
  from the first have the same joint distribution. All single-time
  velocity moments through order three agree, even mixing resolutions.
  Under a separate coupling all complex modal works agree at all
  times, for $N(U)$ against $U$ and for $Y,Z$ against $L$.
* Given the law, $Y$ is an exact function of $L$. At **every**
  $\eta\in[1/10,1/4]$ the exact widths are

$$
 d_+=12,\qquad
 d_-=\begin{cases}
 \lceil 2 M(1-\eta^2)/f\rceil & n=1,2,\\
 12+\lceil 2 M(1-\eta^2/f)\rceil & n\ge4,
 \end{cases}
 \qquad f=\frac{246017}{247234}.
 \tag{1}
$$

Thus $d_-> 3M/2$. With measured input the easy law needs **exactly
14 products at 10% RMS**, and at most 14 on the entire interval.
The hard law needs $\Theta(K^3)$ products. The widths remain the same using
the full snapshot $U$ as input with an affine part continuous
in spatial $L^2$.

* Without the label $\sigma$, the optimal worst-case loss over
  **all** measurable predictions from $L$ is $225/481$. The exact
  worst-case width curve is given in Section 6.
* At a finer cutoff $Q\ge K$, the total variation between the laws
  of $P_Q U$ is exactly $n^{-1}\#\{0\le i<n:180n+12i\le Q\}$.
  Two snapshots at any nonzero scaled lag at most one identify the
  law perfectly in exact arithmetic.

The matching statements are for the listed experiments. For example,
one scalar of extra information **together with** $L$ can identify the
law, even if that scalar alone has the same distribution. The widths
in (1) count fixed nonlinear output directions. The count of products
is bracketed using this lower bound and explicit circuits.

## 2. Four bumps and one hidden sign

Fix $r=15/16$, $z=1/256$, $\chi(1)=1,\ \chi(z)=-1$. Choose
independent fair signs $A,B$ and independently a uniform scale
$s\in\{1,z\}$. Put

$$
 E=AB,\quad F=\sigma\chi(s) E,\quad
 \delta=(1-F)/2,\quad c=s(A+rB).
$$

Given $s$, each of $(A,B),(A,F),(B,F)$ is uniform on four choices.
The joint parity is the only difference. The speed $c$ never vanishes.

With normalized angular measure choose any smooth even nonnegative
density $\kappa$ of total mass one supported on
$[-\pi/1000,\pi/1000]$. Define the real bump and its translates by

$$
 g=50\,\kappa * \mathbf1_{[-\pi/50,\pi/50]},\qquad
 g_{\theta,j}(\xi)=g(\xi-\theta-j\pi/2).
$$

Each has mean one and radius at most $21\pi/1000$. The three profiles
below have pairwise disjoint supports since the least center spacing
modulo $\pi/2$ is $\pi/12$. Each sum runs over $0\le j<4$.

$$
 H_1=\tfrac14\sum_j(1+\tfrac12\sin(j\pi/2))g_{0,j},
 \qquad H_2=\tfrac14\sum_j g_{\pi/4,j},\qquad
 H=\tfrac14\sum_j g_{\pi/3,j}.
$$

All three have mean one. In the Fourier convention
$\widehat g_m=\int g(\xi)e^{-im\xi}\,d\xi/(2\pi)$, the last two
profiles have support in $4\mathbb Z$. The first has
$\widehat H_{1,1}=-i\gamma$ with $\gamma=\widehat g_1/4>0$ and
$\widehat H_{1,2}=0$. At mode four the first two coefficients are
$\widehat g_4,-\widehat g_4$. Positivity of $\widehat g_1,\widehat g_4$
follows by evenness and the support bound. Use

$$
 X=s[A(1-H_1)+rB(1-H_2)],\qquad
 V=2H e^{i\delta\xi}/\sqrt s .
 \tag{2}
$$

Then $X$ is real of mean zero, and $X=c$ on the support of $V$.
In particular

$$
 \widehat X_1=i\gamma s A,\quad \widehat X_2=0,\quad
 \widehat X_4=-s\widehat g_4(A-rB),\qquad
 \widehat V_m=(2/\sqrt s)\widehat H_{m-\delta}.
 \tag{3}
$$

Only the sign $A$ is visible on the active low modes. The hidden
sign $B$ still affects the speed.

## 3. Euler motion

Use the block geometry of [the stationary filter](STATIONARY_FILTER.md)
with a slightly larger first component and a smaller cutoff. Independently
choose $i,j,l$ uniform in $\{0,\ldots,n-1\}$ and set

$$
 e=e_1,\quad p=(45n+3i,24n+3j,9n+3l),\quad
 a=\frac{e-p(p\cdot e)/|p|^2}{|e-p(p\cdot e)/|p|^2|^2},
 \qquad b=\frac{p\times e}{|p\times e|}.
$$

Thus $a,b$ are perpendicular to each other and to $p$, $a\cdot e=1$,
$b\cdot e=0$, $|b|=1$ and $|a|$ is uniformly bounded. Take independent
uniform phases $\alpha,\beta$. With $\xi=p\cdot x+\alpha$ and
$\psi=ne\cdot x+\beta-c\tau$, $\tau=n^{2/3}t$, let

$$
 n^{1/3} U(x,t)=aX(\xi)+
 b[e^{i\xi}+V(\xi)e^{i\psi}+\text{complex conjugates}].
 \tag{4}
$$

Apply an independent uniform signed permutation $R$ by sending $U(x,t)$
to $R U(R^\top x,t)$. Unless indicated otherwise formulas below are
before this rotation. The marker $b e^{i\xi}$ gives a phase reference.

The velocity is solenoidal. Only the $a$ part advects, and it differentiates
only the carrier $e^{i\psi}$. Since $XV=cV$, (4) solves Euler exactly
with constant pressure. On the positive passive line $mp+ne$ its
nonlinear coefficient equals $i n^{2/3}c$ times its velocity coefficient.
The opposite coefficients are conjugates. Active and marker waves have
zero response. The two passive lines and the active line are disjoint,
and the samples are mean-free with amplitude $O(n^{-1/3})$. Spatial
translation and time shift of the entire trajectory translate the
independent angles conditional on the labels, proving stationarity and
homogeneity. The passive envelope and the speed are both nonzero.

By $2\cdot48n+n<128n$ and $3\cdot45n-n>128n$, the retained active
and passive indices satisfy $|m|\le2$. Define
$X_0=i\gamma sA e^{i\xi}+\text{complex conjugate}$ and
$T=2e^{i(\delta\xi+\psi)}/\sqrt s$. The scaled fields at a point are

$$
\begin{aligned}
 n^{1/3} L &= aX_0+b(e^{i\xi}+T+\text{complex conjugates}),\\
 n^{-1/3} Y &= b(icT+\text{complex conjugate}),\\
 n^{-1/3} Z &= b(iX_0T+\text{complex conjugate}).
\end{aligned}                                                     \tag{5}
$$

Both Galerkin sidebands $\delta\pm1$ are retained. The full passive
term in (4) is $HT$, and in $n^{-1/3}N(U)$ it is $icHT$.

### Matching experiments

For a single snapshot fix $s,A,F$, the geometry and the two current
phases, using the same choices in both laws. These data have the same
distribution. In particular $\beta-c\tau$ is still uniform conditional
on all labels. Equation (5) gives exactly the same **whole** $L$.
This coupling matches any number of simultaneous readings of $L$,
including nonlinear and adaptive ones.

For the one-site process instead fix $s,A,B$, the geometry and $\alpha$.
The speed is common and $F$ flips. At the site in question shift the
initial carrier angle in one law by the difference of the two values
of $\delta\xi$. This preserves its conditional uniform distribution
and matches $T$ at the site for all time. Equations (4) and (5) give
the claimed joint path equality. It includes the five squared norms
because, writing $J_H=\int H^2$ with normalized angular measure, these are

| Field | Squared spatial norm |
| --- | --- |
| $U$ | $n^{-2/3}(|a|^2\int X^2+2+8J_H/s)$ |
| $L$ | $n^{-2/3}(2|a|^2\gamma^2s^2+2+8/s)$ |
| $N(U)$ | $8n^{2/3} J_H c^2/s$ |
| $Y$ | $8n^{2/3} c^2/s$ |
| $Z$ | $16n^{2/3}\gamma^2 s$ |

For the two full simultaneous increments condition on geometry, $s$,
$\alpha$ and time. The constant $c$ in $X$ cancels. If both active
masks occur among the three sites, at most one site uses the passive
mask. Couple $A,B$ and shift the current carrier phase as just described
there. Otherwise at most one active sign enters. Couple that sign and
$F$ together with the current carrier phase. Their conditional law is
common, and the two increments agree. This proof also works for three
initial positions moving with the particles, since along each particle
the full velocity is constant.

For moments through degree three at one time, condition on geometry,
$s$ and $\alpha$ and average out the current carrier phase. Surviving
monomials either have no passive factor, or have two passive factors
and at most one active sign. The first depend only on $A,B$, and the
second use $F$ and at most one other sign in each expanded term. This
argument applies to mixed resolutions, arbitrary sites and Fourier
coefficients.

For modal work, couple $A,B,F$ and the geometry. These three signs are
independent without conditioning on $s$, and the laws then use opposite
scales. On every passive wave, $i n^{2/3}c$ times the squared coefficient
modulus is independent of $s$ since that modulus scales as $1/s$.
This matches the entire complex work processes for $N(U)$ and $Y$
against their respective inputs. Each $Z$ wave has zero measured
velocity since $\delta\pm1\ne\delta$, so all its works vanish.
The true real transfers are zero at every mode. The couplings for
different experiments need not agree.

## 4. What the marker decodes

Represent each geometry block modulo overall sign by choosing $R$
with $Re=e_j$ for some $j=1,2,3$. Write $P_0=Rp$, $b'=Rb$.
The marker pair at $\pm P_0$ identifies its block. The three
absolute coordinates strictly decrease in the original order and
are all divisible by three. The high passive pair at
$\pm(P_0+ne_j)$ identifies its block too. Its largest absolute
coordinate is $p_1+n$, not divisible by three. The signed permutation
up to global negation is determined by the ordered absolute values
and coordinate signs. In particular there are $M=24n^3$ equiprobable
blocks with one real transverse line on each high passive pair.
The remaining passive possibility is the carrier $\pm ne_j$.

For each block use the two complex probes
$u=n^{1/3}e_j\cdot L_{P_0}/\gamma$ and
$v=n^{1/3} b'\cdot L_{P_0}$. Inactive probes vanish.
At the active representative $(u,v)=(i s A e^{i\alpha},e^{i\alpha})$.
For the actual rotation $-R$ both values are negated and conjugated.
Consequently the single scalar

$$
 D=\operatorname{Im}\big[(\sum u)\overline{(\sum v)}\big]
   =\varepsilon s A
$$

costs two real products. Here $\varepsilon=1$ in the representative
orientation and $-1$ in the opposite one. Its absolute value gives $s$.
The location of the passive line specifies $F$ without ambiguity.
The signed speed in representative coordinates is

$$
 C_\sigma=D(1+\sigma r \chi(s)F).
 \tag{6}
$$

On the positive representative passive wave the target equals
$i n^{2/3} C_\sigma$ times its input coefficient. For the opposite
orientation this follows by conjugacy, including the sign reversal
of the frequency. Hence $Y$ is a function of $L$ given $\sigma$.

No branching is needed in a product circuit. Evaluate
$\chi(s)=(2D^2-1-z^2)/(1-z^2)$ and $D\chi(s)$ with two more products.
The two values of (6) for $F=\pm1$ are now affine combinations.
Scale the shared carriers by the $F=1$ speed and all candidate high
coefficients by the $F=-1$ speed, then apply the fixed linear rotations
and constants. With one complex scalar per high line this takes at most
$4+12+2M$ real products. The unused coefficients are zero. Just the
carrier sector costs 16.

## 5. Exact width and an inexpensive approximation

The best affine fit is zero for both inputs. Translation invariance
eliminates all correlations between distinct Fourier pairs. At an
occupied target pair the simultaneous change
$(A,B)\mapsto(-A,-B)$, with the current phases fixed, keeps the
passive input and flips the response. The marker and active input
at all harmonics are disjoint from that pair. All means vanish.
The finite-mode argument extends to continuous affine probes of
$U$ by Fourier approximation in mean square.

Thus, in units of total expected power, the optimal loss at width
$d$ is the tail after the largest $d$ eigenvalues of the covariance
of $Y$. Indeed on the orthogonal complement of the chosen span
no affine fit helps. On the span the target projection is attainable
by (6) and arbitrary scalar features. In an eigenbasis an orthogonal
projector of rank $d$ has diagonal weights in $[0,1]$ summing to $d$.
The leading eigenvectors attain the largest weighted sum.

Up to a fixed factor, response power is $s(1+rE)^2$. At either
scale, the ratio of the two powers is $961:1$. Under $\sigma=+1$
the carrier $F=+1$ gets the larger power for $s=1$ and the smaller
for $s=z$. Its expected fraction is

$$
 f=\frac{961+z}{962(1+z)}=\frac{246017}{247234}.
$$

Under $\sigma=-1$ this fraction becomes $1-f$. For carrier fraction
$a_0$ the spectrum consists of

* 12 entries of $a_0/12$ on the shared carrier, from three axes, two
  transverse polarizations and two quadratures. Reflection and exchange
  of the transverse axes make the polarizations equally weighted.
* $2M$ entries of $(1-a_0)/(2M)$ on the high sector. These come from
  the distinct blocks in Section 4 and their two real quadratures.

Translation invariance makes both quadratures equally strong and
removes correlations across distinct pairs. The spectral multiplicities
therefore include both Fourier signs in real coordinates.

Since $11/12<1-\eta^2\le99/100<f$, the easy law needs all twelve
carrier directions and no others. For the hard law the carrier comes
first when $M\ge 6f/(1-f)$, first satisfied at $n=4$. In this
case the required fraction of the high sector is $1-\eta^2/f$.
Otherwise it comes first and suffices alone. This proves (1), including
the two small cutoffs. The lower bound follows from $f>99/100$ and
$\eta\le1/4$.

For an even shorter easy circuit, keep only the carrier and use
$D(1+r)$ as its speed at both scales. This saves two products. Its
relative squared loss is

$$
 1-f+\frac{900z}{962(1+z)}
   =\frac{2117}{247234}<\frac1{100},
$$

since the speed error on the small-scale carrier has factor
$2r=30/16$. Thus a single 14-product circuit works on the whole
interval, with free affine combinations. This count includes long
linear sums over the blocks.

### Why thirteen products cannot suffice at 10% RMS

There is a lower bound one larger than the width when the input
is $L$. Conditional on the geometry and discrete choices all measured
frequencies belong to $\{\pm p,\pm k\}$ before rotation, with
$k=\delta p+ne$. These two generators are linearly independent.
No sum of two listed frequencies equals $\pm k$. Translation averaging
therefore makes every homogeneous quadratic in $L$ orthogonal to
each coordinate of $Y$. Affine orthogonality holds unconditionally
as above. In particular **the first product gate cannot help directly**,
even though later gates can use it.

Indeed write any circuit with $g\ge1$ products as an affine output
plus a sum of $g$ fixed output vectors times gate values. Project off
the span of the last $g-1$ vectors. The remaining prediction is of
degree at most two, orthogonal to the projected target. The spectral
lower bound now applies with $g-1$. Hence $g\ge d_\sigma+1$. This also rules out
every circuit of multiplicative depth one, regardless of size.

There is a further obstruction at the **second** gate. Here is a
general estimate. Suppose the inputs and target are first harmonics
of a common uniform phase conditional on other variables, and the
target is orthogonal to every affine function of the inputs. Write
$\lambda_1$ for its largest covariance eigenvalue in units of total
expected target power, assumed positive. A circuit with $g\ge2$
products can explain at most
$$
 (g-2+9/10)\lambda_1                                            \tag{7}
$$
of that power. Each harmonic in this statement may have different
coefficients depending on the conditioning variables. These variables
are unavailable to the circuit.

To see this, project off the fixed output vectors of gates three
through $g$. The removed part of the target has power fraction at
most $(g-2)\lambda_1$. In the remaining output, the first two gates
allow at most an affine map, even-degree terms, and a fixed vector
times **one** product $w$ of three homogeneous linear forms. Indeed
write the first product as $q=\ell_1\ell_2$ after absorbing its
constant and linear parts into the free operations. The second is
$(a+\ell+c q)(b+\ell'+c' q)$ and its cubic part is
$q(c\ell'+c'\ell)$. The even terms are orthogonal to all odd terms
by shifting the phase by $\pi$. Dropping them cannot increase error.

Write $w=w_1+w_3$ by harmonic number. At each conditioning value
a linear factor has the form $u_j e^{it}+\bar u_j e^{-it}$.
The third coefficient of $w$ is $u_1u_2u_3$. The first is a sum of
three products each of the same absolute value as this coefficient.
Consequently $\|w_1\|_2^2\le9\|w_3\|_2^2$ by the triangle inequality
and integration. The free linear fit can absorb the projection of
$w_1$ onto the input span. Its residual $v$ has norm at most
$\|w_1\|_2$ and the third harmonic is unchanged. On any remaining
unit output direction the target coordinate $y$ has zero correlation
with the affine span and with $w_3$. Thus the maximal improvement
using this cubic, including a free linear refit, is at most
$$
 \frac{|\mathbb E[yv]|^2}{\|v\|_2^2+\|w_3\|_2^2}
 \le \tfrac9{10}\|y\|_2^2 .
$$
If the denominator vanishes the improvement is zero. Take the unit
direction parallel to the surviving second gate vector, when nonzero.
This proves (7), with no restriction on the later gates or on how
often earlier products are reused.

For (5), the phases $\alpha$ and $\theta=\delta\alpha+\beta-c\tau$
are independent uniform given the discrete variables. Condition also
on $\theta-\alpha$ modulo $2\pi$. All input and target coordinates
are first harmonics of the remaining uniform $\alpha$. The affine
orthogonality is unconditional, which is all the argument uses.
For the easy law $\lambda_1=f/12$. Thirteen products leave relative
squared error at least
$$
 1-\frac{119 f}{120}=\frac{392057}{29668080}>\frac1{100}.
$$
The 14-product bound is therefore exact at 10% RMS. The minimum
multiplicative depth is two. These first-gate and second-gate
arguments concern measured input only. The optional steady branch
in Section 8 can be discarded when proving the lower bound.

## 6. One predictor for both laws

Work on the common snapshot probability space of Section 3. Define
$Y_0$ by the same decoder with speed $D$. Then
$Y_\sigma=(1+\sigma r\chi(s) F)Y_0$. Write $S=\mathbb E\|Y_0\|^2$.
Both target powers equal $(1+r^2)S$ since $F$ is fair independent
of $s$ and $\|Y_0\|^2=8n^{2/3}s$. For every common predictor $W$
the mean of its two squared errors is

$$
 \mathbb E\|W-Y_0\|^2 + r^2 S.
$$

The midpoint $W=Y_0$ attains the lower bound for both laws. The
minimax relative squared loss is $r^2/(1+r^2)=225/481$. Extra
independent samples of $L$ cannot change this identity because their
joint law is common. Independent randomization cannot help the
unrestricted estimate either. This statement excludes training labels,
targets and repeated observations on the same trajectory.

### Exact curve with a fixed output budget

Here is a direct calculation valid at **every** $n$. Allow a width
$d$ between zero and $12+2M$, capping larger budgets there. Put
$\lambda=(1-z)/(1+z)$ and

$$
 A(t)=\frac{1+2\lambda rt+r^2t^2}{2(1+r^2)},\qquad B(t)=A(-t),
 \qquad -1\le t\le1 .
$$

These are the normalized carrier and high powers of
$Y_t=Y_0(1+t r\chi(s)F)$, using the fixed denominator $(1+r^2)S$.
They follow by averaging $s(1\pm tr\chi(s))^2$ at the two scales.
The exact minimax relative squared loss at width $d$ is

$$
 1-\min_{-1\le t\le1}\ \max_{x\in I_d}
       G(x,t),\qquad
 G(x,t)=\frac{x}{12}A(t)+\frac{d-x}{2M}B(t),
 \quad I_d=[\max(0,d-2M),\min(12,d)] .
 \tag{8}
$$

Indeed project the estimator onto the sum of the two target sectors
and enlarge its feature span there to dimension $d$. Write $x$ for
the trace of its projector on the carrier. The remaining trace is
$d-x$. Every value in the interval is realizable, using coordinate
axes and at most one rotation between a carrier and a high direction.
The spectral argument in Section 5 works for $Y_t$ too.

For a prior assigning probabilities $(1\pm t)/2$ to the two labels,
the normalized average loss is minimized by predicting the projection
of $Y_t$ onto the span. Expanding the squares gives $1-G(x,t)$.
Thus every estimator has worst loss at least (8). For attainment take
a minimizer $t_*$ of the maximum. At an interior minimum, the derivatives
in $t$ of the two endpoint quadratics that attain the maximum must
straddle zero if both are active, or vanish for a single active one.
Choose a maximizing $x_*$ with derivative zero by linear interpolation.
At $-1$ choose an active derivative $\ge0$ and at $+1$ one $\le0$,
using the inward difference quotient. For a projector with this trace
predict the projection of $Y_{t_*}$. Its loss under prior $t$ is the
tangent line to $1-G(x_*,t)$ at $t_*$, by the squared-error expansion.
That line is maximized at $t_*$, proving the claim even at a tie.

When $n\ge4$, the maximum always takes $x=\min(12,d)$.
Indeed $B(t)/A(t)$ is decreasing for $|t|\le1$ since $r<1$,
and its peak $f/(1-f)$ is at most $M/6$. With $k=x/12$,
$h=(d-x)/(2M)$ the minimizing parameter for $d>0$ is

$$
 t_*=-\min\{1,\lambda(k-h)/(r(k+h))\}.
$$

Thus at small budgets the hard law alone sets the bound. At full
width the equal prior and the unrestricted midpoint return.

## 7. Three ways to see the missing information

### Extra bandwidth

The geometry and $s,F$ are readable already at cutoff $K$.
Conditional on such a block, $B$ first enters the active profile at
$4p$. Until then all additional active coefficients depend only on
$s,A$. All passive coefficients at a fixed current phase depend
only on $s,F$ and the geometry and phases. Thus the common snapshot
coupling still applies whenever $Q<4p_1$.

At $Q\ge4p_1$ the magnitude of the $4p$ coefficient, divided by
$n^{-1/3}|a|s\widehat g_4$, is $|A-rB|=1-rE$. This determines
$E$ and hence $\sigma=EF\chi(s)$. Even the joint list of modal
magnitudes suffices, since magnitudes also identify the occupied block,
the passive location and $s$. The two laws are mutually singular
on this part of the data and coincide on its complement, two
observable events of equal probability under the two labels. Thus

$$
 \operatorname{TV}_Q=\frac{\#\{0\le i<n:180n+12i\le Q\}}{n},
 \qquad
 \mathcal R_Q=\frac{225}{481}(1-\operatorname{TV}_Q).           \tag{9}
$$

Here $\mathcal R_Q$ is the unrestricted minimax **relative squared**
loss for the original fixed target $Y$ observed through $P_Q U$.
Use the exact decoder where the label is identified and the
midpoint elsewhere. For the matching lower bound repeat the equal-prior
argument on the unresolved event, which depends only on geometry,
independently of the target's total squared norm. In particular the
endpoints are $180n$ for first information and $192n-12$ for perfect
identification. At $n=1$ they coincide.

### A scalar at the same time

Given $L$, the total kinetic energy of $U$ alone as an additional
reading determines $E$. Indeed
$$
 \int X^2=s^2\left[\int H_1^2-1+r^2(\int H_2^2-1)-2rE\right]
$$
since $\int(1-H_1)(1-H_2)=-1$ by disjointness. Insert this into
the norm table. Equivalently one can read the unresolved energy.
The distribution of this scalar alone agrees by Section 3. Its
association with the occupied passive mode is informative.

### A second time

For a nonzero lag $h$ with $|\tau_h|=n^{2/3}|h|\le1$ compare the
same representative passive coefficient at times $t$ and $t+h$.
The ratio is $\exp(-i C_\sigma\tau_h)$. Its signed speed is unique
since $|C_\sigma|\le31/16<\pi$ and the two values in (6) differ.
Thus the exact joint two-time laws are mutually singular for these
lags. No limit or numerical differentiation is needed.

For prediction without any label inference, use
$[L(t-h)-L(t)]/h$ for $h>0$. On each moving coefficient the relative
magnitude of the error is at most $|C_\sigma\tau_h|/2$ by
$|e^{ix}-1-ix|\le x^2/2$. All other coefficients cancel. At
$0<\tau_h\le1/10$ the relative RMS error is at most $31/320$.
The computation has zero charged products. Division by the known
lag is a fixed linear map. Exact observations are essential here.

## 8. A shell spectrum does not repair this example

There is an optional variant with the same single-snapshot separation
and with exact shell energies. Mix the moving law with probability
$1/2$ and a steady shear with probability $1/2$. In the steady branch
take independent uniform phases at the pairs $\pm t(e_1+e_2)$ for
dyadic $1\le t\le64n$, polarized along $e_3$. Rotate by an independent
uniform signed permutation. For a shell $t\le|k|_\infty<2t$, write
$e_t$ for the weighted kinetic energy already supplied by the moving
branch of $L$, with the factor $1/2$ in the kinetic energy convention
as well. Give the positive steady coefficient physical modulus

$$
 \sqrt{2(2^{14}t^{-2/3}-e_t)}.
$$

Indeed $|a|^2\le5$, $\gamma\le1/4$, and $E(1/s)=257/2$.
The norm table gives $n^{2/3} e_t<258$ and
$(t/n)^{2/3}\le16$, hence a uniformly positive deficit.
The observed kinetic energy in each shell is exactly $2^{14}t^{-2/3}$.
For either full or measured velocity the absolute second and third
structure functions have orders $\ell^{2/3}$ and $\ell$ on
$1/K\le\ell\le1$. For the upper bounds use the uniform smooth fixed
profiles of the moving branch and sum
$\sum_t t^{-1/3}\min(1,\ell t)$ on the steady branch. For the lower
bound take the largest dyadic $t\le1/\ell$. Then $1/2\le\ell t\le1$.
With probability bounded below the wave includes the largest component
of the displacement and its two signed components add in magnitude,
giving phase change in $[1/(2\sqrt3),\sqrt2]$. Phase independence
gives the second moment bound, and monotonicity of probability norms
gives the third.

The steady sector has zero target and misses every probe used in
the circuits, since its waves have two nonzero coordinates. It is
identifiable from $L$. The spectra after normalizing by total target
power, the widths, the product bounds and the minimax prediction
losses are unchanged. Identical independent steady samples belong to
the common part of the laws, so total variations are halved. Half
the samples are now steady. Ratios of expected squared errors throughout
this note are **ensemble** quantities. They give no uniform guarantee
for normalized errors on individual samples.

## 9. What this settles

The full resolved law determines the cost of evaluating $Z$ on these
inputs, yet fails to determine even the order of the cost of $Y$.
The construction uses smooth unresolved modes to change a transport
speed. A gap for a common **specified** target that is a deterministic
function of $L$ under both laws requires weaker observations, as in
[the filtering reversal](STATIONARY_FILTER.md). In that example the
two input laws can differ while two-increment statistics agree.

The distinction parallels the need for a closure in filtered equations.
For filtered momentum, stress and its relation to flux see
[Eyink and Aluie, equations (2)–(5)](https://arxiv.org/pdf/0909.2386#page=4).
The transport ansatz is related to the classical Euler shears in
[Bardos, Titi and Wiedemann, equation (4)](https://arxiv.org/pdf/1208.2352).
No inference about a universal matrix exponent, a physical realization
of these ensembles or a turbulent dissipation limit follows here.

Run `python3 -B checks/verify_hidden_update.py` for exact finite
checks of the masks, couplings, spectral counts, circuits, minimax
calculation and observation threshold. The standalone Lean file
`lean/core/HiddenUpdate.lean` gives finite integer certificates for
sign recovery, the common prediction identity, harmonic leakage and
threshold arithmetic. The Fourier analysis, orthogonal projection,
probability and regularity arguments are outside that certificate.
