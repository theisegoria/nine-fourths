# Exact polynomial degree and depth for the three markers

This supplements [FINITE_ORDER.md](FINITE_ORDER.md). Use its three
visible complex readings, normalized as
$$
       z_1=\epsilon\omega^{s_1},\quad
       z_2=\eta\omega^{s_2},\quad
       z_3=\omega^{s_3},
$$
with $m\ge5$ odd. Closed measurements admitted in that example
are constant and so have no effect here. Cost in this note is
the maximum total polynomial degree or the maximum number of
products along a path. Overall product count is unrestricted
when minimizing depth. The true measured target before any spatial
averaging is the same one as in that note.

For $u\in\mathbb Z/m$ let
$$
 P(u)=\min\{|j|:j\equiv u\pmod m\},\qquad
 O(u)=\min\{|j|:j\equiv u\pmod m,\ j\ {\rm odd}\}.
$$
Thus $P(u)\le(m-1)/2$ and $O(u)\le m$, with $O(0)=m$.
For each character label $r$ of the hidden update put
$$
 \kappa(r)=O(r_1)+O(r_2)+P(r_3).
$$
Write $w_r$ for the total power of all positive coefficients at
label $r$ counting their negative partners too. No pairing of
$r$ with $-r$ is needed in the following formula.

**Proposition.** For every integer $a\ge1$, the minimum absolute
expected squared error in the hard law among degree-at-most-$a$
predictions is exactly
$$
                     \sum_{\kappa(r)>a} w_r .
$$
The depth-$h$ optimum is this same expression with $a=2^h$.
Consequently zero error requires and suffices for degree
$(5m-1)/2$ and depth $\lceil\log_2((5m-1)/2)\rceil$.
At any fixed positive relative RMS tolerance below one, degree
$\Theta(m)$ and depth $\log_2 m+O(1)$ are necessary and sufficient
as $m$ grows. The easy law has degree one and depth zero.

**Proof.** The marker sample space with uniform signs and sites
is isomorphic in distribution to the uniform group
$\mu_{2m}\times\mu_{2m}\times\mu_m$ of complex roots of unity,
since $m$ is odd. Equivalently use the independent signs and site
characters as an orthonormal complex basis. All real measured
coordinates lie in the affine span of the real and imaginary
marker components. Expand polynomials in $z_i,\bar z_i$.
After cancelling conjugate pairs a monomial is a signed Laurent
monomial with exponent vector $j$ and cost in degree at least
$\sum |j_i|$. Agreement with the mixed character
$\epsilon\eta\omega^{r\cdot s}$ requires both first exponents
odd and each exponent congruent to its corresponding residue.
The least such cost is exactly $\kappa(r)$. Conversely take
minimizing integers and use conjugates for negative powers.
The real and imaginary parts are ordinary real polynomials of
that degree. Fourier orthogonality now gives the error formula,
including conjugate modes, since the baseline is affine. For depth,
every depth-$h$ circuit has degree at most $2^h$. Any polynomial
of degree bounded by $2^h$ can be evaluated by balancing the real
factors of each monomial and adding freely.

All labels occur. The maximum of $\kappa$ is realized at
$r=(0,0,(m-1)/2)$. For the fixed-accuracy lower bound at most
$(2a+1)^3$ labels can occur at degree $a$. Every label has
weight $O(\lambda_*)$, the total hidden power is at least
$m^3\lambda_*$ and the measured baseline has negligible power
in comparison. This proves the growth assertions.

## Comparison with the single-orbit construction

In [INVARIANT_HISTORY.md](INVARIANT_HISTORY.md) the hard
residual is $(-1)^v$ times the site characters. Every degree-two
polynomial in the supplied initial data has its second $v$
harmonic independent of site. Indeed only the two real marker
components depend on $v$ and one is not enough to reach that
harmonic. Its best error is therefore exactly the residual power
less $w_0$, attained with one square. Degree three suffices for
the entire target by multiplying the squared-marker seed by the
linear table readings. Thus the exact degree and depth there
are three and two, respectively, despite the same cubic order
of the product counts when $N=m$.

## When the first closed observation can detect the law

For [FINITE_ORDER.md](FINITE_ORDER.md), constancy of all closed
monomials over the full sample space persists through degree
$b+2$, where $b$ is the smallest odd integer strictly above the
requested order $d$. For every such $d$ an explicit infinite
family of allowed $m$ has a closed observable of degree **$b+3$**
whose **distribution differs** between the laws. Its expectation
is zero in both. This distinction matters for an observation fed
to a predictor as opposed to knowing its ensemble mean.

### No earlier failure

Recall the two signed background counts $u,w$ and the three
signed marker counts $r_1,r_2,r_3$. Set $n_0,n_M,n_H$ to the
numbers of background, marker and hidden factors in a closed
list of length at most $b+2$. Both $u,w$ are multiples of $b$.
If either is nonzero then $n_0\ge b$ and at most two factors
are outside the background.

Without markers the residue equations force $Q_x\mid u$ and
$Q\mid w$, both impossible for nonzero counts of this size.
Without hidden factors the exact background sum has a component
of magnitude at least $h>2b^2$, too large for two markers.
Thus there must be one marker and one hidden factor. The hidden
wave must have second coordinate zero, so it comes from bank
$B'$ and has both first and third coordinates nonzero.
A horizontal marker forces $Q\mid w$, hence $w=0$, leaving
the third coordinate uncancelled. A vertical marker likewise
leaves the first coordinate uncancelled. The diagonal marker
forces both $u,w$ divisible by $b^2>b+2$. This exhausts the
possibilities, proving $u=w=0$.

Next $r_1,r_2$ are multiples of $b$. If either is nonzero
at least $b$ markers are used, so the other axis marker
has zero signed count and $|r_3|\le2$. The residue equation
for that other axis forces divisibility of $r_3$ by either
$a$ or $a+2$, both at least three. Thus $r_3=0$ and the
nonzero axis count is divisible by $ba$ or $b(a+2)$, each
greater than $b+2$. Hence $r_1=r_2=0$.

It follows that $r_3$ is divisible by $a(a+2)>b+2$, hence
zero. The three markers cancel separately and the hidden
frequencies sum to zero. This proves constancy through $b+2$,
including the weighted derivative order of the reference by
the same jet expansion.

### A closed witness at degree $b+3$

With $q=b^2-b+1$ choose any sufficiently large even integer
$T\equiv-b\pmod q$ and put
$$
    m=T^3-1,\qquad J=bT^2/2 .
$$
For example $T=(b-1)^2+2j q$ works for every integer $j\ge0$.
These $m$ are odd and $\lceil m^{2/3}\rceil=T^2$, since
$(T^2-1)^3<(T^3-1)^2<T^6$. Also $1\le J<m$. Write
$X_h=(h,0,0)$, $M_1=(b,0,0)$ and
$P_i=(x_i,0,-B-l_0)$ from bank $B'$. We have the exact relation
$$
              b X_h-M_1+P_0-P_J=0,
$$
since $bh-b=bQ_xT^2=2Q_xJ$. Accordingly the complex scalar
$$
 Z=\left(\widehat U_2(X_h)\right)^b
     \overline{16\widehat U_2(M_1)}
     \frac{m^2}{R^2}\widehat U_2(P_0)\,
                 \overline{\widehat U_2(P_J)}
$$
is a translation-invariant closed observable, even if an
independent Haar translation is subsequently applied. Evaluating
the actual phases of these coefficients gives
$$
       Z_+=\epsilon\omega^{-s_1},\qquad
       Z_-=\epsilon\omega^{-(1+bT^2)s_1}.
$$
The half-period sign cancels between the two hidden factors.
As $q\mid b^3+1$, both $m$ and $1+bT^2$ are divisible by $q$.
Hence the hard law satisfies $Z^{2m/q}=1$ identically. Under
the easy law this event occurs with probability exactly $1/q$,
because $q$ is odd and $s_1$ is uniform modulo $m$.
With equal prior odds, declaring the hard law on this event
therefore costs error probability $1/(2q)$ from one sample.
One can replace $q$ in the test by $\gcd(1+bT^2,m)$ to obtain
the exact equal-prior optimum from this one statistic, since
the two laws are uniform on nested groups of roots of unity.

These distributions survive spatial averaging. Inferring a label
after averaging does not itself predict the hidden update, because
the initial observation remains invariant under the transverse
translation that destroys its phase. The obstruction in §5 of
the reference therefore persists.

The test on the resulting scalar is nonlinear. The degree $b+3$
refers to the measured closed monomial, not to the subsequent
decision rule. This witness does not establish a difference of
raw moments at degree $b+3$. It does show that constancy
and distributional agreement of all individual closed
observations cannot be pushed uniformly beyond $b+2$.

Run `python3 -B checks/verify_marker_depth.py` for a direct character search, integer witness checks and an independent Fourier calculation for both examples. The latter uses floating-point arithmetic on small cases. The order and depth statements follow from the arguments above.
