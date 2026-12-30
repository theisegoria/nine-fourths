# What the signed cross-spectrum fixes, and a sharp shell counterexample

Use [the homogeneous experiment](HOMOGENEOUS_FLUX.md) at one instant.
The input $L$ is a measured real mean-free solenoidal field on the
three-torus. The output $Y$ is either the measured convection or the
negative measured derivative, with normalized spatial measure and
both signs counted. Relative RMS divides the root expected squared
error by the root expected squared output norm. A product means a
real binary multiplication with arbitrary fixed affine operations
free. The predictor is allowed to know its law.

## 1. What follows from matching two-point data

Suppose $(L,Y)$ has finite second moments, is jointly homogeneous
and $Y$ is determined measurably by $L$. For one sign of each
nonzero wave put
$$
 A_k=\mathbb E L_kL_k^*,\qquad B_k=\mathbb E Y_kL_k^*,\qquad
 C_k=\mathbb E Y_kY_k^*,\qquad
 S_k=C_k-B_k A_k^\dagger B_k^*.
$$
The dagger is the Moore–Penrose inverse, taken also at zero rank.
The least affine predictor is modewise $B_k A_k^\dagger L_k$.
Indeed translations eliminate all unequal Fourier characters and
the pseudo-covariances on the chosen half. The kernel of $A_k$
is in the kernel of $B_k$ by zero variance. The residual is
orthogonal to all affine functions, and its real covariance in
orthonormal cosine and sine coordinates has the eigenvalues of
$S_k$ twice, including multiplicities. This follows by realifying
a proper complex vector with the factor $\sqrt2$ for conjugacy.

The minimum squared error with an affine map and $d$ fixed real
output directions times arbitrary measurable scalar features is
the sum beyond the largest $d$ eigenvalues of that real covariance.
Projection off the directions gives the lower bound by affine
orthogonality, and the true residual coefficients along the
leading directions attain the bound. Every $q$-product circuit
has width at most $q$, by the affine final readout.

Consequently matching $A,B,C$ at all modes fixes the entire
width curve, but does not price the scalar features. Matching
$A,B$ and just $\operatorname{tr}C_k$ per mode fixes each
mode's residual trace. More generally suppose $A,B$ agree per
mode and the sums of $\operatorname{tr}C_k$ agree in each
group of a common partition of the half spectrum. Then the
minimum widths at the same tolerance satisfy
$$
      d_2\le 4s\,d_1,\qquad d_1\le4s\,d_2,
$$
where $s$ is the maximum number of pairs in a group. To see this,
take every group touched by the leading $d_1$ directions in a
modewise eigenbasis. Each group has at most $4s$ real dimensions
by transversality and retains the same total residual power in
law two. At exact per-mode scalar power matching one can sharpen
the bound to $d_2\le2d_1$, and conversely. Indeed each complex
eigenvalue occurs twice, so double the number of selected real
directions within each pair up to rank four. If one direction
had been selected, the two largest eigenvalues in law two retain
at least half the pair trace, sufficient for that one direction.

For unit-width radius shells in a cube, $s=O(K^2)$ by counting
unit cells in a bounded-thickness annulus. This includes exact
maximum-norm shells. For a dyadic shell $s=O(K^3)$. If the same
moment data force the residual energy beyond tolerance to be
extensive, then even one cheap law is impossible. More precisely
if the total residual power exceeds the squared error budget by
$\Delta>0$, every circuit needs at least
$\Delta/\max_k\lambda_{\max}(S_k)$ products. If the per-mode
residual traces are $O(K^{-3})$ times total output power and
$\Delta$ is a fixed positive fraction of that power, this
requires $\Omega(K^3)$ in every matching law. These lower bounds
also hold without measurability of $Y$ from $L$. The width
attainment assertion needs that hypothesis.

## 2. The sharp distinction at shell resolution

We construct pairs of homogeneous smooth unforced Navier–Stokes
initial data with exactly matching $A_k,B_k$ at every measured
mode, even matching the **tensor** sums of $C_k$ on dyadic shells.
They can be coupled to agree on the entire measured $L$, the entire
measured pressure, all full velocity mode energies, every mode's
real nonlinear work, unit dissipation and a physical unit outward
flux plateau of growing logarithmic length. At every fixed positive
relative RMS tolerance below one, one law uses at most **eight**
products for sufficiently large sizes. The other needs
$\Theta(K^3)$ products. A second version matches every exact
maximum-norm shell and has $\Theta(K^2)$ hard cost, the sharp
order for a width gap under that extra condition.

The construction matches measured shell tensor sums of $Y_kY_k^*$ and
$Y_kL_k^*$ even samplewise on the positive half chosen by first
nonzero coordinate positive. The two $C_k$ differ at individual waves. That distinction makes the
width gap possible. All statements apply to either target.

### Wave sets and two responses

Let $m=2^j+1$ with $j$ sufficiently large, $K=448m$, and use
the integer wave geometry in
[the four shear packets](PRESSURE_CURVATURE.md#2-four-explicit-hidden-shear-packets).
Put
$$
 x_i=7(40m+2i+1),\quad l_t=7(20m+t),\quad
 y_d=z_d=7(40m+d),\quad c_d=\min(d+1,2m-1-d).
$$
Use $0\le t<m$ and $0\le d,e<2m-1$. Let $I$ be either all
indices $0\le i<m$, or just $i=m-1$. On the positive set
$$
 \mathcal A=\{k=(x_i,y_d,z_e):i\in I\},\qquad
 v_k=(0,1/y_d,-1/z_e),\qquad u_k=v_k/|v_k|
$$
define a diffuse response $T^D_k=i d_k u_k$ with positive
$d_k$ proportional to $(c_dc_e/m)(280m)x_i|v_k|$. Use conjugates
on the negative set, zero elsewhere, and normalize
$\|T^D\|_2=m^{1/3}$. There are $|I|(2m-1)^2$ positive frequencies
and $\max d_k^2=O(m^{2/3}/(|I|m^2))$, by taking both indices
in the middle half for a matching lower count.

All these positive waves lie in a single standard dyadic shell
for either norm when $j$ is large. Indeed their maximum norms
lie between $280m$ and $294m$, and their Euclidean lengths
between $280\sqrt3\,m$ and $294\sqrt3\,m$. Both ranges lie in
$[256\cdot2^j,512\cdot2^j)$ eventually. For the singleton
choice of $I$, $x_{m-1}$ strictly exceeds both other coordinates,
giving exactly one maximum-norm radius. For example $j\ge10$
suffices for the dyadic inclusions.

Choose $s_k\ge0$, supported on at most three of these waves, with
$$
 \sum_{\mathcal A} s_k^2 u_ku_k^T
 =\sum_{\mathcal A} d_k^2 u_ku_k^T .
 \tag{1}
$$
Indeed the projectors have trace one on a real two-dimensional
plane and hence affine dimension at most two. Apply Carathéodory
to the normalized sum. The sparse response is $T^S_k=i s_k u_k$,
again with conjugates. The norms coincide by taking traces.

For an explicit sparse choice use the two extreme aspect ratios
$y/z$ and their geometric midpoint $1$. Equal weights at the two
extremes give equal diagonal entries, as does the middle projector.
The diffuse sum has this same symmetry by exchange of $d,e$.
The quantity $yz/(y^2+z^2)$, the negative off-diagonal entry of
the unit projector, lies between its extreme-aspect and middle
values. Linear interpolation therefore gives exactly (1).

Take the copy coefficients $p_k=\lambda(d_k+s_k)$, with $\lambda$
chosen so $2\sum p_k^2=m^{-4}$. Every $p_k$ is nonzero and by (1)
$$
 \sum_{\mathcal A}(d_k-s_k)p_k u_k u_k^T=0.                 \tag{2}
$$
Denote the real even copy field by $P_k=p_k u_k$ on the positive set.

### Hidden realization with fixed mode powers

Use a separate packet group for the diffuse response and one for
each nonzero sparse coefficient. Each group has two copies with
different carriers $B=3rK$ at distinct integers $1\le r\le8$.
All packet coefficients are real, with conjugates added. Within
one diffuse copy use
$$
\begin{array}{c|c}
 (0,y_d,B+l_t)& (c_d/m)(280m/y_d)e_1\\
 (x_i,0,-B+l_t)& e_2\\
 (0,B+l_t,z_d)& -(c_d/m)(280m/z_d)e_1\\
 (x_i,-B+l_t,0)&e_3
\end{array}
$$
and multiply everything by a common positive scalar. The two
opposite-carrier interactions at $k\in\mathcal A$ cancel the
first component exactly and yield raw convection
$i(c_dc_e/m)(280m)x_i v_k$ before that scaling. Same-packet
self-advection vanishes. All other carrier combinations miss
the measured cube, including across distinct copies, since
each offset is less than $294m$ in maximum norm. Hence the
scaled copy can give precisely $T^D/2$, with zero measured
pressure. The raw response norm is comparable to $m^3\sqrt{|I|}$,
so the squared scaling is comparable to
$m^{-8/3}/\sqrt{|I|}$. There are $O(m^2)$ waves of bounded
unscaled coefficients. Its velocity energy is $O(m^{-2/3})$.

For a sparse wave $k$ keep only one entry per row. Use $d,e,i$
from that $k$, and choose the two offsets in rows one and two to
sum to $z_e$ and those in rows three and four to sum to $y_d$.
Each sum is available by the definition of $l_t$. Drop the two
factors $c_d/m,c_e/m$. The raw output at this one wave is
$i(280m)x_i v_k$ of size comparable to $m$. Scale the velocities
to give $i s_k u_k/2$. The total sparse energy across both copies
and all sparse waves is comparable to $m^{-2/3}$, since the sum
of at most three nonnegative $s_k$ is comparable to $m^{1/3}$.
All hidden frequencies lie strictly between $2K$ and $25K$ in
maximum norm.

Give the second and fourth rows of each copy a common multiplier
in $\{-1,1\}$. This multiplies its entire measured response by
that sign, preserving each velocity mode's energy. Draw a fair
sign $\sigma$. On the sparse law choose the two signs
$(\sigma,\sigma)$ on each sparse group and $(1,-1)$ on the
diffuse group. Interchange the assignments for the diffuse law.
The measured hidden responses are now $\sigma T^S,\sigma T^D$.

### Measured background and observables

Use the dyadic background $X$ from
[PRESSURE_CURVATURE.md](PRESSURE_CURVATURE.md#1-background-and-three-visible-coefficients)
without its three markers, stopping at the largest dyadic
$\ell_*\le m^{1/3}$. At $3a$ add the coefficient $\sigma c/3$
and its conjugate, in the orthogonal frame $a,b,c$ of that
reference. This is an extra passive coefficient, perpendicular
to $b$, at a purely axial wave. It neither advects nor is
advected, since $c$ is orthogonal to all background waves and
$b\cdot a=0$. The original axial component along $b$ is
unchanged. Call this background $X_\sigma$.

Apply the same independent uniform spatial translation $\theta$
to all waves. Write $L=\tau_\theta(X_\sigma+P)$ for the shared
measurement and add the corresponding translated hidden field.
These are homogeneous initial laws. No measured–hidden products
reach the measured cube. Their common viscosity
$\nu=\|\nabla U\|_2^{-2}$ is deterministic, with
$\nu\asymp m^{-4/3}$ by the sparse velocity packets, the carrier
bounds and the smaller background and copy contributions. Thus
both have unit dissipation and $K\asymp\mathrm{Re}^{3/4}$ using
order-one speed and integral length.

The entire measured pressure agrees because each hidden response
is transverse even before projection. Work on every mode equals
that of $X$ alone. Any triad using one background wave and two
other waves fails divisibility by seven, since the latter are all
multiples of seven and the former never is. Two background waves
cannot reach a copy or hidden wave by size. In all remaining
nonbackground triads the untranslated coefficients are real, so
the factor $i$ makes their real work zero. Translation preserves
each such pairing. This proves equality of the full modal work,
and the corresponding physical unit outward flux on
$[3\sqrt5,6\sqrt5\,\ell_*)$. This plateau grows more slowly
than one extending all the way to the cutoff.

Before translation the measured targets have the form
$Y_\sigma^0+\sigma T^S$ or $Y_\sigma^0+\sigma T^D$, with
$Y_\sigma^0$ the target of $X_\sigma+P$ alone at the common
viscosity (or convection alone). At a copy wave $k$ the common
baseline is zero or $\nu|k|^2 p_k u_k$. Two copy waves have
even first-coordinate sum. A background wave fails divisibility
and two background waves are too small. This also makes measured
pressure zero there. The purely imaginary varying term is thus
parallel to the real baseline in the complex line through $u_k$.
The outer product cross terms cancel. Equation (1) proves the
samplewise shell tensor claim for $YY^*$, and (2) proves it
for $YL^*$. At every measured mode individually the *expected*
signed cross-spectrum agrees because $\sigma$ is fair and the
copy is independent of it before translation.

### Cost

Uniformly in sign and origin the measured baseline has norm
$o(m^{1/3})$. Indeed $\|X_\sigma\|_\infty=O(1)$ and
$\|\nabla X_\sigma\|_2=O(m^{2/9})$. The mixed terms cost
$O(K\|P\|_2)=O(m^{-1})$ by stress form, and
$\|P\|_\infty=O(m^{3/2}\|P\|_2)=O(m^{-1/2})$ by Fourier
counting. The viscous contribution is
$O(\nu(\ell_*^2+K^2m^{-2}))=O(m^{-2/3})$.
The sign follows from the real part of two normalized components
at $3a$, one times the conjugate of the other, in two real
products. The copy coefficients produce each translated $T$ by
known affine multipliers. Two products per retained pair give
$\sigma\tau_\theta T$. Thus at any fixed positive tolerance
the sparse law eventually costs at most eight products, and
the diffuse law costs $O(|I|m^2)$.

By homogeneity and the independent sign, the translated diffuse
response times $\sigma$ is orthogonal to all affine inputs.
This remains true if measured pressure is included. Its covariance
has two eigenvalues $d_k^2$ per positive wave. A circuit of cost
$q$ approximating the full output at relative RMS tolerance
$0<\eta<1$ therefore obeys
$$
 q\max_k d_k^2\ge (1-\eta^2-o(1))m^{2/3},
$$
by projecting away its nonlinear output directions and using the
small baseline. This proves the claimed lower orders for every
such tolerance. Because $d_k,s_k\le p_k/\lambda$,
the affine gains for the scaling map are $O(m^{7/3})$.
The model permits these gains. It makes no bounded-gain claim.

Run `python3 -B checks/verify_shell_spread.py`. The finite checker verifies the spectral identities,
signs, tensors and transfer on small examples. The asymptotic
claims are consequences of the proof.
