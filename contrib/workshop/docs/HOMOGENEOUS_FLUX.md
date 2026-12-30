# Homogeneous snapshots with unequal prediction costs

On a periodic domain, adding a uniform spatial translation to
[the original two-shear construction](MATCHED_FLUX.md) creates
an obstruction. The new output frequencies are absent in the
measurement. Both laws must now synthesize their phases. Averaging over translations gives one sine and one cosine direction
per positive output. Their individual weights are $O(K^{-4/3})$ by
(3) of the linked calculation, with total power of order $K^{5/3}$.
Thus even the formerly affine predictor would face a cubic lower bound
at fixed relative RMS tolerance less than one. This argument alone
does not guarantee the existence of a predictor after translation.

Here is a different pair, **invariant in law under every spatial
translation**, even with the full field included. A small measured
signal at the output frequencies restores an affine predictor.
The copy differs from the hidden response in phase by a quarter turn.
The lower bound for the other law survives any fixed relative RMS
tolerance below one. In particular an invariant ensemble can exhibit
zero versus $\Theta(K^3)$ real products at 10% error with an imposed
$K\asymp\mathrm{Re}^{3/4}$ cutoff.

Both ensembles consist of smooth unforced Navier–Stokes initial
conditions. They have the same measured velocity, the same full
velocity mode powers, unit viscous dissipation, the same actual
instantaneous nonlinear work at **every** mode and a unit outward
flux plateau. They agree even on the full measured pressure and
the individual outer products of measured accelerations. These
are equalities at a single time. This is spatial homogeneity,
without assuming time stationarity or isotropy.

## 1. Hidden fields with zero measured pressure

Use the conventions, four packets $H$ and measured response $T^0$
of [the pressure calculation, equations (1) and (2)](PRESSURE_CURVATURE.md).
Thus $m\ge3$ is odd, $K=448m$, $R=m^{-1/3}$. The hidden carriers
are at $\pm 3K e_2,\pm 3K e_3$. The measured convection of $H$
has coefficients
$$
 T^0_k=i\,b_k v_k,\quad
 k=(x_i,y_d,z_e),\quad
 v_k=(0,1/y_d,-1/z_e),\quad
 b_k=\frac{R^2}{m^3}c_dc_e(280m)x_i
$$
for $0\le i<m,\ 0\le d,e<2m-1$, with conjugates at the opposites.
Here $x_i=7(40m+2i+1)$, $y_d=z_d=7(40m+d)$ and
$c_d=\min(d+1,2m-1-d)$. No other outputs are measured. Each
positive $k$ has odd first coordinate and all coordinates divisible
by seven. This is the **raw** convection at these frequencies,
already transverse. Its total squared norm is $\asymp m^{5/3}$
and each squared coefficient is $O(m^{-4/3})$. On the hidden
support $2K<\|k\|_\infty<4K$.

## 2. A visible sign, a copy of the output modes and a random origin

Use the rotated background $X$ of the same note, omitting the three
markers there. Write $a=(-1,2,-2)$, $b=(-2,1,2)$, $c=(2,2,1)$.
For each dyadic $\ell\le m$ its waves and polarizations are
$3\ell a$ along $b$, $\ell(a+2b)$ and $\ell(4a+2b)$ along $c$.
They have maximum norm at most $10m$. Add an independent uniform
sign $\sigma$ as the coefficient $\sigma b/3$ at $15a$, with
its conjugate. Denote the enlarged background by $X_\sigma$.
This wave is an extra axial advector. To do work on a passive
pair would require $15=3\ell$ for a dyadic $\ell$. Axial waves alone can close, for instance $3a+12a=15a$.
All their mutual advection vanishes. The plateau of $X$ therefore
persists. No background frequency, including
the extra one, vanishes modulo seven in all coordinates.

Write $T^0_k=i t_k$ on the positive support above, with $t_k$ real.
Choose fixed signs $\gamma_k=\pm1$, one for each such wave. Define
a real measured field $P$ with coefficients
$$
 P_k=\gamma_k t_k\,R/\|T^0\|_2
$$
and conjugates at the opposites, zero elsewhere, so $\|P\|_2=R$.
Choose the signs to satisfy $\|P\|_4^4\le12R^4$.
To see existence, take independent fair signs. At a point the field
is a vector sign sum with deterministic summands $u_k$ whose squared
lengths sum to at most $2R^2$, by the real cosine formula. Expanding
the fourth moment and keeping the equal-index pairs gives a bound
$3(\sum|u_k|^2)^2$. Integrate and select a realization no larger
than the mean. The signs are **fixed parameters** of both laws.

Let $\tau_\theta$ translate by $\theta$, multiplying the $k$th
coefficient by $e^{ik\cdot\theta}$. With $\theta$ uniform on the
torus independently of $\sigma$, set
$$
 L=\tau_\theta(X_\sigma+P),\qquad
 U_{\rm e}=L+\tau_\theta H,\qquad
 U_{\rm h}=L+\tau_\theta\tau_{\pi(1-\sigma)e_1/2}H .
 \tag{1}
$$
These are homogeneous laws. Since the first output coordinates are
odd, the measured hidden response is $\tau_\theta T^0$ in the
easy law and $\sigma\tau_\theta T^0$ in the hard law. The sign
is recoverable from the measurement. Read the normalized complex
coefficients at $3a$ and $15a$ in the $b$ direction as $z$ and
$w$. They obey $|z|=1$ and $w=\sigma z^5$. A fixed number of
real products gives $\operatorname{Re}(w\bar z^5)=\sigma$.

## 3. Which measurements match?

There is no mixed measured/hidden term in measured convection.
Before the final translation the two targets are
$$
 Y_\sigma^0+T^0,\quad Y_\sigma^0+\sigma T^0,\qquad
 Y_\sigma^0=P_K(\mathcal N(X_\sigma+P)-\nu\Delta(X_\sigma+P)).
 \tag{2}
$$
Both hidden responses are transverse before projection. Thus the
entire measured pressure is identical. On the support of $P$, the
only contribution of $Y_\sigma^0$ is the viscosity multiplier
$\nu |k|^2 P_k$. Indeed two background waves are too small. A
background wave added to $P$ fails the multiple-of-seven test.
Two waves of $P$ have even first-coordinate sum. The remaining
viscous vector is real and parallel to the purely imaginary response
in the sense that both are complex multiples of $t_k$. Consequently
the outer products of the two measured targets agree at each mode.
They agree also for the convection targets at $\nu=0$.

Work on the background modes is unchanged. Two $P$ frequencies or
two hidden frequencies cannot reach them by divisibility. A low and
a hidden wave miss all low modes. One $P$ and two background waves
cannot close, by size. For three hidden waves the dominant
$\pm3K e_j$ carriers cannot cancel, since the componentwise offsets
are less than $294m$ per wave. With precisely one hidden wave,
two measured waves cannot balance it. This leaves triples of
two hidden waves and one $P$. In the untranslated coordinates
all these coefficients are real, including the sign change in (1).
Every ordered convection summand at such a triple has zero real
work by the factor $i$. This last test is necessary at the hidden
modes too. Therefore every energy and energy derivative agrees at
every frequency. The physical outward radial flux equals one on
$[3\sqrt5,6\sqrt5\,2^{\lfloor\log_2 m\rfloor})$.
As before choose the common $\nu=\|\nabla U\|_2^{-2}$.
The extra marker costs bounded enstrophy. The copy $P$ contributes
$O(K^2R^2)$. The background gives the matching lower bound of
order $m^{4/3}$. Thus $\nu\asymp m^{-4/3}$, the speed is of
order one, and $K\asymp\mathrm{Re}^{3/4}$.

## 4. True cost at fixed relative accuracy

All constants in this section are uniform in the sign and origin.
The measured background is bounded in sup norm by a geometric
series and $\|\nabla X_\sigma\|_2=O(m^{2/3})$. The estimate
$\|P_K\mathbb P\operatorname{div} S\|_2\le\sqrt3 K\|S\|_2$
and the fourth moment above give
$$
 \|Y_\sigma^0\|_2
 \lesssim m^{2/3}+K R+K R^2+\nu K^2\|L\|_2
 =O(m^{2/3})=o(\|T^0\|_2).
$$
The first term uses the usual advective form for $X_\sigma$ alone.
The other convection terms use stress form. A coherent unweighted
copy of $T^0$ need not satisfy this small-error estimate.

An affine map of $L$ produces $\tau_\theta T^0$ by multiplying the
positive $P$ coefficients by $i\gamma_k\|T^0\|_2/R$, with conjugate
multipliers at the negatives, dropping the other modes. Thus for
**every fixed $0<\delta<1$** the easy law costs zero products at
relative RMS tolerance $\delta$ for all sufficiently large $m$.
Its affine gain is of order $m^{7/6}$. Computing the whole field
requires a separate upper bound at zero error.

For the hard law, the residual $T=\sigma\tau_\theta T^0$ is
orthogonal as a sample function to every affine readout of the
measured velocity. For a linear readout, translation orthogonality
requires matching input frequencies up to sign. At such a frequency
$P_k$ is deterministic before translation and the extra $\sigma$
averages to zero. This also covers the measured pressure since at
these frequencies the pressure is zero. Any finite set of additional
translation-invariant observations gives no correlation, even if
they reveal the sign directly. The constant term vanishes on
averaging over the origin.

The output covariance of $T$ has two equal eigenvalues $|t_k|^2$
per positive frequency, from the sine and cosine coordinates.
All eigenvalues are $O(m^{-4/3})$. Project off the at most $q$
directions of a circuit's nonlinear gates and use the sample
orthogonality to affine readouts. A predictor of (2) within
$\delta$ in relative RMS predicts $T$ within
$(\delta+o(1))\|T^0\|_2$ by the triangle inequality. Hence
$$
       q\,O(m^{-4/3})\ \ge\
       (1-\delta^2-o(1))\|T^0\|_2^2,\qquad q=\Omega_\delta(m^3).
$$
Multiplying the affine response by the recovered sign gives an
$O(m^3)$ upper bound at fixed positive accuracy. At zero error
the additional evaluation of the measured convection by exact
dealiased quadrature also costs $O(m^3)$ products.

The fixed-accuracy statement is the separation. It does not say
that exact evaluation of the easy target is cheap, or that a free
linear multiplier has bounded physical gain. Each law is a mixture
of two translation orbits. A single orbit would lose the independent
choice of sign after matching the frequency. Neither a turbulent
invariant measure nor the probability of these prepared data in
nature is specified.

## 5. A measurement that detects the change

Let the full signed cross-spectrum be $\mathbb E(Y_k L_k^*)$.
At a positive copy frequency the contribution of the nonlinear
hidden update to this matrix is
$i\gamma_k(R/\|T^0\|_2)t_kt_k^T$ in the easy law and zero in the
hard law. Its real trace is zero in both. Scalar energy transfer
therefore misses exactly the component which makes the affine
predictor succeed. Direct access to the signed acceleration is
outside the experiment. Supplying the cross-spectrum of a law to
its already law-specific predictor cannot reveal the sample sign.

Run `python3 -B checks/verify_homogeneous_flux.py` for the finite
tests of separation, transfer, covariance, and the fourth moment.
