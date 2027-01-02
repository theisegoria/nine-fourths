# Independent trials, repeated sensors and a two-time test

The displacement in [the time calculation](TIME_INCREMENT.md) gives a
population mean difference. Here is how many observations a test
of **the two specified laws** requires. The distinction between
another flow realization and another sensor reading of the same
flow matters.

## What the rates mean

Use the original pair in [the cubic example](CUBIC_GAP.md),
$n=2^J$, $K=256n-1$. Fix $0<\tau\le1/10$. Compare untruncated
Euler with itself, or compare two evolutions with the **same**
Galerkin cutoff and $0\le n^{4/3}\nu\le1/1310720$. One trial
draws a new independent realization. A reading returns the three
velocity components at a specified position and time with independent
additive Gaussian errors of variance $\sigma^2$ per component. Errors
are independent of the flow and of all other readings. Repeats are
allowed. Put $\lambda=n^{1/3}\sigma$ for the scaled sensor noise.
The viscosity is denoted by $\nu$ throughout this note.

Choose between the two laws with both error probabilities at most
$\alpha$, $0<\alpha\le1/4$. Suppose each trial allows up to $2r$
readings at nonnegative times. Within each trial choose the position
and time of the next reading using all previous data, including
readings of that same realization. The design may abandon the
current trial early and move on to the next independent realization.
There is no return to a trial after leaving it. For positive integer
$r$ the optimal number of
trials up to constants is

$$
 \Theta_\tau\!\left(\left(1+\frac{\lambda^4}{r^2}\right)
                       \log(1/\alpha)\right).                 \tag{1}
$$

The upper bound uses just two events with $r$ independent readings
of each, and only the difference of the averaged vectors. The lower
bound allows all the raw data and adaptive choice of events
within a trial. With $r=1$ (at most two events per trial) and fixed
positive $\sigma$ and $\tau$, the trial count grows like $n^{4/3}$ for fixed risk.
If instead the budget counts **individual readings** and we may
change block sizes adaptively, the optimal total is

$$
 \Theta_\tau\!\left((1+\lambda^2)\log(1/\alpha)\right).         \tag{2}
$$

Averaging about $\max(1,\lambda^2)$ readings at each of the two
events attains it. Here each extra reading has the same cost. These
are fixed maximum budgets. Constants are uniform over $n$, $r$,
$\sigma$, $\alpha$ and the stated viscosity range. Their dependence
on $\tau$ is important. They are conservative even for fixed $\tau$.

For example at fixed $\sigma>0$, multiplying $n$ by eight multiplies
the leading noise term of the two-reading trial bound by sixteen,
and that of the optimized reading budget by four. These are
asymptotic orders for this test. They do not count arithmetic gates,
recover a whole loss curve or identify a physical Reynolds number.

## Why simple averaging needs care

Use the two events $(x,0)$ and $(x+h,t)$ with
$h=\pi e_1/(128n)$, $t=n^{-2/3}\tau$. Let $D$ be their true
velocity difference multiplied by $n^{1/3}$. Write $\Delta$ for
expectation under the plus law less that under the minus law.
Formula (5) of the time calculation gives

$$
 \Delta\mathbb E |D|^2\le -g,\qquad g=\tau^2/2000 .
$$

This is an average over the **whole** ensemble. No access to branch
labels, frequencies or rotations is assumed. A bound on the fourth
moment of $D$ on the distinguishing branch alone would not by
itself bound the sampling variance of the squared difference on
the mixture. We use a bounded statistic and cancel common branches
only when comparing its means.

On the distinguishing branch, condition on the orientation and
frequency parameters. Write $z$ for the six initial complex
coordinates, $R=|z|$. Both densities are between $(24/256)\phi_1$
and $2\phi_1$ by [the density estimate](TRANSFER_COUPLING.md),
equation (6), and the bias bound $2^{-24}$. Each scaled velocity
$W=n^{1/3}u$ obeys

$$
 |W|\le(2\sqrt{10}+2\sqrt{13})R\le14R .
$$

Indeed the active part has two complex modes and polarization norm
at most $\sqrt5$. Uncut passive evolution is multiplication in
physical space by a phase, acting on four initial modes. Galerkin
evolution is contractive on at most thirteen passive coefficients.
The bound holds even at later times, regardless of how far the
observations are separated. Every conditional mean of $W$ given
the orientation and frequencies is zero by translation invariance
and absence of the zero mode.

## An explicit bounded test

After averaging $r$ readings at each event, the observed scaled
difference is $D+\zeta$, with $\zeta$ centered Gaussian of covariance
$2\lambda^2 I/r$. Put $M=42\cdot28^4$ and choose

$$
 a^2=\min\{1,\ 6g/M,\ r/\lambda^2\},
 \qquad S(v)=\sum_{j=1}^3 (1-\cos(a v_j)) .
$$

Omit the last constraint if $\lambda=0$. We have $0\le S\le6$.
The remainder in $1-\cos x=x^2/2+\mathrm{error}$ is at most
$|x|^4/24$. In the **difference** of the noiseless means, common
branches cancel exactly. The remaining sum of fourth moments is
at most $M$, since the distinguishing branch has weight $1/4$,
each density is at most $2\phi_1$, $|D|\le28R$ there and
$\mathbb E_{\phi_1}R^4=6\cdot7$. Thus

$$
 \Delta\mathbb E S(D)
 \le -a^2 g/2+a^4 M/24\le -a^2 g/4 .
$$

Gaussian noise multiplies this mean difference by
$\exp(-a^2\lambda^2/r)\ge1/e$. In particular its magnitude exceeds
$b=a^2g/12$. Threshold the sample mean halfway between its two
model values, deciding plus on the smaller side. The bounded
independent-sum inequality gives error at most
$\exp(-m b^2/72)$ in $m$ trials. This proves the upper bound
in (1). The midpoint is a model calibration. If given two independent
samples known to come one from each law in unknown order, compare
their empirical means. The same bound per sample follows by applying
the inequality to the paired differences in $[-6,6]$, with no
midpoint needed.

## A lower bound even for complete raw readings

A lower bound for the variance of a particular estimator would not
prove (1). Condition on all past data and suppose the next block
requests $l\ge1$ readings. Rescale the velocities as above. Reveal
whether this trial is on the distinguishing branch, and if so also
reveal its orientation and frequency parameters. These labels have
common laws. On all other branches the observations agree in
distribution. Revealing information can only increase relative
entropy, so it suffices to bound it on each conditional experiment.

For the noisy block consider any design that can react to readings
in the **same trial**. Condition on the past between trials, on any
independent random seed and on the revealed labels just described.
Use pure noise as the reference law $P_0$. Let $Y_i$ denote its
independent standard three-dimensional Gaussian vectors, in units
of sensor noise. Given a fixed initial $z$, the signal shift $g_i$
is the true scaled vector evaluated at the event chosen from the
previous observations, divided by $\lambda$. For every history,

$$
 |g_i|^2\le u=196R^2/\lambda^2,\qquad
 \mathbb E_{z,\pm} g_i=0 .
$$

The second expectation integrates over the **prior** at that fixed
history. The conditional posterior need not be centered. This
distinction permits an adaptive design.

For now take $\lambda>0$. Under $P_0$, the likelihood conditional on
$z$ after $j$ readings is the martingale

$$
 L_j=\prod_{i=1}^j e_i,\qquad
 e_i=\exp(g_i\cdot Y_i-|g_i|^2/2),\qquad L_0=1.
$$

Use the same design function on a fixed transcript under both laws.
A Gaussian square completion gives $\mathbb E_0 L_j^2\le e^{ju}$.
The linear part cancels on mixing. More precisely, for fixed $z$ set

$$
 H_j=L_j-1-\sum_{i=1}^j g_i\cdot Y_i .
$$

This martingale starts at zero. With $v=|g_j|^2$ and $L=L_{j-1}$,
the conditional second moment of its increment is

$$
 L^2(e^v-1-v)+(L-1)^2v .
$$

Indeed $\mathbb E_0[(e_j-1)g_j\cdot Y_j\mid Y_{<j}]=v$.
Taking expectations and bounding $v$ by $u$ bounds that moment by
$e^{(j-1)u}(e^u-1)-u$. Orthogonality of martingale increments yields

$$
 \mathbb E_0 H_l^2\le e^{lu}-1-lu\le (lu)^2 e^{lu}/2 .       \tag{3}
$$

Write $A=196l$. Suppose $\lambda^2\ge A$. Denote the mixed block
likelihoods by $p_\pm=\mathbb E_{z,\pm} L_l$. Jensen's inequality
and the zero prior means give the pointwise bound
$p_\pm\ge\exp(-6A/\lambda^2)\ge e^{-6}$, using
$\mathbb E_{z,\pm} R^2\le12$. In $p_+-p_-$ only the integrals
of $H_l$ remain. The absolute signed density is bounded by
$4\phi_1$. Under $\phi_1$, $R^2$ has the gamma distribution with
shape six and rate one, hence
$\mathbb E_{\phi_1} R^2 e^{R^2/2}=6\cdot2^7=768$.
The integral triangle inequality in $L^2(P_0)$ and (3) give

$$
 \|p_+-p_-\|_2^2\le 8\cdot768^2 A^2/\lambda^4 .
$$

Relative entropy is at most $\mathbb E_0[(p_+-p_-)^2/p_-]$.
For all noise levels, including zero, data processing applied to
the initial density ratio also bounds it by $\log(64/3)<4$.
Combining the estimates, in either direction each block costs
at most

$$
 C\min(1,l^2/\lambda^4)                                      \tag{4}
$$

in relative entropy for an absolute constant $C$, with value $C$
used on the right when $\lambda=0$. For $\lambda^2<A$ take
$C\ge 4\cdot196^2$ in applying the constant bound.

For the decision itself, data processing to the binary outcome
bounds the required relative entropy below by
$(1-2\alpha)\log((1-\alpha)/\alpha)\ge\log(1/\alpha)/4$.
The chain rule sums conditional bounds (4) over trials. Randomized
choices based on past observations use the same design rule under
both laws conditional on those observations. For (1) pad each
shortened trial with ignored readings and put $l=2r$.

## Adaptive allocation of a total reading budget

Simply summing (4) with a random stopping length in place of $l$
would require justification. For (2), if a procedure uses at most
$B$ individual readings, it uses at most $B$ nonempty trials.
The input density bound and data processing already imply
$B\ge\log(1/\alpha)/16$, even if the full initial conditions
of those $B$ trials were supplied.

For $\lambda>0$ introduce a reference experiment $Q$. Draw exactly
the same labels and use exactly the same design, leaving the common
branches alone. On a distinguishing branch return only independent
sensor noise. Under $Q$ at least one of the two possible errors has
probability at least $1/2$. Under the corresponding true law $P$ this
event has probability at most $\alpha$. For the observed transcripts,

$$
 D_{\rm KL}(Q\|P)\ge \tfrac12\log\frac{1}{4\alpha(1-\alpha)}
 \ge \tfrac1{10}\log(1/\alpha) .
$$

For the last inequality $4\alpha^{4/5}(1-\alpha)\le1$ on this
interval, by monotonicity and evaluation at $1/4$.

To bound this divergence from above, expose a common latent tape
of labels and initial states in the two experiments, with the states
on the distinguishing branch drawn according to $P$. Their values
are ignored by $Q$. This extension only increases relative entropy.
Conditionally on the tape and the past, one distinguishing reading
has Gaussian mean difference with entropy at most
$196 R^2/(2\lambda^2)$. Under $Q$, the number and locations of such
readings for any one trial are independent of its unused $z$ given
the labels. Hence the expected sum is at most
$1176 B/\lambda^2$, using $\mathbb E_P R^2\le12$. Common readings
cost zero. This proves the lower bound even with adaptive stopping
and reassignment of the remaining readings. The upper bound follows
by choosing $r=\max(1,\lceil\lambda^2\rceil)$ in (1).

The proof requires fresh realizations across trials and independent
sensor errors for repeated readings. A single long trajectory, a
sensor with persistent bias or a guarantee only on expected budget
has a different information model. The result neither
assumes nor proves temporal stationarity.

## Reproduction

Run `python3 -B checks/verify_lag_detection.py` for exact checks of the
Taylor margins, the moment and entropy constants, the block-size
optimization and an independent discrete Gaussian-mixture expansion.
The signed signal uses the separate coefficient and cutoff checks
in `checks/verify_time_increment.py`. For an independent cross-check
run `python3 -B checks/verify_lag_series.py`. It expands the passive
field before forming the products and evaluates the Gaussian polynomial
density directly. All 7,603 nonzero rational coefficients through
degree thirteen, including their key sets, agree across the three
truncation windows. The estimates here are proved analytically.
The finite checks do not simulate a turbulent flow.
