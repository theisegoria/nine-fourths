# An exact finite pressure-correction witness

The [pressure variant](PRESSURE_READINGS.md) uses carriers at $8K$.
The general proof using [HIDDEN_STRESS](HIDDEN_STRESS.md)
works with carriers $\pm10K e_j$ and padding at $30K e_3$.
For the target stress $-P'_K(P\otimes P)$ where $P$ denotes
the sphere box of [CROSS_SPECTRUM](CROSS_SPECTRUM.md), a
contraction starting at zero preserves **both** real
coefficients before translation and third coordinates
divisible by five. These two facts exclude changes to the
unit plateau. Any new occupied triad with the imaginary
background mode would need two new modes by band
separation, but those cannot cancel its third coordinate
$4\ell$ modulo five. All other new occupied triads have
real coefficients and zero real work. The common padding
can be chosen using
$$
 \|\nabla W\|_2^2\le 3(11K)^2\,25\,
                 \|P\|_{\mathrm{Fourier}\ 1}^2=O(K^{-9}).
$$
A deterministic upper bound for the last expression is
used in every sample. The padding coefficient is the
nonnegative square root of the gradient deficit divided
by $2(30K)^2$, with the division **inside** the square
root for a conjugate pair. No marker sign enters the
correction before translation. The altered target has
the same leading coefficient and baseline **order**,
although the baseline itself and the common viscosity
have changed.

## A direct alternative for a small instance

Here is an independent real-rational witness for the
stronger retained tensor equation, without fixed-point
iteration. In general it spends extra bandwidth as
the number of active modes grows. It preserves the
$30K$ cap for the explicit sparse sample below.

For each nonzero retained stress pair $\pm r$ assign
six private carrier centers $C$. At a center select
two real waves
$$
          C\mapsto u,\qquad -C+r\mapsto v
$$
and their conjugates. Take $C\cdot u=0$ and
$(-C+r)\cdot v=0$. This pair produces
$u\otimes v+v\otimes u$ at $r$ and $-r$, with all
other products constant or outside the cube. Choose
centers whose signed copies are widely separated.
One can solve the six-dimensional symmetric tensor
equation exactly by selecting six independent such
vectors and absorbing rational weights into $v$.

The construction is particularly convenient on
$K=1600$, $M=16$, $D=4096$. Before common translation
use the first five box positions
$$
 (48,60,5),\ (49,50,70),\ (50,49,70),\
 (50,50,25),\ (50,55,10)
$$
of lengths $77,99,99,75,75$ in the indexing order
chosen for the witness. These are genuine box labels.
A Householder reflection taking $e_3$ to the normalized
wave gives an exact rational orthonormal transverse
basis at each. On the five positions take
$$
       h=(1,0,0,0,0),\qquad
       g=(B,1,1,27,58)/64,\qquad B=\pm1
$$
and zero outside. These points belong to the topological
support of the sphere law since
$1+1+1+27^2+58^2=4096$ and $\sqrt D=64$. These samples test the coefficient identity. They do not estimate
any probability or expected error.

There are at most 25 distinct nonconstant frequency
pairs in the uncorrected stress. For each, select six
centers from a disjoint grid with step $2K$ in the
positive octant, each coordinate between $8K$ and $22K$.
Offsets have maximum norm below $K/10$. Distinct signed
centers remain more than $K$ apart even after the two
offsets, and all new waves miss the older frequencies
in low projections. For a center use two independent
rational transverse vectors in each plane, enumerate
their four symmetric products and retain at most one
new independent direction per center. The companion
checker certifies reaching dimension six at every
target, solves the small systems by rational elimination
and re-convolves the result independently. This witness
uses the same separated-band principle and arithmetic
invariants as the general proof, with different carriers.
The test strips the common velocity scale $K^{-6}$ from
$P$ and $W$ since all tensor equations are homogeneous
quadratics. The padding power can be specified exactly
by a nonnegative rational before taking its square root.

Run `python3 -B checks/verify_pressure_witness.py`.
