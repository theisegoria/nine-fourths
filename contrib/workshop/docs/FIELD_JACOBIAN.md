# Differential ranks for the Euler–Zeitlin inversion question

For [issue #202](https://github.com/todd866/nine-fourths/issues/202), use the
positive operators of [the note](https://github.com/todd866/workshop/blob/dd89ff7b1537c5123b92a3b954649188736da953/note/note.tex#L94-L125), on the full traceless
space of dimension $N^2-1$. No orbit or quotient is imposed.
Write $W=LP$, where $L$ is invertible on that space. Then

$$
DQ_W(K)=[L^{-1}K,W]+[P,K],\qquad
D(Q\circ L)_P(H)=[H,LP]+[P,LH].
$$

The ranks agree by invertibility. The latter formula is the coefficient
of $t$ in $[P+tH,L(P+tH)]$. Each column is checked by subtracting the
two field values at $P+H$ and $P-H$ and dividing by two. In contrast,
the existing one-evaluation check fixes a scalar output functional and
ranks its polar form. Here the state is fixed and the output varies.

## Certificates at the specified points

Run from the repo root with Python 3 and SymPy (tested with 1.12 and 1.14.0).

```sh
set -o pipefail
python3 checks/verify_field_jacobian.py | diff -u checks/field_jacobian.txt -
```

| N | sphere | double commutator | centred Fourier |
|---|---:|---:|---:|
| 2 | 0 | 2 | 2 |
| 3 | 5 | 7 | 7 |
| 4 | 12 | 14 | 15 |
| 5 | 21 | 24 | 24 |
| 6 | 32 | 35 | 35 |
| 7 | 45 | 48 | 48 |
| 8 | 60 | 63 | 63 |

Indices start at zero. Set $c(i,j)=((17i+31j+7ij+11)^3\bmod 101)-50$
using nonnegative residues. On the sphere $P_{ij}=c(i,j)$ with the trace
subtracted from the last diagonal entry. Use the rational spin basis
of `verify_one_evaluation_rank.py` (reverse the weight order and rescale
basis vectors from the note). Inputs are off-diagonal units and
$E_{ii}-E_{N-1,N-1}$ for $i<N-1$. Outputs retain every matrix entry.
Elimination is over the rationals.

For each spin generator $J$, $\mathrm{ad}_J$ commutes with the spin
Casimir by rotational invariance and is skew for the trace pairing.
Self-adjointness of $L$ therefore gives
$\mathrm{tr}(J[P,LP])=\mathrm{tr}([J,P]LP)=0$ by moving both operators
to the other factor. This is the angular momentum constraint
([Modin and Viviani, §2](https://doi.org/10.1017/jfm.2022.457)).
The code checks three independent generators against every column.
Their annihilator has dimension $N^2-4$ since the trace pairing on
traceless matrices is nondegenerate. The [path argument](SPHERE_INVERSION.md) attains this bound for every size.
At $N=2$, $L=2I$ on the traceless space, so the field vanishes identically.

On each torus take $P=\sum_{(a,b)\ne(0,0)}(1+c(a,b))U^aV^b$.
With $q$ a primitive $N$th root and $UV=qVU$, column $(a,b)$
gets the contribution from mode $(c,d)$ at $(a+c,b+d)$ modulo $N$

$$
P^{\rm mode}_{cd}(\lambda_{cd}-\lambda_{ab})(q^{-bc}-q^{-da}).
$$

Here $\lambda_{ab}=s(a)+s(b)$ with $s(a)=2-q^a-q^{-a}$ or
$s(a)=\min(a,N-a)^2$. The direct field check builds clock and shift
matrices in entry coordinates, independent of the phase formula.
The script checks invertibility and reduces modulo 2521 at the first
positive residue of exact order $N$. An integral cyclotomic minor
nonzero after reduction is nonzero in characteristic zero. Thus full
rank after reduction certifies full complex rank. For $N\le4$ the script
also computes rank over $\mathbb Q(\zeta_N)$ directly, including all
deficient cases. A deficient modular rank alone would give no upper bound.

Both torus symbols at $N=2,3$ have just two nonzero eigenvalues.
Writing $P=A+B$ in the corresponding eigenspaces gives a scalar
multiple of $[A,B]$, invariant under $(A,B)\mapsto(tA,t^{-1}B)$.
The tangent $(A,-B)$ is a nonzero kernel vector away from zero.
The displayed ranks therefore attain the global upper bound $N^2-2$
in these cases. The [size-four fibre argument](TORUS_FOUR_FIBRE.md)
shows the double-commutator maximum at $N=4$ is exactly 14.

A full target rank at one point implies dominance over the complex numbers
by the submersion theorem. This applies to the reduced sphere target at
every size, the full centred target for 4–8 and the full double target
for 5–8. For each torus symbol the eigenvalues are real and even, so
$L$ preserves the real form. In real basis coordinates a maximal minor
nonzero somewhere over $\mathbb C$ cannot vanish at every real point.
Thus these full torus ranks also give nonempty real interior at the listed
sizes. This makes no claim of real surjectivity or of torus ranks beyond
the table. The full traceless sphere target is impossible by angular
momentum. The [real inverse at size three](SPHERE_INVERSION.md) uses
a separate construction in the spin complement.
