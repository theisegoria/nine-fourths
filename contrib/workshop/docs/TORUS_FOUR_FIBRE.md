# Exact rank and nonunique inversion for the N = 4 torus

For [issue #202](https://github.com/todd866/nine-fourths/issues/202), take
$N=4$ and the [double-commutator convention](https://github.com/todd866/workshop/blob/dd89ff7b1537c5123b92a3b954649188736da953/note/note.tex#L115-L124).
The maximum differential rank is **14** on both $\mathfrak{su}(4)$ and
$\mathfrak{sl}_4(\mathbb C)$. Every attainable real target has a whole
affine line of preimages. This resolves the rank-14 ambiguity in the [small-size
calculation](FIELD_JACOBIAN.md) for this operator.

## A direction invisible to the field

Take $U=\operatorname{diag}(1,i,-1,-i)$, $Ve_j=e_{j+1\bmod4}$ and
$L(X)=[U,[U^*,X]]+[V,[V^*,X]]$. The basis $E_{ab}=U^aV^b$ diagonalizes
$L$ with eigenvalues $s(a)+s(b)$, where $s=(0,2,4,2)$. Only the identity
has eigenvalue zero. On the traceless space write $W=LP$ and
$F(P)=Q(LP)=[P,LP]$. This invertible input change preserves differential rank.

Set $J=U^2V^2$. It is a traceless Hermitian involution with two eigenspaces
of dimension two. Conjugation by $J$ multiplies $E_{ab}$ by $(-1)^{a+b}$.
Among the even modes only $I,J$ have eigenvalues different from 4.
Consequently the block diagonal matrices with **each** block traceless
in a $J$-eigenbasis are exactly the eigenvalue-4 space. Indeed the two
trace conditions remove the $I,J$ coefficients by trace orthogonality.

For any skew-Hermitian traceless $P$, let $D=(L-4I)P$ and
$R=(D-JDJ)/2$. The even part of $D$ is a multiple of $J$, and
$R$ has blocks $\left(\begin{smallmatrix}0&B\\-B^*&0\end{smallmatrix}\right)$.
Take any singular value decomposition $B=S\Sigma T^*$ and put
$Z=\operatorname{diag}(i,-i)$,
$H=\operatorname{diag}(SZS^*,TZT^*)$ in the same block basis.
This is nonzero even at zero or repeated singular values. Both blocks
are traceless, so $LH=4H$. Since $Z$ commutes with $\Sigma$, $H$ commutes
with $R$ and hence with $D$. For every real $t$,

$$F(P+tH)=[P+tH,D]=F(P).$$

Thus $W+4tH$ is an affine line in the vorticity fibre. In particular the
Jacobian has a kernel everywhere on the real form. Its determinant is a
polynomial in real basis coordinates, so vanishing on all real tuples
implies vanishing also on the complexification.

## Sharpness by a real certificate

Take the following skew-Hermitian stream in the original clock basis.

$
P=\begin{pmatrix}
2i&1+2i&2&-1\\
-1+2i&-2i&1&0\\
-2&-1&2i&1+2i\\
1&0&-1+2i&-2i
\end{pmatrix}.
$

Use the first three imaginary diagonal entries followed by real and imaginary
parts of each strictly upper entry in lexicographic order. In these coordinates
$DF_P(H)=[H,LP]+[P,LH]$ has leading order-14 minor **3298534883328**.
The script also checks all 15 columns by exact central differences with the
independent cyclic stencil, and computes the rank after multiplying by
$L^{-1}$ on the right. For this witness the simpler direction
$i(R^2-\operatorname{tr}(R^2)I/4)$ is nonzero. Its block traces vanish
because $BB^*$ and $B^*B$ have equal trace. The SVD argument above covers
the cases where that formula vanishes.

Run from the root with Python 3 and SymPy using
`python3 checks/verify_torus_four_fibre.py`.

The nonzero minor and determinant identity give generic rank 14.
By the characteristic-zero Jacobian criterion the complex image closure
has dimension 14, so the map is not dominant. The real image has measure
zero by Sard's theorem. The argument does not characterize which individual
targets are attainable or describe entire fibres. It uses the eigenvalue
coincidence specific to this operator at this size. The centred Fourier
symbol already separates $(1,1)$ and $(0,2)$, so that argument does not
apply to it.
