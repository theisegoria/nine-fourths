# Mixed resolutions on one prime evolution

Two records can read exactly the same prime modes and still fail to
translate. Whether every label matters makes a difference even when
the finer grid divides each coarse cell evenly.

The [Workshop flow](../lean/dimensional-unification/DimensionalUnification/Whole.lean#L48-L56)
starts at zero. Write its phase in turns as
`xₚ(t) = frac(t log(p)/(2π))`. Compare these two conventions.

* The [three-file core](https://github.com/todd866/dimensional-unification/blob/1fef1424a502c1cf667b154dde56a313e6859d15/DimensionalUnification/Whole.lean#L161-L175)
  takes `floor(Nx)` on the unit turn, including the left endpoint.
* Workshop's [WholeJoin.windowOf](../lean/dimensional-unification/DimensionalUnification/Hangs/WholeJoin.lean#L28-L38)
  reads the same value on open cells and gives **zero on every edge**
  of its own grid. See the [open arcs](../lean/dimensional-unification/DimensionalUnification/Whole.lean#L457-L460).

Use any two finite lists of primes. The source uses N windows per
turn and the target M, with N,M positive integers. Repetitions within
a list simply copy readings. After removing duplicates let a,b,c count
the source-only, target-only and shared primes respectively.

## Exact joint capacity and translation

For any real threshold s, require coverage of every label t > s by a
finite carrier with two deterministic decoders. The minimum carrier
size is the number of distinct joint words, since each state yields
one word pair and the attained pairs themselves suffice. Put

    g = gcd(N,M),  K = N + M − g,  h = min(N,M)
    D = 0                                      if N = M
        h − 1 + max(0, h − g − 1)              otherwise.

The exact minimum is

    core       N^a M^b K^c
    Workshop   N^a M^b (K^c + c D K^(c−1)).

Take the second summand as zero when c = 0. In particular, one window
on either grid gives K = max(N,M), D = 0. Empty lists are allowed.

A rule from the source word to the target word works for every t > s
in either convention when the target is empty or M = 1. Otherwise:

* **Core.** Such a rule exists exactly when b = 0 and M divides N.
* **Workshop.** Such a rule exists exactly when b = 0 and M = N.

For example, with two shared modes, N = 4 and M = 2, the core needs
16 joint states and Workshop needs 24. At phase 3/4 the source resets
to 0 and the target reads 1. Both shared primes can show this discrepancy
separately but never together. Treating them as unrestricted phase
coordinates instead of one evolution would incorrectly give 25.

### Proof

**Interiors.** On a shared mode the union of both grids cuts the turn
into K intervals by inclusion-exclusion. The joint word changes at
each cut and never repeats on these intervals, since each pair of
ordinary cells intersects in an interval. Core edges give the pair
immediately to their right. All combinations of open intervals on
distinct primes occur arbitrarily late by
[`dense_reading`](../lean/dimensional-unification/DimensionalUnification/Whole.lean#L439-L446).
This gives the first count.

**One edge.** For the reset convention, exchange coordinates if
necessary so N < M. A shared grid edge gives (0,0), already attained.
In every N-cell with index i > 0 there is a strictly interior M-edge,
giving the new pair (i,0), since the ordinary zeroth M-cell ends
before that N-cell starts. This adds N−1 pairs. The N−g unshared
N-edges i/N give distinct pairs (0,floor(iM/N)). If N divides M
there are none. Otherwise exactly i = 1 gives an already ordinary
pair, since its M-cell intersects (0,1/N), whereas for i ≥ 2 the
M-cell starts strictly above 1/N. The remaining pairs are disjoint
from the first group. This proves the formula for D, including N = 1.
For equal grids all resets are simultaneous and give (0,0).

**Several primes.** At nonzero t two distinct primes cannot both lie
on rational edges. That would make their log ratio rational, contrary
to unique prime factorization. At zero the word is ordinary. One
specified edge can be attained arbitrarily late with all other modes
in arbitrary prescribed open cells. Indeed choose smaller open arcs
strictly inside those cells. For a sufficiently small δ > 0, shifts
of label by at most δ keep each smaller arc inside its cell. By density
beyond s+1, hit the smaller arcs simultaneously with the selected mode
in the short open arc immediately before its edge, of length less than
δ log(p)/(2π). Advance the label until that mode reaches the edge.
The same argument works if there are no other modes. Thus an extra
pair occurs on exactly one shared prime at a time, with all ordinary
choices available on the others. This gives the second count.

**Translation.** The source attains N^(a+c) words. A rule exists
exactly when the joint count is this small, since projection onto the
source is surjective. For a nontrivial target we need b = 0 and then
c > 0. Equality K = N means g = M. For a proper multiple of M ≥ 2
we have D ≥ M−1 > 0, so the reset convention fails exactly there
among these divisible grids.

## Best prediction from one source word

Under Haar sampling of the whole, or limiting uniform real labels in
[s,s+T] as T grows, the best probability of correctly predicting the
**entire** target from the source alone is the same for both rules.
It is

    M^(−b) [ (n min(n,m) − floor(r²/4)) / (nm) ]^c,

where n = N/g, m = M/g, and r = m when n ≥ m, otherwise
r = max(0,2n−m). In the 4-to-2 example the probability is one.

Indeed Haar gives independent uniform turns on distinct primes.
The [uniform Haar theorem](../lean/dimensional-unification/DimensionalUnification/Whole.lean#L377-L388)
gives the same limiting masses. Approximate each box indicator above
and below by continuous functions with arbitrarily small integral gap,
since its finitely many boundary hyperplanes are Haar-null. Edge
changes have zero limiting mass. There are finitely many joint words,
so maximizing success commutes with this limit. For each source word
take the largest joint mass among target words. Randomizing only
averages the choices. The sum of these maxima factors over primes,
with a factor 1/M for each unseen target prime.

For one shared prime, measure lengths in ticks of 1/lcm(N,M).
There are g identical blocks of nm ticks, with n source cells of
length m and m target cells of length n. Within a block:

* If n ≥ m, each source cell pays a loss from its full m ticks only
  when split by a target edge. The m−1 internal target edges have
  distinct nonzero residues u modulo m by coprimality. Their losses
  are min(u,m−u).
* If n < m, the best possible overlap per source cell is n. Starting
  residues u modulo n run through 0 to n−1. There is a full target
  cell unless 0 < u < 2n−m. In that case the two overlaps are n−u
  and m−n+u, with loss min(u,2n−m−u).

In either case the sum of the losses is floor(r²/4), by pairing
symmetric residues. More generally the positive joint masses have
lengths k = 1,…,min(n,m) in ticks, each with multiplicity 2g except
the longest with multiplicity |N−M|+g. In one block each shorter k
appears once in each direction between consecutive unlike edges:
for the distance from an m-grid edge to the next n-grid edge use
the distinct nonzero residues modulo n, and conversely modulo m.
No edge intervenes at distances below both cell lengths. Subtract
these shorter gaps from K to count the longest ones.

These results concern reading one prime evolution. They give no
assumption about the distribution of registration events or a law
for a discretely sampled clock.

## Reproduction

Run `python3 -B checks/verify_mixed_resolution_joins.py` with Python
3.10 or later. It enumerates common-grid midpoints and edges at
N,M = 1–64, then assembles independently read words over three primes
at N,M = 1–5, including empty and repeated lists. The second test uses
the one-edge lemma above. These finite tests exercise the formulas.
The density and all-size arguments are written proofs.
