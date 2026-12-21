# Fungal coordination and reproductive conflict

In *Neurospora crassa*, a lineage can gain a larger share of a shrinking
spore pool. To compare success across scales, retain both the fraction of
spores assigned to a lineage and the colony's total output. To compare
signalling across partners, retain which observations occurred together.
A separate activity count for each tip loses that information.

## Observations

| Scale | Reported result | Distinction to retain |
| --- | --- | --- |
| Cell tips | [Fleissner et al. (2009)](https://doi.org/10.1073/pnas.0907039106) observed alternating recruitment of MAK-2 and SO during communication between germlings. | Protein localisation at one tip and its timing relative to the partner |
| Partner choice | [Heller et al. (2016)](https://doi.org/10.1371/journal.pbio.1002431) identified communication groups among wild isolates. | Pre-contact communication, genealogical relatedness and compatibility after fusion |
| Colony | [Bastiaans et al. (2016)](https://doi.org/10.1038/ncomms11435) found that higher relatedness protected cooperation over generations. | Composition within colonies and differences between colonies |
| Population | [Somatic deficiency causes reproductive parasitism in a fungus (2021), Fig. 1](https://doi.org/10.1038/s41467-021-21050-5) reports a competitive benefit for the focal lineage up to about 30% initial frequency and a disadvantage at higher frequencies. Total spore yield declined as its initial frequency rose. | Starting mixture, share among descendants and absolute output |

The last comparison uses the whole competition mixture. A nuclear fraction
inside a fused mycelium has a different denominator. The reported crossover
belongs to that comparison. It supplies no universal constant for fungi.

## What two tip records can tell us

[TipCoordination](../lean/mathlib/Unification/CellBio/Fungi/TipCoordination.lean)
uses a common observation window. If each tip is active at two of four
ticks, they can be active together every time or take turns perfectly.
For activity sets A and B the number of ticks with exactly one active tip
is |A| + |B| − 2|A ∩ B|. It cannot exceed either the total active count or
the total inactive count. One consequence on paper is that reordering paired ticks preserves this number,
so an alternating sequence and two long blocks can score equally well.
The statistic tests complementarity. A test of switching needs temporal order.

## A model of frequency dependence

[PairOutput](../lean/mathlib/Unification/CellBio/Fungi/PairOutput.lean)
assumes independent random partners and pooling of expected outputs.
The entries give output per founder.

| Founder | A partner | B partner |
| --- | ---: | ---: |
| A | a | b |
| B | c | d |

At B fraction x, expected output per founder is
W(x) = a(1−x)² + (b+c)x(1−x) + dx². In B to A odds r = x/(1−x),
the next odds are r(c+dr)/(a+br). Suppose outputs are positive, c > a
and b > d. Each type then has the higher expected output when rare.
The equilibrium odds are z = (c−a)/(b−d). Each round multiplies the
signed distance from z by (a+dr)/(a+br), strictly between zero and one.
Along the trajectory this factor is bounded above by its value at the
smaller of the starting and equilibrium odds. Lean proves convergence in odds for
every mixed start. The factor also shows why the trajectory cannot cross
the equilibrium. Converting odds back to fractions via r/(1+r) preserves
the limit. Pure starts lie outside the convergence theorem. They remain
pure by direct counting because the model has no mutation or immigration.

A separate condition, 2d < b+c ≤ 2a, makes W strictly decreasing.
For example, take (a,b,c,d) = (4,2,5,1). Starting at one quarter B,
the next fraction is 8/29 and the limiting fraction is one half.
Expected output falls from 29/8 towards 3. These numbers illustrate
the model. They were chosen independently of the reported crossover.

## What changes when founders occupy different patches?

[PatchShare](../lean/mathlib/Unification/CellBio/Fungi/PatchShare.lean)
considers a separate model. Give each patch weight proportional to its
starting size. Let x denote its focal fraction, m the weighted mean across
patches and V the weighted variance. Suppose the patch produces B − cx
units per founder and the focal lineage receives x(B − cx) + kx(1 − x).
Only use parameters for which both lineages have nonnegative output in
each patch and pooled output is positive.

After pooling, the focal fraction rises exactly when

**k m(1 − m) > (k + c) V.**

At fixed m and positive k and c, variation between patches reduces the
within-patch gain from mixed membership and gives less weight among
descendants to patches with many focal founders. Both effects enter the
same threshold. For two equally large patches with B = 4, c = 2 and k = 1,
the starting mean is one half in both rows.

| Initial fractions | Variance | Pooled focal fraction |
| --- | ---: | ---: |
| 1/4 and 3/4 | 1/16 | 25/48 |
| 1/8 and 7/8 | 9/64 | 85/192 |

These are illustrative calculations. Patch variance is a property of the
initial distribution. The model does not derive it from tip recognition.

## When communication groups matter

[Assortment](../lean/mathlib/Unification/CellBio/Fungi/Assortment.lean)
connects partner choice to the patch comparison. Draw the first founder
at random. With probability p, draw the second independently from the
first founder’s communication group. Otherwise draw independently from
the whole population. Each pair forms a patch. This is a proposed sampling
law. Heller et al. report cross-group communication, including a group
that interacts with several others. A group label alone cannot specify
the probability of forming a pair.

Let m be the population fraction of the focal lineage and G the variance
of that fraction across communication groups, weighted by group size.
The probability that both founders are focal is m² + pG. The variance
of the focal fraction **among pairs** is therefore [m(1−m) + pG]/2.
The distinction matters even under random pairing, which leaves a
sampling variance of m(1−m)/2. Substituting in the patch result gives
the exact condition for an increase in focal share,

**(k − c)m(1 − m) > (k + c)pG.**

When every group has the same composition, preference has no effect on
this comparison. For two equally common groups with focal fractions 1/6
and 5/6, take B = 2, c = 1 and k = 2. The next share is 1/2 + (3 − 4p)/36.
It rises to 7/12 under random pairing and falls to 17/36 under exclusive
within-group pairing. The direction changes at p = 3/4. This example
holds the composition of the groups fixed for one round. It does not
predict how those groups form or persist.

## A check against the published yields

[YieldCurve](../lean/mathlib/Unification/CellBio/Fungi/YieldCurve.lean)
gives a diagnostic for the independent pairing model. Let L(x) be the
straight line joining the two pure-population yields. For fixed outputs,

**W(x) − L(x) = x(1 − x)[(c − a) + (b − d)].**

Here a, b, c and d have the meanings in the paired-founder table.
Both lineages having an advantage when rare puts every interior yield
above the line. A linear yield cannot give both strict advantages.
Even without those advantages, the difference cannot change sign inside
the interval. Conversely, redistributing a mixed pair’s output between
the two lineages can reverse their relative success without changing
any total yield. A declining yield alone cannot diagnose exploitation.

The [published source workbook](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41467-021-21050-5/MediaObjects/41467_2021_21050_MOESM6_ESM.xlsx)
contains a main sheet named **Figure 1b** and a separate inset. The
[reproduction script](../checks/verify_fungal_yields.py) checks the
workbook digest and uses the main sheet only. It uses the recorded
starting fractions and the reported yield scale. Six of nine interior
means lie below the endpoint line and three above. The observed means
therefore cannot be interpolated exactly by a single fixed pair law.

For each mean y with plotted half-width h, allow y to range from y − h
to y + h. Vary both endpoint means over their own bars as well. The
following are all the interior points whose gap retains its sign.

| Starting fraction | Mean minus line | Smallest gap | Largest gap |
| ---: | ---: | ---: | ---: |
| 0.25373 | −0.74540 | −1.44354 | −0.04726 |
| 0.49223 | −0.25212 | −0.48752 | −0.01671 |
| 0.78502 | +0.28469 | +0.00871 | +0.56067 |

These are sensitivity ranges at fixed starting fractions. The authors
report pointwise 95% confidence intervals from three biological replicates.
The ranges share endpoints and have no assigned simultaneous confidence
level. The comparison neither rejects a population law at a specified
significance level nor identifies a cause of the departures. In particular,
the linear patch yield above also cannot reproduce the observed curvature
at fixed m, even if pairing changes. A richer yield model would need an
independent biological justification.

## Interpretation and limits

[FractalCooperation](../lean/mathlib/Games/Papers/FractalCooperation.lean)
gives a general Price decomposition. [Circulation](../lean/mathlib/Unification/CellBio/Networks/Circulation.lean)
shows why a stationary snapshot can miss directed dynamics. Neither the
timing of protein recruitment nor a measured change of reproductive share
identifies a unique interaction law. In particular, communication groups
give a reason to question independent pairing.

**Thesis.** A shared biological code could preserve a relation between
partners that each partner's separate record loses. Alternation is a
candidate relation. Establishing a code would also require evidence that a
reader uses that relation and that its use affects subsequent interactions.
The population model leaves this link open.
