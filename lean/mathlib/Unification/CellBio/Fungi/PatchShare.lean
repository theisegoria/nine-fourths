import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
# Pooling across fungal patches

Weights describe initial patch sizes. The output of a patch per initial
founder is B − c x. The focal lineage receives its proportional share plus
k x (1 − x). For biological use, shares must lie in [0,1], weights must be
nonnegative and both lineage outputs must be nonnegative in each patch.
The comparison itself only needs normalisation and positive pooled output.
-/

noncomputable section
namespace CellBio.Fungi.PatchShare
variable {ι : Type*}

def mean (s : Finset ι) (w x : ι → ℝ) : ℝ := ∑ i ∈ s, w i * x i
def variance (s : Finset ι) (w x : ι → ℝ) : ℝ := ∑ i ∈ s, w i * (x i - mean s w x) ^ 2
def poolTotal (s : Finset ι) (w x : ι → ℝ) (B c : ℝ) : ℝ := ∑ i ∈ s, w i * (B - c * x i)
def focalTotal (s : Finset ι) (w x : ι → ℝ) (B c k : ℝ) : ℝ :=
  ∑ i ∈ s, w i * (x i * (B - c * x i) + k * x i * (1 - x i))

lemma variance_nonneg (s : Finset ι) (w x : ι → ℝ) (hw : ∀ i ∈ s, 0 ≤ w i) :
    0 ≤ variance s w x :=
  Finset.sum_nonneg fun i hi => mul_nonneg (hw i hi) (sq_nonneg _)

lemma variance_eq_sum_sq_sub_sq (s : Finset ι) (w x : ι → ℝ) (hw1 : ∑ i ∈ s, w i = 1) :
    variance s w x = (∑ i ∈ s, w i * x i ^ 2) - (mean s w x) ^ 2 := by
  unfold variance
  have h1 : ∑ i ∈ s, w i * (x i - mean s w x) ^ 2 =
      ∑ i ∈ s, (w i * x i ^ 2 - 2 * mean s w x * (w i * x i) + (mean s w x) ^ 2 * w i) :=
    Finset.sum_congr rfl fun i _ => by ring
  rw [h1, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum, hw1]
  change (∑ i ∈ s, w i * x i ^ 2) - 2 * mean s w x * mean s w x + (mean s w x) ^ 2 * 1 = _; ring

lemma poolTotal_eq (s : Finset ι) (w x : ι → ℝ) (B c : ℝ) (hw1 : ∑ i ∈ s, w i = 1) :
    poolTotal s w x B c = B - c * mean s w x := by
  unfold poolTotal
  have h1 : ∑ i ∈ s, w i * (B - c * x i) = ∑ i ∈ s, (B * w i - c * (w i * x i)) :=
    Finset.sum_congr rfl fun i _ => by ring
  rw [h1, Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum, hw1]
  change B * 1 - c * mean s w x = _; ring

lemma focalTotal_eq (s : Finset ι) (w x : ι → ℝ) (B c k : ℝ) :
    focalTotal s w x B c k = (B + k) * mean s w x - (c + k) * ∑ i ∈ s, w i * x i ^ 2 := by
  unfold focalTotal
  have h1 : ∑ i ∈ s, w i * (x i * (B - c * x i) + k * x i * (1 - x i)) =
      ∑ i ∈ s, ((B + k) * (w i * x i) - (c + k) * (w i * x i ^ 2)) :=
    Finset.sum_congr rfl fun i _ => by ring
  rw [h1, Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum]; rfl

theorem pooled_focal_fraction_gt_mean_iff (s : Finset ι) (w x : ι → ℝ) (B c k : ℝ)
    (hw1 : ∑ i ∈ s, w i = 1) (hT : 0 < poolTotal s w x B c) :
    focalTotal s w x B c k / poolTotal s w x B c > mean s w x ↔
      k * mean s w x * (1 - mean s w x) > (k + c) * variance s w x := by
  have hdiff : focalTotal s w x B c k - mean s w x * poolTotal s w x B c =
      k * mean s w x * (1 - mean s w x) - (k + c) * variance s w x := by
    rw [focalTotal_eq, poolTotal_eq s w x B c hw1, variance_eq_sum_sq_sub_sq s w x hw1]; ring
  rw [gt_iff_lt, lt_div_iff₀ hT]
  constructor <;> intro h <;> linarith only [hdiff, h]

#print axioms variance_nonneg
#print axioms variance_eq_sum_sq_sub_sq
#print axioms poolTotal_eq
#print axioms focalTotal_eq
#print axioms pooled_focal_fraction_gt_mean_iff
end CellBio.Fungi.PatchShare
