import Unification.CellBio.Fungi.PairOutput

/-!
# What a yield curve can rule out

A comparison of a balanced mixture with the two pure populations
constrains the sum of the two rare-type advantages in the paired-founder
model. Redistributing a mixed pair's output leaves the entire yield curve
unchanged. The curve alone cannot determine both advantages.
-/

namespace CellBio.Fungi.PairOutput
variable (a b c d : ℝ)

/-- The height above the chord is exactly the sum of invasion margins
times the frequency product. -/
theorem chord_gap (x : ℝ) :
    total a b c d x - ((1-x)*total a b c d 0 + x*total a b c d 1) =
      x*(1-x)*((c-a)+(b-d)) := by
  unfold total
  ring

theorem midpoint_excess_iff :
    (total a b c d 0 + total a b c d 1)/2 < total a b c d (1/2) ↔
      0 < (c-a)+(b-d) := by
  constructor <;> intro h <;> linarith only [chord_gap a b c d (1/2), h]

/-- A linear yield model cannot supply the two strict inequalities used
by the coexistence theorem. A single midpoint equality suffices. -/
theorem linear_excludes_mutual_invasion
    (h : total a b c d (1/2) = (total a b c d 0 + total a b c d 1)/2) :
    ¬ (a < c ∧ d < b) := by
  rintro ⟨hc, hb⟩
  exact h.not_gt ((midpoint_excess_iff a b c d).mpr (add_pos (sub_pos.mpr hc) (sub_pos.mpr hb)))

theorem allocation_invisible (u x : ℝ) :
    total a (b+u) (c-u) d x = total a b c d x := by
  unfold total
  ring

/-- Two declining yield curves agree everywhere. Only the first allocation
makes both types increase when rare. -/
theorem same_curve_distinct_drift :
    StrictAntiOn (total 4 2 5 1) (Set.Icc 0 1) ∧
    (∀ x, total 4 2 5 1 x = total 4 4 3 1 x) ∧
    update 4 2 5 1 (1/3) > 1/3 ∧ update 4 4 3 1 (1/3) < 1/3 := by
  refine ⟨falling_total 4 2 5 1 (by norm_num) (by norm_num), ?_, ?_, ?_⟩
  · intro x
    unfold total
    ring
  · norm_num [update]
  · norm_num [update]

#print axioms chord_gap
#print axioms midpoint_excess_iff
#print axioms linear_excludes_mutual_invasion
#print axioms allocation_invisible
#print axioms same_curve_distinct_drift
end CellBio.Fungi.PairOutput
