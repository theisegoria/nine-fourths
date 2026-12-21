import Unification.CellBio.Fungi.PairOutput

/-!
# What a reversal of lineage ranks rules out

The same paired-founder update applied for the same number of steps
preserves the order of nonnegative starting odds. The second result gives
the exact uniform error criterion for the larger class of all monotone
frequency predictors, with starting frequencies taken as given.
-/

namespace CellBio.Fungi.RankReversal

open PairOutput

variable {a b c d r s : ℝ}

theorem update_order (ha : 0 < a) (hb : 0 ≤ b) (hc : 0 ≤ c) (hd : 0 ≤ d)
    (hr : 0 ≤ r) (hrs : r ≤ s) :
    0 ≤ update a b c d r ∧ update a b c d r ≤ update a b c d s := by
  have hs := hr.trans hrs
  unfold update
  constructor
  · positivity
  · apply (div_le_div_iff₀ (by positivity) (by positivity)).mpr
    have h := mul_nonneg (sub_nonneg.mpr hrs)
      (show 0 ≤ a*c + a*d*(r+s) + b*d*r*s by positivity)
    linarith only [h]

theorem iterate_order (ha : 0 < a) (hb : 0 ≤ b) (hc : 0 ≤ c) (hd : 0 ≤ d)
    (hr : 0 ≤ r) (hrs : r ≤ s) (n : ℕ) :
    0 ≤ (update a b c d)^[n] r ∧
      (update a b c d)^[n] r ≤ (update a b c d)^[n] s := by
  induction n with
  | zero => exact ⟨hr, hrs⟩
  | succ n ih =>
    rw [Function.iterate_succ_apply', Function.iterate_succ_apply']
    exact update_order ha hb hc hd ih.1 ih.2

/-- A monotone predictor with values in the unit interval exists exactly
when no ordered pair has a downward gap greater than twice the error. -/
theorem fit_iff {ι : Type*} (x y : ι → ℝ) (hy : ∀ i, y i ∈ Set.Icc (0 : ℝ) 1)
    {e : ℝ} (he : 0 ≤ e) :
    (∃ f : ℝ → ℝ, Monotone f ∧ (∀ t, f t ∈ Set.Icc (0 : ℝ) 1) ∧
      ∀ i, |f (x i) - y i| ≤ e) ↔
    ∀ i j, x i ≤ x j → y i ≤ y j + 2 * e := by
  constructor
  · rintro ⟨f, hf, _, herr⟩ i j hij
    linarith only [(abs_le.mp (herr i)).1, (abs_le.mp (herr j)).2, hf hij]
  · intro h
    let S := fun t : ℝ => {z : ℝ | z = 0 ∨ ∃ i, x i ≤ t ∧ z = y i - e}
    have ne (t : ℝ) : (S t).Nonempty := ⟨0, Or.inl rfl⟩
    have ub (t : ℝ) : ∀ z ∈ S t, z ≤ 1 := by
      rintro z (rfl | ⟨i, _, rfl⟩)
      · exact zero_le_one
      · exact (sub_le_self _ he).trans (hy i).2
    have bd (t : ℝ) : BddAbove (S t) := ⟨1, fun {z} hz => ub t z hz⟩
    refine ⟨fun t => sSup (S t), ?_, ?_, ?_⟩
    · intro u v huv
      apply csSup_le_csSup (bd v) (ne u)
      rintro z (rfl | ⟨i, hi, rfl⟩)
      · exact Or.inl rfl
      · exact Or.inr ⟨i, hi.trans huv, rfl⟩
    · intro t
      exact ⟨le_csSup (bd t) (Or.inl rfl), csSup_le (ne t) (ub t)⟩
    · intro j
      apply abs_le.mpr
      constructor
      · have hl : y j - e ≤ sSup (S (x j)) :=
          le_csSup (bd _) (Or.inr ⟨j, le_rfl, rfl⟩)
        linarith only [hl]
      · apply sub_le_iff_le_add.mpr
        apply csSup_le (ne _)
        rintro z (rfl | ⟨i, hi, rfl⟩)
        · exact add_nonneg he (hy j).1
        · linarith only [h i j hi]

#print axioms update_order
#print axioms iterate_order
#print axioms fit_iff

end CellBio.Fungi.RankReversal
