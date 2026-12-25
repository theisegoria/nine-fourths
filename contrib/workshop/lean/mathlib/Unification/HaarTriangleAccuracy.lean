-- SPDX-License-Identifier: Apache-2.0
import Unification.HaarTriangleSamples
import Mathlib.LinearAlgebra.Matrix.Gershgorin

/-! # Stability of the paired sample count

With m < n³ nodes the worst entrywise error is at least 1/(m+1).
When m = n³ - 1 this is attained by removing the zero node of the cyclic
grid and keeping the original weights. We do not require weights to sum to one.
-/
noncomputable section
namespace Unification.HaarTriangle.Samples
open TripodRecord
variable {n : ℕ} {S : Type*} [Fintype S]

def approxEntry (w : S → ℂ) (u v z : S → Fin n → ℂ) (a b c : Edge n) : ℂ :=
  ∑ x, w x * ((u x a.1 * starRingEnd ℂ (v x a.2)) *
    (v x b.1 * starRingEnd ℂ (z x b.2)) *
    (z x c.1 * starRingEnd ℂ (u x c.2)))

/-- A rank-deficient square matrix must miss an identity entry by at least 1/d. -/
theorem identity_error {d : ℕ} (M : Matrix (Fin d) (Fin d) ℂ) (hr : M.rank < d) :
    ∃ i j, (1 : ℝ) ≤ d * ‖M i j - (1 : Matrix (Fin d) (Fin d) ℂ) i j‖ := by
  by_contra! h
  have hd : M.det ≠ 0 := by
    apply det_ne_zero_of_sum_row_lt_diag
    intro i
    let e := fun j => ‖M i j - (1 : Matrix (Fin d) (Fin d) ℂ) i j‖
    have hd' : (0 : ℝ) < d := by exact_mod_cast Nat.zero_lt_of_lt hr
    have hsum : ∑ j, e j < 1 := by
      apply lt_of_mul_lt_mul_left _ hd'.le
      rw [Finset.mul_sum, mul_one]
      have hh := Finset.sum_lt_sum_of_nonempty (Finset.univ_nonempty_iff.mpr ⟨i⟩)
        (fun j _ => show (d : ℝ) * e j < 1 from h i j)
      simpa using hh
    rw [← Finset.sum_erase_add _ e (Finset.mem_univ i)] at hsum
    have hoff : ∑ j ∈ Finset.univ.erase i, e j =
        ∑ j ∈ Finset.univ.erase i, ‖M i j‖ := by
      refine Finset.sum_congr rfl fun j hj => ?_
      simp [e, Matrix.one_apply, (Finset.mem_erase.mp hj).1.symm]
    rw [hoff] at hsum
    have ht : (1 : ℝ) ≤ ‖M i i‖ + e i := by
      simpa [e, Matrix.one_apply, norm_sub_rev (1 : ℂ) (M i i), add_comm] using
        norm_sub_le (M i i) (M i i - 1)
    linarith
  exact hr.not_ge (by rw [Matrix.rank_of_det_ne_zero hd, Fintype.card_fin])

/-- Apply the rank obstruction on just m+1 distinct triples. -/
theorem undersampling (w : S → ℂ) (u v z : S → Fin n → ℂ)
    (h : Fintype.card S < n^3) :
    ∃ a b c, (1 : ℝ) ≤ (Fintype.card S + 1 : ℝ) *
      ‖approxEntry w u v z a b c - triangleWireTensor n a b c‖ := by
  let d := Fintype.card S + 1
  have hc : Fintype.card (Fin d) ≤ Fintype.card (Triple n) := by
    simpa [Triple, pow_succ, mul_assoc, d] using Nat.succ_le_of_lt h
  let t := (Function.Embedding.nonempty_of_card_le hc).some
  let A : Matrix (Fin d) S ℂ := Matrix.of fun i x => w x * value u v z x (t i)
  let B : Matrix S (Fin d) ℂ := Matrix.of fun x j => starRingEnd ℂ (value u v z x (t j))
  have hr : (A * B).rank < d :=
    Nat.lt_succ_of_le ((Matrix.rank_mul_le_left A B).trans (Matrix.rank_le_card_width A))
  obtain ⟨i, j, hij⟩ := identity_error (A * B) hr
  let a := ((t i).1, (t j).2.1)
  let b := ((t i).2.1, (t j).2.2)
  let c := ((t i).2.2, (t j).1)
  refine ⟨a, b, c, ?_⟩
  have hf : (A * B) i j = approxEntry w u v z a b c := by
    rw [Matrix.mul_apply, approxEntry]
    apply Finset.sum_congr rfl
    intro x _
    simp only [A, B, Matrix.of_apply, value, a, b, c, map_mul]
    ring
  have hg : (1 : Matrix (Fin d) (Fin d) ℂ) i j = triangleWireTensor n a b c := by
    have he : i = j ↔ t i = t j := t.injective.eq_iff.symm
    simp only [Matrix.one_apply, triangleWireTensor, he, Prod.ext_iff, a, b, c]
    split_ifs <;> grind
  rw [hf, hg] at hij
  simpa [d] using hij

/-- Removing the zero node changes every entry by exactly 1/n³.
The original uniform weights are retained, without renormalization. -/
theorem drop_zero [NeZero n] :
    ∃ (w : {x : ZMod (n^3) // x ≠ 0} → ℂ)
      (u v z : {x : ZMod (n^3) // x ≠ 0} → Fin n → ℂ),
      Fintype.card {x : ZMod (n^3) // x ≠ 0} + 1 = n^3 ∧
      ∀ a b c, approxEntry w u v z a b c =
        triangleWireTensor n a b c - ((n^3 : ℕ) : ℂ)⁻¹ := by
  let m := n^3
  let u : ZMod m → Fin n → ℂ := tone ((n : ZMod m)^2)
  let v : ZMod m → Fin n → ℂ := tone n
  let z : ZMod m → Fin n → ℂ := tone 1
  refine ⟨fun _ => (m : ℂ)⁻¹, fun x => u x.val, fun x => v x.val, fun x => z x.val, ?_, ?_⟩
  · rw [Fintype.card_subtype_compl (fun x : ZMod (n^3) => x = 0)]
    simp [ZMod.card, Nat.sub_add_cancel (Nat.one_le_iff_ne_zero.mpr (NeZero.ne (n^3)))]
  · intro a b c
    let f := fun x : ZMod m => (m : ℂ)⁻¹ * ((u x a.1 * starRingEnd ℂ (v x a.2)) *
      (v x b.1 * starRingEnd ℂ (z x b.2)) *
      (z x c.1 * starRingEnd ℂ (u x c.2)))
    have hall : ∑ x, f x = triangleWireTensor n a b c :=
      (cyclic_exact_iff (n := n) (m := m)).mpr (le_refl _) a b c
    have hz : f 0 = (m : ℂ)⁻¹ := by simp [f, u, v, z, tone]
    have h := Finset.sum_erase_add Finset.univ f (Finset.mem_univ 0)
    rw [Finset.sum_subtype _ (p := fun x : ZMod m => x ≠ 0) (by simp), hz, hall] at h
    exact eq_sub_of_add_eq h

#print axioms drop_zero

#print axioms identity_error
#print axioms undersampling
end Unification.HaarTriangle.Samples
