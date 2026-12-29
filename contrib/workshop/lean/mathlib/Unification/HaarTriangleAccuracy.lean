-- SPDX-License-Identifier: Apache-2.0
import Unification.HaarTriangleSamples
import Mathlib.LinearAlgebra.Matrix.Gershgorin

/-! # Stability of the paired sample count

With m < n³ nodes the worst entrywise error is at least 1/(m+1).
When m = n³ - 1 this is attained by removing the zero node of the cyclic
grid and keeping the original weights. Requiring every wire entry to stay
exact changes the bound to 1/m, attained here after renormalization.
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

/-- Index an (m+1)-square test matrix by any m+1 distinct triples.
Its entries are actual sampled coefficients, with wire entries on the diagonal. -/
theorem test_matrix (w : S → ℂ) (u v z : S → Fin n → ℂ)
    (h : Fintype.card S < n^3) :
    let d := Fintype.card S + 1
    ∃ M : Matrix (Fin d) (Fin d) ℂ, M.rank < d ∧
      ∀ i j, ∃ a b c, M i j = approxEntry w u v z a b c ∧
        triangleWireTensor n a b c = (1 : Matrix (Fin d) (Fin d) ℂ) i j := by
  let d := Fintype.card S + 1
  have hc : Fintype.card (Fin d) ≤ Fintype.card (Triple n) := by
    simpa [Triple, pow_succ, mul_assoc, d] using Nat.succ_le_of_lt h
  let t := (Function.Embedding.nonempty_of_card_le hc).some
  let A : Matrix (Fin d) S ℂ := Matrix.of fun i x => w x * value u v z x (t i)
  let B : Matrix S (Fin d) ℂ := Matrix.of fun x j => starRingEnd ℂ (value u v z x (t j))
  have hr : (A * B).rank < d :=
    Nat.lt_succ_of_le ((Matrix.rank_mul_le_left A B).trans (Matrix.rank_le_card_width A))
  let a := fun i j => ((t i).1, (t j).2.1)
  let b := fun i j => ((t i).2.1, (t j).2.2)
  let c := fun i j => ((t i).2.2, (t j).1)
  have hf (i j) : (A * B) i j = approxEntry w u v z (a i j) (b i j) (c i j) := by
    rw [Matrix.mul_apply, approxEntry]
    apply Finset.sum_congr rfl
    intro x _
    simp only [A, B, Matrix.of_apply, value, a, b, c, map_mul]
    ring
  have hg (i j) : triangleWireTensor n (a i j) (b i j) (c i j) = if i = j then 1 else 0 := by
    have he : i = j ↔ t i = t j := t.injective.eq_iff.symm
    simp only [triangleWireTensor, he, Prod.ext_iff, a, b, c]
    split_ifs <;> grind
  refine ⟨A * B, hr, fun i j => ⟨a i j, b i j, c i j, hf i j, ?_⟩⟩
  rw [hg, Matrix.one_apply]

/-- Apply the rank obstruction on just m+1 distinct triples. -/
theorem undersampling (w : S → ℂ) (u v z : S → Fin n → ℂ)
    (h : Fintype.card S < n^3) :
    ∃ a b c, (1 : ℝ) ≤ (Fintype.card S + 1 : ℝ) *
      ‖approxEntry w u v z a b c - triangleWireTensor n a b c‖ := by
  obtain ⟨M, hr, entry⟩ := test_matrix w u v z h
  obtain ⟨i, j, hij⟩ := identity_error M hr
  obtain ⟨a, b, c, hf, hg⟩ := entry i j
  refine ⟨a, b, c, ?_⟩
  rw [← hf, hg]
  simpa using hij

/-- Removing the zero node changes every entry by exactly 1/n³.
The original uniform weights are retained, without renormalization. -/
theorem drop_zero_weights [NeZero n] :
    ∃ (w : {x : ZMod (n^3) // x ≠ 0} → ℂ)
      (u v z : {x : ZMod (n^3) // x ≠ 0} → Fin n → ℂ),
      (∀ x, w x = ((n^3 : ℕ) : ℂ)⁻¹) ∧
      Fintype.card {x : ZMod (n^3) // x ≠ 0} + 1 = n^3 ∧
      ∀ a b c, approxEntry w u v z a b c =
        triangleWireTensor n a b c - ((n^3 : ℕ) : ℂ)⁻¹ := by
  let m := n^3
  let u : ZMod m → Fin n → ℂ := tone ((n : ZMod m)^2)
  let v : ZMod m → Fin n → ℂ := tone n
  let z : ZMod m → Fin n → ℂ := tone 1
  refine ⟨fun _ => (m : ℂ)⁻¹, fun x => u x.val, fun x => v x.val, fun x => z x.val, fun _ => rfl, ?_, ?_⟩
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

/-- With the diagonal fixed, a singular (m+1)-square matrix has an
off-diagonal entry of modulus at least 1/m. -/
theorem normalized_matrix {m : ℕ} (hm : 0 < m)
    (M : Matrix (Fin (m+1)) (Fin (m+1)) ℂ) (hr : M.rank < m+1)
    (hd : ∀ i, M i i = 1) :
    ∃ i j, i ≠ j ∧ (1 : ℝ) ≤ m * ‖M i j‖ := by
  by_contra! h
  have hn : M.det ≠ 0 := by
    apply det_ne_zero_of_sum_row_lt_diag
    intro i
    rw [hd, norm_one]
    have hm' : (0 : ℝ) < m := by exact_mod_cast hm
    apply lt_of_mul_lt_mul_left _ hm'.le
    rw [Finset.mul_sum, mul_one]
    have hc : (Finset.univ.erase i).card = m := by
      simp [Finset.card_erase_of_mem]
    have hp : (Finset.univ.erase i).Nonempty := Finset.card_pos.mp (hc.symm ▸ hm)
    have hh := Finset.sum_lt_sum_of_nonempty hp
      (fun j hj => h i j (Finset.mem_erase.mp hj).1.symm)
    simpa [hc] using hh
  exact hr.not_ge (by rw [Matrix.rank_of_det_ne_zero hn, Fintype.card_fin])

/-- Requiring every wire entry to be exactly one forces a larger error off wire.
For instance this holds for normalized weights and unit-modulus tones. -/
theorem wire_preserving_lower (w : S → ℂ) (u v z : S → Fin n → ℂ)
    (hm : 0 < Fintype.card S) (h : Fintype.card S < n^3)
    (hd : ∀ a b c, triangleWireTensor n a b c = 1 → approxEntry w u v z a b c = 1) :
    ∃ a b c, triangleWireTensor n a b c = 0 ∧
      (1 : ℝ) ≤ Fintype.card S * ‖approxEntry w u v z a b c‖ := by
  obtain ⟨M, hr, entry⟩ := test_matrix w u v z h
  have hol (i) : M i i = 1 := by
    obtain ⟨a, b, c, hf, hg⟩ := entry i i
    exact hf.trans (hd _ _ _ (by simpa using hg))
  obtain ⟨i, j, hne, hij⟩ := normalized_matrix hm M hr hol
  obtain ⟨a, b, c, hf, hg⟩ := entry i j
  exact ⟨a, b, c, by simpa [Matrix.one_apply, hne] using hg, by rw [← hf]; exact hij⟩

theorem drop_zero [NeZero n] :
    ∃ (w : {x : ZMod (n^3) // x ≠ 0} → ℂ)
      (u v z : {x : ZMod (n^3) // x ≠ 0} → Fin n → ℂ),
      Fintype.card {x : ZMod (n^3) // x ≠ 0} + 1 = n^3 ∧
      ∀ a b c, approxEntry w u v z a b c =
        triangleWireTensor n a b c - ((n^3 : ℕ) : ℂ)⁻¹ := by
  obtain ⟨w, u, v, z, _, hc, h⟩ := drop_zero_weights (n := n)
  exact ⟨w, u, v, z, hc, h⟩

/-- With the same nodes and renormalized equal weights, the wire is exact
and every off-wire entry equals -1/(n³-1). -/
theorem drop_zero_normalized [NeZero n] (hn : 1 < n^3) :
    ∃ (u v z : {x : ZMod (n^3) // x ≠ 0} → Fin n → ℂ),
      let w := fun _ : {x : ZMod (n^3) // x ≠ 0} => (((n^3 - 1 : ℕ) : ℂ))⁻¹
      (∑ x, w x) = 1 ∧ ∀ a b c, approxEntry w u v z a b c =
        if triangleWireTensor n a b c = 1 then 1 else -(((n^3 - 1 : ℕ) : ℂ))⁻¹ := by
  obtain ⟨w, u, v, z, hw, hcard, h⟩ := drop_zero_weights (n := n)
  let m := n^3 - 1
  have hmn : m + 1 = n^3 := by omega
  have hp : (m : ℂ) ≠ 0 := by exact_mod_cast (by omega : m ≠ 0)
  have hp' : ((n^3 : ℕ) : ℂ) ≠ 0 := by exact_mod_cast (by omega : n^3 ≠ 0)
  refine ⟨u, v, z, ?_, ?_⟩
  · have hc : Fintype.card {x : ZMod (n^3) // x ≠ 0} = m := by omega
    simp only [Finset.sum_const, Finset.card_univ, hc, nsmul_eq_mul]
    exact mul_inv_cancel₀ hp
  · intro a b c
    let r : ℂ := ((n^3 : ℕ) : ℂ) / m
    have hscale : approxEntry (fun _ => (m : ℂ)⁻¹) u v z a b c =
        r * approxEntry w u v z a b c := by
      unfold approxEntry
      rw [Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro x _
      rw [← mul_assoc r, hw]
      have hr : r * ((n^3 : ℕ) : ℂ)⁻¹ = (m : ℂ)⁻¹ := by
        unfold r
        field_simp
      rw [hr]
    change approxEntry (fun _ => (m : ℂ)⁻¹) u v z a b c =
      if triangleWireTensor n a b c = 1 then 1 else -(m : ℂ)⁻¹
    rw [hscale, h]
    have hcast : ((n^3 : ℕ) : ℂ) = (m : ℂ) + 1 := by exact_mod_cast hmn.symm
    unfold r triangleWireTensor
    split <;> simp only [ite_true, zero_ne_one, ite_false, zero_sub] <;>
      field_simp
    linear_combination hcast

#print axioms test_matrix
#print axioms normalized_matrix
#print axioms wire_preserving_lower
#print axioms drop_zero_normalized
#print axioms drop_zero_weights
#print axioms drop_zero

#print axioms identity_error
#print axioms undersampling
end Unification.HaarTriangle.Samples
