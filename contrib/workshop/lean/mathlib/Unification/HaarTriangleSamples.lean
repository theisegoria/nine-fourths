-- SPDX-License-Identifier: Apache-2.0
import Unification.HaarTriangle
import Mathlib.Analysis.SpecialFunctions.Complex.CircleAddChar

/-! # Exact sample cost of the paired triangle

A sample supplies three vectors. Each vector appears once in a positive position
and once conjugated. Reindexing the six labels turns the target into the identity
on triples. This is a restriction on the summands beyond trilinear rank.
Weights may be complex and no positivity assumption enters the lower bound.
-/
noncomputable section
namespace Unification.HaarTriangle.Samples
open TripodRecord
variable {n : ℕ} {S : Type*} [Fintype S]

abbrev Triple (n : ℕ) := Fin n × Fin n × Fin n

def Exact (w : S → ℂ) (u v z : S → Fin n → ℂ) : Prop :=
  ∀ a b c : Edge n,
    ∑ x, w x * ((u x a.1 * starRingEnd ℂ (v x a.2)) *
      (v x b.1 * starRingEnd ℂ (z x b.2)) *
      (z x c.1 * starRingEnd ℂ (u x c.2))) = triangleWireTensor n a b c

def value (u v z : S → Fin n → ℂ) (x : S) (i : Triple n) :=
  u x i.1 * v x i.2.1 * z x i.2.2

theorem exact_iff (w : S → ℂ) (u v z : S → Fin n → ℂ) :
    Exact w u v z ↔ ∀ i j : Triple n,
      ∑ x, w x * value u v z x i * starRingEnd ℂ (value u v z x j) =
        if i = j then 1 else 0 := by
  constructor
  · intro h
    rintro ⟨i, j, k⟩ ⟨r, s, t⟩
    refine Eq.trans ?_ ((h (i, s) (j, t) (k, r)).trans ?_)
    · apply Finset.sum_congr rfl
      intro x _
      simp only [value, map_mul]
      ring
    · simp only [triangleWireTensor, Prod.mk.injEq]
      split_ifs <;> grind
  · intro h a b c
    refine Eq.trans ?_ ((h (a.1, b.1, c.1) (c.2, a.2, b.2)).trans ?_)
    · apply Finset.sum_congr rfl
      intro x _
      simp only [value, map_mul]
      ring
    · simp only [triangleWireTensor, Prod.mk.injEq]
      split_ifs <;> grind

/-- Any exact paired rule has at least n³ nodes, even with signed or complex weights. -/
theorem sample_lower {w : S → ℂ} {u v z : S → Fin n → ℂ} (h : Exact w u v z) :
    n^3 ≤ Fintype.card S := by
  let A : Matrix (Triple n) S ℂ := Matrix.of fun i x => w x * value u v z x i
  let B : Matrix S (Triple n) ℂ := Matrix.of fun x j => starRingEnd ℂ (value u v z x j)
  have e : A * B = 1 := by
    ext i j
    rw [Matrix.mul_apply, Matrix.one_apply]
    exact (exact_iff w u v z).mp h i j
  have hle := (Matrix.rank_mul_le_left A B).trans (Matrix.rank_le_card_width A)
  rw [e, Matrix.rank_one] at hle
  simpa [Triple, pow_succ, mul_assoc] using hle

variable {m : ℕ} [NeZero m]

/-- The normalized cyclic average detects equality of the two frequency sums. -/
theorem cyclic_delta (r s : ZMod m) :
    ∑ x : ZMod m, (m : ℂ)⁻¹ * ZMod.stdAddChar (r * x) *
      starRingEnd ℂ (ZMod.stdAddChar (s * x)) = if r = s then 1 else 0 := by
  have conj (a : ZMod m) : starRingEnd ℂ (ZMod.stdAddChar a) = ZMod.stdAddChar (-a) := by
    rw [AddChar.map_neg_eq_inv, ZMod.stdAddChar_apply, ← Circle.coe_inv, Circle.coe_inv_eq_conj]
  trans (m : ℂ)⁻¹ * ∑ x : ZMod m, ZMod.stdAddChar ((r - s) * x)
  · rw [Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro x _
    rw [mul_assoc, conj, sub_mul, sub_eq_add_neg, AddChar.map_add_eq_mul]
  · split
    next h =>
      have hm : (m : ℂ) ≠ 0 := by exact_mod_cast (NeZero.ne m)
      simp [h, ZMod.card, hm]
    next h =>
      have hz := AddChar.sum_eq_zero_of_ne_one
        (ZMod.isPrimitive_stdAddChar m (sub_ne_zero.mpr h))
      rw [show (∑ x : ZMod m, ZMod.stdAddChar ((r - s) * x)) = 0 from hz, mul_zero]

def tone (d : ZMod m) (x : ZMod m) (i : Fin n) := ZMod.stdAddChar (d * (i.val : ZMod m) * x)

def code (m : ℕ) (i : Triple n) : ZMod m :=
  (n : ZMod m)^2 * i.1.val + n * i.2.1.val + i.2.2.val

theorem tone_value (x : ZMod m) (i : Triple n) :
    value (tone ((n : ZMod m)^2)) (tone n) (tone 1) x i =
      ZMod.stdAddChar (code m i * x) := by
  simp only [value, tone, code, one_mul, add_mul, AddChar.map_add_eq_mul]

omit [NeZero m] in
theorem code_inj (hm : n^3 ≤ m) : Function.Injective (code (n := n) m) := by
  let e : Triple n ≃ Fin (n*n*n) :=
    (Equiv.prodAssoc (Fin n) (Fin n) (Fin n)).symm.trans
      ((Equiv.prodCongr finProdFinEquiv (Equiv.refl _)).trans finProdFinEquiv)
  have he (i : Triple n) : (code m i).val = (e i).val := by
    have he' : code m i = ((e i).val : ZMod m) := by
      change _ = ((i.2.2.val + n * (i.2.1.val + n * i.1.val) : ℕ) : ZMod m)
      unfold code
      push_cast
      ring
    rw [he', ZMod.val_natCast_of_lt ((e i).isLt.trans_le (by simpa [pow_succ] using hm))]
  intro i j h
  apply e.injective
  apply Fin.ext
  rw [← he, ← he, h]

/-- The cyclic grid is exact at every size m ≥ n³ and at no smaller positive size. -/
theorem cyclic_exact_iff :
    Exact (fun _ : ZMod m => (m : ℂ)⁻¹) (tone (n := n) ((n : ZMod m)^2))
      (tone n) (tone 1) ↔ n^3 ≤ m := by
  constructor
  · intro h
    simpa only [ZMod.card] using sample_lower h
  · intro hm
    rw [exact_iff]
    intro i j
    simp only [tone_value, cyclic_delta, (code_inj hm).eq_iff]

#print axioms exact_iff
#print axioms sample_lower
#print axioms cyclic_delta
#print axioms tone_value
#print axioms code_inj
#print axioms cyclic_exact_iff
end Unification.HaarTriangle.Samples
