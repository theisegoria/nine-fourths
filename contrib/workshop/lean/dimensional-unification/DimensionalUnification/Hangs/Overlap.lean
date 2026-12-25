-- SPDX-License-Identifier: Apache-2.0
import DimensionalUnification.Hangs.WholeJoin

/-! # Overlapping records after any label

For a common number of windows, repetition and overlap each count only once.
We use the existing flow, edge convention and every_reading theorem.
No assumption of independence for repeated modes or observations over time.
-/
noncomputable section
namespace DimensionalUnification.WholeJoin.Overlap
open DimensionalUnification.Whole Function

variable {d e N : ℕ} [NeZero N]
variable (p : Fin d → Nat.Primes) (q : Fin e → Nat.Primes)

def modes : Finset Nat.Primes := Finset.univ.image p ∪ Finset.univ.image q

theorem left_mem (i : Fin d) : p i ∈ modes p q :=
  Finset.mem_union_left _ (Finset.mem_image_of_mem p (Finset.mem_univ i))
theorem right_mem (j : Fin e) : q j ∈ modes p q :=
  Finset.mem_union_right _ (Finset.mem_image_of_mem q (Finset.mem_univ j))

def word (U : Finset Nat.Primes) (t : ℝ) : U → ZMod N :=
  fun i => windowOf N (flow t i.val)

/-- Every assignment to the distinct modes occurs after any starting label. -/
theorem onto (U : Finset Nat.Primes) (s : ℝ) :
    ∀ a : U → ZMod N, ∃ t > s, word U t = a := by
  intro a
  let r := (Fintype.equivFin U).symm
  obtain ⟨t, ht, h⟩ := every_reading (p := fun i => (r i).val)
    (Subtype.val_injective.comp r.injective) (a ∘ r) s
  refine ⟨t, ht, funext fun u => ?_⟩
  obtain ⟨i, rfl⟩ := r.surjective u
  exact congrFun h i

/-- A total rule along the whole exists precisely when no new mode is needed. -/
theorem translates_iff (hN : 2 ≤ N) (s : ℝ) :
    (∃ rule : (Fin d → ZMod N) → (Fin e → ZMod N),
      ∀ t > s, rule (sees N p t) = sees N q t) ↔
      Set.range q ⊆ Set.range p := by
  constructor
  · rintro ⟨rule, h⟩ _ ⟨j, rfl⟩
    by_contra hj
    have hne : ∀ i, p i ≠ q j := fun i h' => hj ⟨i, h'⟩
    obtain ⟨t, ht, h₀⟩ := onto (N := N) (modes p q) s 0
    obtain ⟨u, hu, h₁⟩ := onto (N := N) (modes p q) s (fun i => if i.val = q j then 1 else 0)
    have ep : sees N p t = sees N p u := by
      funext i
      let k : modes p q := ⟨p i, left_mem p q i⟩
      exact (congrFun h₀ k).trans ((ite_eq_right (hne i)).symm.trans (congrFun h₁ k).symm)
    have eq := congrFun ((h t ht).symm.trans ((congrArg rule ep).trans (h u hu))) j
    let k : modes p q := ⟨q j, right_mem p q j⟩
    have h01 : (0 : ZMod N) = 1 := (congrFun h₀ k).symm.trans
      (eq.trans ((congrFun h₁ k).trans (ite_eq_left rfl)))
    exact (by omega : N ≠ 1) (ZMod.one_eq_zero_iff.mp h01.symm)
  · intro h
    choose r hr using (fun j => show ∃ i, p i = q j from h ⟨j, rfl⟩)
    exact ⟨fun a j => a (r j), fun _ _ => funext fun j => by simp [sees, hr]⟩

/-- A finite state space with two deterministic decoders can reproduce every joint reading. -/
def Covers (N : ℕ) [NeZero N] (s : ℝ) (S : Type*) :=
  ∃ (f : S → Fin d → ZMod N) (g : S → Fin e → ZMod N), ∀ t > s, ∃ x,
    f x = sees N p t ∧ g x = sees N q t

/-- Necessary and sufficient for a fixed finite carrier. Extra states may go unused. -/
theorem covers_iff (s : ℝ) (S : Type*) [Fintype S] :
    Covers p q N s S ↔ N ^ (modes p q).card ≤ Fintype.card S := by
  classical
  let U := modes p q
  let left (a : U → ZMod N) (i : Fin d) := a ⟨p i, left_mem p q i⟩
  let right (a : U → ZMod N) (j : Fin e) := a ⟨q j, right_mem p q j⟩
  have card : Fintype.card (U → ZMod N) = N ^ (modes p q).card := by
    rw [Fintype.card_fun, ZMod.card, Fintype.card_coe]
  rw [← card]
  constructor
  · rintro ⟨f, g, h⟩
    have exists_state (a : U → ZMod N) : ∃ s, f s = left a ∧ g s = right a := by
      obtain ⟨t, ht, rfl⟩ := onto U s a
      exact h t ht
    choose enc he using exists_state
    apply Fintype.card_le_of_injective enc
    intro a b hab
    funext i
    rcases i with ⟨x, hx⟩
    have hi : x ∈ modes p q := hx
    simp only [modes, Finset.mem_union, Finset.mem_image, Finset.mem_univ, true_and] at hi
    rcases hi with ⟨j, rfl⟩ | ⟨j, rfl⟩
    · exact congrFun ((he a).1.symm.trans ((congrArg f hab).trans (he b).1)) j
    · exact congrFun ((he a).2.symm.trans ((congrArg g hab).trans (he b).2)) j
  · intro h
    let enc := (Function.Embedding.nonempty_of_card_le h).some
    let dec := Function.invFun enc
    refine ⟨left ∘ dec, right ∘ dec, fun t _ => ⟨enc (word U t), ?_, ?_⟩⟩ <;>
      simp only [comp_apply, dec, Function.leftInverse_invFun enc.injective _] <;> rfl

#print axioms every_reading
#print axioms left_mem
#print axioms right_mem
#print axioms onto
#print axioms translates_iff
#print axioms covers_iff
end DimensionalUnification.WholeJoin.Overlap
