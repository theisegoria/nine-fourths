-- SPDX-License-Identifier: Apache-2.0
import DimensionalUnification.Hangs.ThreeSlots

/-! # Which updates can a ThreeSlots relabelling preserve?

For finite abelian state groups of equal size, a common additive schedule
admits an equivariant bijection exactly when its two kernels agree.
We compare two examples on the cell and phase sizes of ThreeSlots.witness.
This adds a question about the action, without requiring any dynamics in the
original statement. In the pairwise case each restriction gets its own map.
-/
noncomputable section
namespace DimensionalUnification.SlotUpdates
open DimensionalUnification ThreeSlots S6b

variable {A B D : Type} [AddCommGroup A] [AddCommGroup B] [AddCommGroup D]

/-- The same labelling must work at every base point and for every requested update. -/
def Compatible (f : D →+ A) (g : D →+ B) :=
  ∃ e : A ≃ B, ∀ x d, e (x + f d) = e x + g d

/-- A choice of one base point per orbit. -/
def orbitChart (H : AddSubgroup A) : (A ⧸ H) × H ≃ A where
  toFun p := p.1.out + p.2.val
  invFun x := (QuotientAddGroup.mk x, ⟨x - (QuotientAddGroup.mk x : A ⧸ H).out,
    QuotientAddGroup.eq_iff_sub_mem.mp (Quotient.out_eq' (QuotientAddGroup.mk x : A ⧸ H)).symm⟩)
  left_inv := by
    rintro ⟨q, u⟩
    have h : (QuotientAddGroup.mk (q.out + u.val) : A ⧸ H) = q :=
      (QuotientAddGroup.mk_add_of_mem _ u.property).trans (Quotient.out_eq' q)
    refine Prod.ext h (Subtype.ext ?_)
    change q.out + u.val - (QuotientAddGroup.mk (q.out + u.val) : A ⧸ H).out = u.val
    rw [h, add_sub_cancel_left]
  right_inv x := by
    change (QuotientAddGroup.mk x : A ⧸ H).out + (x - (QuotientAddGroup.mk x : A ⧸ H).out) = x
    abel

theorem chart_add (H : AddSubgroup A) (q : A ⧸ H) (u v : H) :
    orbitChart H (q, u + v) = orbitChart H (q, u) + v.val :=
  (add_assoc q.out u.val v.val).symm

/-- For equal finite populations, the full relation subgroup is the complete invariant. -/
theorem compatible_iff [Fintype A] [Fintype B] (hc : Fintype.card A = Fintype.card B)
    (f : D →+ A) (g : D →+ B) : Compatible f g ↔ f.ker = g.ker := by
  classical
  constructor
  · rintro ⟨e,h⟩
    ext d
    have he := h 0 d
    simp only [zero_add] at he
    change f d = 0 ↔ g d = 0
    rw [← e.injective.eq_iff, he, add_eq_left]
  · intro hk
    let j : f.range ≃+ g.range := (QuotientAddGroup.quotientKerEquivRange f).symm.trans
      ((QuotientAddGroup.quotientAddEquivOfEq hk).trans (QuotientAddGroup.quotientKerEquivRange g))
    have hj (d : D) : j (f.rangeRestrict d) = g.rangeRestrict d := by
      change j ((QuotientAddGroup.quotientKerEquivRange f) (QuotientAddGroup.mk d)) = _
      simp only [j, AddEquiv.trans_apply, AddEquiv.symm_apply_apply,
        QuotientAddGroup.quotientAddEquivOfEq_mk]
      rfl
    have hq : Fintype.card (A ⧸ f.range) = Fintype.card (B ⧸ g.range) := by
      have hh := (Fintype.card_congr (orbitChart f.range)).trans
        (hc.trans (Fintype.card_congr (orbitChart g.range)).symm)
      rw [Fintype.card_prod, Fintype.card_prod, Fintype.card_congr j.toEquiv] at hh
      exact Nat.eq_of_mul_eq_mul_right Fintype.card_pos hh
    let b := Fintype.equivOfCardEq hq
    let e := (orbitChart f.range).symm.trans
      ((Equiv.prodCongr b j.toEquiv).trans (orbitChart g.range))
    refine ⟨e, fun x d => ?_⟩
    obtain ⟨⟨q,u⟩, rfl⟩ := (orbitChart f.range).surjective x
    rw [show orbitChart f.range (q,u) + f d = orbitChart f.range (q,u + f.rangeRestrict d)
      from (chart_add f.range q u (f.rangeRestrict d)).symm]
    simp only [e, Equiv.trans_apply, Equiv.symm_apply_apply, Equiv.prodCongr_apply]
    change orbitChart g.range (b q, j (u + f.rangeRestrict d)) =
      orbitChart g.range (b q, j u) + g d
    rw [map_add, hj]
    exact chart_add g.range (b q) (j u) (g.rangeRestrict d)

/-- Scale an update by k when passing from modulus m to k*m. -/
def stride (k m : ℕ) : ZMod m →+ ZMod (k*m) :=
  ZMod.lift m ⟨{ toFun := fun z => (k : ZMod (k*m)) * (z : ZMod (k*m))
                 map_zero' := by simp
                 map_add' := by intros; simp [mul_add] },
    by
      change (k : ZMod (k*m)) * ((m : ℤ) : ZMod (k*m)) = 0
      rw [Int.cast_natCast, ← Nat.cast_mul, ZMod.natCast_self]⟩

theorem stride_injective {k m : ℕ} [NeZero k] : Function.Injective (stride k m) := by
  unfold stride
  rw [ZMod.lift_injective]
  intro z hz
  change (k : ZMod (k*m)) * (z : ZMod (k*m)) = 0 at hz
  rw [← Int.cast_natCast, ← Int.cast_mul, ZMod.intCast_zmod_eq_zero_iff_dvd,
    Nat.cast_mul, mul_dvd_mul_iff_left (by exact_mod_cast NeZero.ne k : (k : ℤ) ≠ 0)] at hz
  exact (ZMod.intCast_zmod_eq_zero_iff_dvd z m).mpr hz

/-- The historical witness uses (s, s^4, s^4) and three phase extents s^3. -/
abbrev Cells (s : ℕ) := ZMod s × ZMod (s^4) × ZMod (s^4)
abbrev Phases (s : ℕ) := Phase (fun _ : Fin 3 => s^3)
abbrev Updates (s : ℕ) := ZMod s × ZMod (s^3) × ZMod (s^3)

def readCells (r : Fin 3 → ℕ) :
    ((i : Fin 3) → ZMod (r i)) ≃+ ZMod (r 0) × ZMod (r 1) × ZMod (r 2) where
  toEquiv := (Fin.consEquiv (fun i : Fin 3 => ZMod (r i))).symm.trans
    (Equiv.prodCongr (Equiv.refl _) (piFinTwoEquiv (fun i => ZMod (r i.succ))))
  map_add' _ _ := rfl

theorem actual_cells {s : ℕ} (J : Registration Bool (Fin 3) (s^4))
    (h : J.res = ![s, s^4, s^4]) :
    Nonempty (((i : Fin 3) → ZMod (J.res i)) ≃+ Cells s) := by
  rw [h]
  exact ⟨readCells ![s, s^4, s^4]⟩

variable {s : ℕ} [NeZero s]

def scale {k m n : ℕ} (h : n = k*m) : ZMod m →+ ZMod n := by
  subst n
  exact stride k m

theorem scale_injective {k m n : ℕ} [NeZero k] (h : n = k*m) :
    Function.Injective (scale h) := by
  subst n
  exact stride_injective

def wide (s : ℕ) : ZMod (s^3) →+ ZMod (s^4) :=
  scale (k := s) (by ring)
def short (s : ℕ) : ZMod s →+ ZMod (s^3) :=
  scale (k := s^2) (by ring)

theorem wide_inj : Function.Injective (wide s) := scale_injective _
theorem short_inj : Function.Injective (short s) := scale_injective _

def source (s : ℕ) : Updates s →+ Cells s where
  toFun d := (d.1, wide s d.2.1, wide s d.2.2)
  map_zero' := by simp
  map_add' := by intros; simp

def target (s : ℕ) : Updates s →+ Phases s where
  toFun d := ![short s d.1, d.2.1, d.2.2]
  map_zero' := by funext i; fin_cases i <;> simp
  map_add' := by intros; funext i; fin_cases i <;> simp

/-- Replace one direction by a diagonal step in the other two. -/
def tilted (s : ℕ) : Updates s →+ Phases s where
  toFun d := ![0, d.2.1 + short s d.1, d.2.2 + short s d.1]
  map_zero' := by funext i; fin_cases i <;> simp
  map_add' := by intros; funext i; fin_cases i <;> simp <;> abel

theorem source_inj : Function.Injective (source s) := by
  rintro ⟨a,b,c⟩ ⟨x,y,z⟩ h
  change (a,wide s b,wide s c) = (x,wide s y,wide s z) at h
  simp only [Prod.mk.injEq] at h
  exact Prod.ext h.1 (Prod.ext (wide_inj h.2.1) (wide_inj h.2.2))

theorem target_inj : Function.Injective (target s) := by
  intro d e h
  exact Prod.ext (short_inj (congrFun h 0)) (Prod.ext (congrFun h 1) (congrFun h 2))

theorem populations (s : ℕ) [NeZero s] : Fintype.card (Cells s) = Fintype.card (Phases s) := by
  simp [Cells, Phases, Phase, Fintype.card_pi, ZMod.card]
  ring

/-- All three coarsened updates can be respected at once. -/
theorem positive (s : ℕ) [NeZero s] : Compatible (source s) (target s) := by
  apply (compatible_iff (populations s) _ _).mpr
  exact ((AddMonoidHom.ker_eq_bot_iff _).mpr source_inj).trans
    ((AddMonoidHom.ker_eq_bot_iff _).mpr target_inj).symm

/-- Any schedule omitting one generator is compatible, even with the diagonal replacement. -/
theorem every_pair (p : D →+ Updates s)
    (hp : ∀ d, (p d).1 = 0 ∨ (p d).2.1 = 0 ∨ (p d).2.2 = 0) :
    Compatible ((source s).comp p) ((tilted s).comp p) := by
  apply (compatible_iff (populations s) _ _).mpr
  ext d
  change source s (p d) = 0 ↔ tilted s (p d) = 0
  constructor
  · intro h
    rw [source_inj (h.trans (map_zero (source s)).symm), map_zero]
  · intro h
    have h₁ : (p d).2.1 + short s (p d).1 = 0 := congrFun h 1
    have h₂ : (p d).2.2 + short s (p d).1 = 0 := congrFun h 2
    have ha : (p d).1 = 0 := by
      rcases hp d with ha | hb | hc
      · exact ha
      · rw [hb, zero_add] at h₁
        exact short_inj (h₁.trans (map_zero _).symm)
      · rw [hc, zero_add] at h₂
        exact short_inj (h₂.trans (map_zero _).symm)
    rw [ha, map_zero, add_zero] at h₁ h₂
    rw [show p d = 0 from Prod.ext ha (Prod.ext h₁ h₂), map_zero]

/-- All pair tests pass but the joint relation (1, -s^2, -s^2) fails. -/
theorem joint_fails (hs : 2 ≤ s) : ¬ Compatible (source s) (tilted s) := by
  intro h
  let d : Updates s := (1, -short s 1, -short s 1)
  have hz : d ∈ (tilted s).ker := by
    change tilted s d = 0
    funext i
    fin_cases i <;> simp [d, tilted]
  rw [← (compatible_iff (populations s) _ _).mp h] at hz
  have he : d = 0 := source_inj ((show source s d = 0 from hz).trans (map_zero _).symm)
  have h1 : (1 : ZMod s) = 0 := congrArg Prod.fst he
  exact (by omega : s ≠ 1) ((ZMod.one_eq_zero_iff).mp h1)

#print axioms Registration.card_eq_three
#print axioms nine_fourths_of_registration
#print axioms ThreeSlots.witness
#print axioms chart_add
#print axioms compatible_iff
#print axioms stride_injective
#print axioms scale_injective
#print axioms wide_inj
#print axioms short_inj
#print axioms source_inj
#print axioms target_inj
#print axioms populations
#print axioms actual_cells
#print axioms positive
#print axioms every_pair
#print axioms joint_fails
end DimensionalUnification.SlotUpdates
