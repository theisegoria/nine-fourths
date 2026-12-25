-- SPDX-License-Identifier: Apache-2.0
import Unification.TripodRecord
import Mathlib.Analysis.Complex.Circle
import Mathlib.MeasureTheory.Integral.Bochner.ContinuousLinearMap

/-!
# When triangle observations force paired phases

Start with three arbitrary arrays of circle-valued observations on one
probability space. The edge labels (i,j), (j,k), (k,i) are given. There is
no independence assumption, and no restriction to characters.

* It suffices to test the matched means touching one fixed label. If those
  means are one, all edges are quotients of vertex phases a.e. (`recover`).
  The factors are unique up to a common phase at each point (`unique`).
* The n³ − (n−1)³ matched tests are optimal among fixed sets of matched
  triples that force all matched means to be one. The lower bound already
  follows from sign arrays on one point (`minimum`, `frame_sufficient`).
* Exact equality to `triangleWireTensor` also needs the n³ joint phases
  to be orthogonal (`triangle_iff`). Each has unit norm. The proof needs
  measurability only for B and C, which determine the factors. Measurability
  here refers to the complex values. Division on the circle multiplies by
  the conjugate.

This is a converse for the given indexing. It does not derive the choice
of three edges or equal label sizes from the evolution. The minimum counts
tests of matched means, with no claim about testing all off-wire entries.
-/

namespace Unification.TrianglePhases
open MeasureTheory Filter TripodRecord
noncomputable section

variable {n : ℕ} {X : Type*} [MeasurableSpace X] {μ : Measure X} [IsProbabilityMeasure μ]

abbrev Edge (n : ℕ) := Fin n × Fin n
abbrev Triple (n : ℕ) := Fin n × Fin n × Fin n

/-- Saturation forces a phase to be constant almost everywhere. -/
theorem saturated (f : X → Circle) (h : ∫ x, (f x : ℂ) ∂μ = 1) :
    ∀ᵐ x ∂μ, f x = 1 := by
  have hi : Integrable (fun x => (f x : ℂ)) μ :=
    Integrable.of_integral_ne_zero (h.trans_ne one_ne_zero)
  have hr : (fun x => RCLike.re (f x : ℂ)) =ᵐ[μ] fun _ => (1 : ℝ) := by
    have hle : (fun x => RCLike.re (f x : ℂ)) ≤ᵐ[μ] fun _ => (1 : ℝ) :=
      .of_forall fun x => (Complex.re_le_norm _).trans_eq (Circle.norm_coe _)
    apply (integral_eq_iff_of_ae_le hi.re (integrable_const _) hle).mp
    rw [integral_re hi, h]
    simp
  filter_upwards [hr] with x hx
  change (f x : ℂ).re = 1 at hx
  have hn := Circle.normSq_coe (f x)
  rw [Complex.normSq_apply, hx] at hn
  apply Circle.coe_eq_one.mp
  apply Complex.ext
  · exact hx
  · change (f x : ℂ).im = 0
    nlinarith [sq_nonneg (f x : ℂ).im]

variable (A B C : Edge n → X → Circle)

/-- Haar averages and finite weighted averages are both instances. -/
def entry (μ : Measure X) (a b c : Edge n) : ℂ :=
  ∫ x, ((A a x * B b x * C c x : Circle) : ℂ) ∂μ

/-- Three anchored faces of the cube of matched triples. -/
def faces (μ : Measure X) (o : Fin n) : Prop :=
  ∀ i j k, i = o ∨ j = o ∨ k = o → entry A B C μ (i,j) (j,k) (k,i) = 1

/-- Pointwise quotients of one family at each vertex. -/
def factors (u v w : Fin n → X → Circle) (x : X) : Prop :=
  (∀ i j, A (i,j) x = u i x / v j x) ∧ (∀ j k, B (j,k) x = v j x / w k x) ∧
    ∀ k i, C (k,i) x = w k x / u i x

/-- Use one anchor to reconstruct all three families. -/
theorem recover (o : Fin n) (h : faces A B C μ o) :
    ∃ u v w, (∀ᵐ x ∂μ, factors A B C u v w x) ∧
      (∀ i, u i = fun x => (C (o,i) x)⁻¹) ∧ (∀ j, v j = B (j,o)) ∧
      ∀ k, w k = fun x => C (k,o) x * u o x := by
  let u := fun i x => (C (o,i) x)⁻¹
  let v := fun j => B (j,o)
  let w := fun k x => C (k,o) x * u o x
  refine ⟨u, v, w, ?_, fun _ => rfl, fun _ => rfl, fun _ => rfl⟩
  have he : ∀ᵐ x ∂μ, ∀ i j k, i = o ∨ j = o ∨ k = o →
      A (i,j) x * B (j,k) x * C (k,i) x = 1 := by
    simp only [ae_all_iff]
    intro i j k hm
    exact saturated (fun x => A (i,j) x * B (j,k) x * C (k,i) x) (h i j k hm)
  filter_upwards [he] with x hx
  have ha (i j) : A (i,j) x = u i x / v j x := by
    rw [eq_div_iff_mul_eq']
    exact eq_inv_of_mul_eq_one_left (hx i j o (Or.inr (Or.inr rfl)))
  have hb (j k) : B (j,k) x = v j x / w k x := by
    have e := hx o j k (Or.inl rfl)
    rw [ha, div_mul_eq_mul_div, div_mul_eq_mul_div, div_eq_one] at e
    rw [eq_div_iff_mul_eq', show w k x = C (k,o) x * u o x from rfl, ← mul_assoc,
      mul_comm _ (u o x), ← mul_assoc]
    exact e
  refine ⟨ha, hb, fun k i => ?_⟩
  have e := hx i o k (Or.inr (Or.inl rfl))
  rw [ha, hb, div_mul_div_cancel, div_mul_eq_mul_div, div_eq_one] at e
  rw [eq_div_iff_mul_eq', mul_comm]
  exact e

variable {A B C} {u v w : Fin n → X → Circle}

/-- The joint phase indexed by the three independent labels. -/
def joint (u v w : Fin n → X → Circle) (p : Triple n) (x : X) : Circle :=
  u p.1 x * v p.2.1 x * w p.2.2 x

/-- Edge phases are measured via their complex values. -/
def observable (A : Edge n → X → Circle) : Prop :=
  ∀ a, Measurable fun x => (A a x : ℂ)

def measured (u : Fin n → X → Circle) : Prop :=
  ∀ i, Measurable fun x => (u i x : ℂ)

/-- Orthogonality is tested on the products, allowing shared coordinates. -/
def orthogonal (μ : Measure X) (u v w : Fin n → X → Circle) : Prop :=
  ∀ p q, (∫ x, ((joint u v w p x / joint u v w q x : Circle) : ℂ) ∂μ) =
    if p = q then 1 else 0

omit [IsProbabilityMeasure μ] in
/-- Each edge entry is a Gram coefficient once the factors are recovered. -/
theorem entry_eq (h : ∀ᵐ x ∂μ, factors A B C u v w x) (a b c : Edge n) :
    entry A B C μ a b c =
      ∫ x, ((joint u v w (a.1,b.1,c.1) x / joint u v w (c.2,a.2,b.2) x : Circle) : ℂ) ∂μ := by
  apply integral_congr_ae
  filter_upwards [h] with x hx
  obtain ⟨ha, hb, hc⟩ := hx
  rcases a with ⟨i,s⟩
  rcases b with ⟨j,t⟩
  rcases c with ⟨k,r⟩
  simp only [joint, ha, hb, hc, div_mul_div_comm]
  rw [mul_assoc (u r x), mul_comm (u r x)]

/-- Already the three anchored faces force all matched entries. -/
theorem all_matched (o : Fin n) (h : faces A B C μ o) (i j k : Fin n) :
    entry A B C μ (i,j) (j,k) (k,i) = 1 := by
  obtain ⟨u, v, w, hf, _⟩ := recover A B C o h
  rw [entry_eq hf]
  simp

/-- Exact tensor equality is equivalent to a paired form with orthogonal
joint phases, even if none of the original edge observations were paired
by construction. The anchor exists for every positive size. -/
theorem triangle_iff (o : Fin n) (hB : observable B) (hC : observable C) :
    (∀ a b c, entry A B C μ a b c = triangleWireTensor n a b c) ↔
    ∃ u v w, measured u ∧ measured v ∧ measured w ∧
      (∀ᵐ x ∂μ, factors A B C u v w x) ∧ orthogonal μ u v w := by
  constructor
  · intro ht
    have h : faces A B C μ o := by
      intro i j k _
      rw [ht]
      simp [triangleWireTensor]
    obtain ⟨u, v, w, hf, hu, hv, hw⟩ := recover A B C o h
    have hm : measured u := by
      intro i
      rw [hu]
      simp only [Circle.coe_inv]
      exact (hC (o,i)).inv
    refine ⟨u, v, w, hm, ?_, ?_, hf, ?_⟩
    · intro j
      rw [hv]
      exact hB _
    · intro k
      rw [hw]
      simp only [Circle.coe_mul]
      exact (hC _).mul (hm o)
    rintro ⟨i,j,k⟩ ⟨r,s,t⟩
    have e := ht (i,s) (j,t) (k,r)
    rw [entry_eq hf] at e
    simpa only [triangleWireTensor, Prod.mk.injEq, eq_comm,
      and_left_comm, and_comm] using e
  · rintro ⟨u,v,w,_,_,_,hf,ho⟩ a b c
    rw [entry_eq hf, ho]
    simp only [triangleWireTensor, Prod.mk.injEq, eq_comm, and_left_comm, and_comm]

omit [MeasurableSpace X] in
/-- The factors are unique up to a common phase at each point. -/
theorem unique (o : Fin n) {u' v' w' : Fin n → X → Circle} {x : X}
    (h : factors A B C u v w x) (h' : factors A B C u' v' w' x) :
    ∃ d : Circle, (∀ i, u' i x = d * u i x) ∧ (∀ j, v' j x = d * v j x) ∧
      ∀ k, w' k x = d * w k x := by
  have hab (i j) : u' i x / u i x = v' j x / v j x := by
    rw [← div_eq_one, div_div_div_comm, div_eq_one]
    exact (h'.1 i j).symm.trans (h.1 i j)
  have hbc (j k) : v' j x / v j x = w' k x / w k x := by
    rw [← div_eq_one, div_div_div_comm, div_eq_one]
    exact (h'.2.1 j k).symm.trans (h.2.1 j k)
  refine ⟨v' o x / v o x, fun i => ?_, fun j => ?_, fun k => ?_⟩
  · rw [← hab i o, div_mul_cancel]
  · rw [← hab o o, hab o j, div_mul_cancel]
  · rw [hbc o k, div_mul_cancel]

/-- Arbitrary phase values on the three faces extend to edge labels.
Hence no single test in this family follows from the other tests. -/
theorem extend_faces (o : Fin n) (D : Fin n → Fin n → Fin n → Circle) :
    ∃ a b c : Edge n → Circle,
      ∀ i j k, i = o ∨ j = o ∨ k = o → a (i,j) * b (j,k) * c (k,i) = D i j k := by
  refine ⟨fun e => D e.1 e.2 o, fun e => D o e.1 e.2 / D o e.1 o,
    fun e => (D e.2 o e.1 / D e.2 o o) / (D o o e.1 / D o o o), ?_⟩
  intro i j k h
  rcases h with rfl | rfl | rfl
  · simp
  · simp [div_eq_mul_inv, mul_assoc, mul_left_comm]
  · simp

/-- Matched tests touching the chosen anchor in at least one slot. -/
def frame (o : Fin n) : Finset (Triple n) :=
  Finset.univ.filter fun p => p.1 = o ∨ p.2.1 = o ∨ p.2.2 = o

theorem frame_card (o : Fin n) :
    (frame o).card = n^3 - (n-1)^3 := by
  let r := Finset.univ.erase o
  have h : frame o = (r ×ˢ r ×ˢ r)ᶜ := by
    ext p
    simp [frame, r, Triple]
    tauto
  rw [h, Finset.card_compl]
  simp [r, Triple, pow_succ, mul_assoc]

/-- A proposed matched test set must at least suffice on constant phases. -/
def sufficient (S : Finset (Triple n)) : Prop :=
  ∀ a b c : Edge n → Circle,
    (∀ p ∈ S, a (p.1,p.2.1) * b p.2 * c (p.2.2,p.1) = 1) →
    ∀ i j k, a (i,j) * b (j,k) * c (k,i) = 1

private def sign (b : Bool) : Circle := if b then -1 else 1

private theorem sign_xor (a b : Bool) :
    sign (a ^^ b) = sign a * sign b := by
  cases a <;> cases b <;> simp [sign]

private theorem sign_one (a b : Bool) : sign (a ^^ b) = 1 ↔ a = b := by
  cases a <;> cases b <;> simp [sign, Circle.neg_ne_self]

private def parity (a b c : Edge n → Bool) (p : Triple n) :=
  a (p.1,p.2.1) ^^ b p.2 ^^ c (p.2.2,p.1)

private theorem extend_bits (o : Fin n) (d : ↥(frame o) → Bool) :
    ∃ a b c : Edge n → Bool, ∀ p : ↥(frame o), parity a b c p = d p := by
  let f := fun i j k => if h : (i,j,k) ∈ frame o then d ⟨(i,j,k),h⟩ else false
  refine ⟨fun e => f e.1 e.2 o, fun e => f o e.1 e.2 ^^ f o e.1 o,
    fun e => f e.2 o e.1 ^^ f e.2 o o ^^ (f o o e.1 ^^ f o o o), ?_⟩
  rintro ⟨⟨i,j,k⟩,h⟩
  have hi : i = o ∨ j = o ∨ k = o := (Finset.mem_filter.mp h).2
  have hd : f i j k = d ⟨(i,j,k),h⟩ := by simp [f,h]
  refine Eq.trans ?_ hd
  have hh (a b c d : Bool) :
      ((a ^^ (b ^^ a) ^^ (c ^^ d ^^ (c ^^ d))) = b) ∧
      ((a ^^ (c ^^ d) ^^ (b ^^ a ^^ (c ^^ d))) = b) ∧
      ((b ^^ (a ^^ a) ^^ (c ^^ c ^^ (d ^^ d))) = b) := by
    cases a <;> cases b <;> cases c <;> cases d <;> decide
  rcases hi with rfl | rfl | rfl
  · exact (hh (f i j i) (f i j k) (f i i k) (f i i i)).1
  · exact (hh (f i j j) (f i j k) (f j j k) (f j j j)).2.1
  · exact (hh (f k j k) (f i j k) (f i k k) (f k k k)).2.2

/-- No smaller set of matched tests works for all phases. This lower bound
already holds on constant signs. Restrict an arbitrary assignment of signs
on the frame to the proposed tests via an extension. Two assignments with
identical test results have quotient one on S, hence on every matched
triple. Restriction is therefore injective. -/
theorem minimum (o : Fin n) (S : Finset (Triple n)) (h : sufficient S) :
    n^3 - (n-1)^3 ≤ S.card := by
  choose a b c he using extend_bits o
  let test := fun d (p : ↥S) => parity (a d) (b d) (c d) p
  have inj : Function.Injective test := by
    intro d e heq
    let delta := fun (f : (↥(frame o) → Bool) → Edge n → Bool) i => sign (f d i ^^ f e i)
    have hh (p : Triple n) :
        delta a (p.1,p.2.1) * delta b p.2 * delta c (p.2.2,p.1) = 1 ↔
          parity (a d) (b d) (c d) p = parity (a e) (b e) (c e) p := by
      unfold delta
      rw [← sign_xor, ← sign_xor, ← sign_one (parity _ _ _ _) (parity _ _ _ _)]
      have perm (i j k l m r : Bool) :
          (i ^^ j ^^ (k ^^ l) ^^ (m ^^ r)) = (i ^^ k ^^ m ^^ (j ^^ l ^^ r)) := by
        simp only [Bool.xor_left_comm, Bool.xor_comm]
      rw [perm]
      rfl
    have all := h (delta a) (delta b) (delta c)
      (fun p hp => (hh p).mpr (congrFun heq ⟨p,hp⟩))
    funext p
    rw [← he d p, ← he e p]
    exact (hh p).mp (all _ _ _)
  have bound := Fintype.card_le_of_injective test inj
  simp only [Fintype.card_fun, Fintype.card_bool, Fintype.card_coe, frame_card] at bound
  exact (Nat.pow_le_pow_iff_right (by decide : 1 < 2)).mp bound

/-- The lower bound is attained by the anchored faces. -/
theorem frame_sufficient (o : Fin n) : sufficient (frame o) := by
  intro a b c h i j k
  let A := fun e (_ : Unit) => a e
  let B := fun e (_ : Unit) => b e
  let C := fun e (_ : Unit) => c e
  have hf : faces A B C (Measure.dirac ()) o := by
    intro r s t hr
    have he := h (r,s,t) (Finset.mem_filter.mpr ⟨Finset.mem_univ _, hr⟩)
    unfold entry
    simp only [A, B, C, integral_const, probReal_univ, one_smul]
    exact Circle.coe_eq_one.mpr he
  have he := all_matched o hf i j k
  unfold entry at he
  simp only [A, B, C, integral_const, probReal_univ, one_smul] at he
  exact Circle.coe_eq_one.mp he

/-- Even all matched entries do not imply the triangle at size at least two. -/
theorem constant_fails (i j : Fin n) (hij : i ≠ j) :
    let D : Edge n → X → Circle := fun _ _ => 1
    (∀ r s t, entry D D D μ (r,s) (s,t) (t,r) = 1) ∧
    entry D D D μ (i,i) (j,i) (i,i) ≠ triangleWireTensor n (i,i) (j,i) (i,i) := by
  simp [entry, triangleWireTensor, hij]

end

end Unification.TrianglePhases

#print axioms Unification.TrianglePhases.saturated
#print axioms Unification.TrianglePhases.recover
#print axioms Unification.TrianglePhases.entry_eq
#print axioms Unification.TrianglePhases.all_matched
#print axioms Unification.TrianglePhases.triangle_iff
#print axioms Unification.TrianglePhases.unique
#print axioms Unification.TrianglePhases.extend_faces
#print axioms Unification.TrianglePhases.frame_card
#print axioms Unification.TrianglePhases.sign_xor
#print axioms Unification.TrianglePhases.sign_one
#print axioms Unification.TrianglePhases.extend_bits
#print axioms Unification.TrianglePhases.minimum
#print axioms Unification.TrianglePhases.frame_sufficient
#print axioms Unification.TrianglePhases.constant_fails
