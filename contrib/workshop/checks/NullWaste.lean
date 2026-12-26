-- SPDX-License-Identifier: Apache-2.0
import DimensionalUnification.Gravity

/-!
# Zero waste on a null basis

Standalone companion to docs/NULL_WASTE.md. The proof uses only a family of
quadratic curves on the cone. No sphere minimization or factorization is needed.
-/

open DimensionalUnification Matrix
namespace NullWaste

variable {V : Type*} [AddCommGroup V] [Module ℝ V]
variable {G A : LinearMap.BilinForm ℝ V}

private lemma firstOrder {f : ℝ → ℝ} (hf : DifferentiableAt ℝ f 0)
    (hn : ∀ t, 0 ≤ t * f t) : f 0 = 0 := by
  have h : IsLocalMin (fun t => t * f t) 0 :=
    Filter.Eventually.of_forall fun t => by simpa using hn t
  simpa using h.hasDerivAt_eq_zero ((hasDerivAt_id' (0 : ℝ)).mul hf.hasDerivAt)

private lemma expand (hA : A.IsSymm) {u v w : V}
    (hu : A u u = 0) (hv : A v v = 0) (hw : A w w = 0) (x y z : ℝ) :
    A (x • u + y • v + z • w) (x • u + y • v + z • w) =
      2 * (x*y*A u v + x*z*A u w + y*z*A v w) := by
  simp only [map_add, map_smul, LinearMap.add_apply, LinearMap.smul_apply,
    smul_eq_mul, hu, hv, hw, hA.eq v u, hA.eq w u, hA.eq w v]
  ring

/-- At a common zero v the mixed terms agree up to one multiplier. -/
private lemma compareAt (hG : G.IsSymm) (hA : A.IsSymm)
    (hn : ∀ k, G k k = 0 → 0 ≤ A k k) {u v w : V}
    (gu : G u u = 0) (gv : G v v = 0) (gw : G w w = 0)
    (au : A u u = 0) (av : A v v = 0) (aw : A w w = 0)
    (hne : G u v ≠ 0) : G u v * A v w = G v w * A u v := by
  let a := G u v
  let b := G u w
  let c := G v w
  let f := fun t : ℝ => 2 * (a+t*b) * ((a+t*b)*A v w - c*A u v - t*c*A u w)
  have h : f 0 = 0 := by
    apply firstOrder (by unfold f; fun_prop)
    intro t
    have e := hn ((-t*c) • u + (a+t*b) • v + (t*(a+t*b)) • w) (by
      rw [expand hG gu gv gw]
      unfold a b c
      ring)
    rw [expand hA au av aw] at e
    unfold f
    linarith only [e]
  simp only [f, zero_mul, add_zero, sub_zero] at h
  exact sub_eq_zero.mp ((mul_eq_zero.mp h).resolve_left (mul_ne_zero two_ne_zero hne))

/-- One basis ray pairs nontrivially with every other ray. No conditions on
the remaining off-diagonal entries of the metric are required. -/
theorem proportional {ι : Type*} (B : Module.Basis ι ℝ V) (o s : ι) (hs : s ≠ o)
    (hG : G.IsSymm) (hA : A.IsSymm) (hn : ∀ k, G k k = 0 → 0 ≤ A k k)
    (hg : ∀ i, G (B i) (B i) = 0) (ha : ∀ i, A (B i) (B i) = 0)
    (star : ∀ i, i ≠ o → G (B o) (B i) ≠ 0) : ∃ r : ℝ, A = r • G := by
  let r := A (B s) (B o) / G (B s) (B o)
  have step (i j : ι) (hne : G (B i) (B j) ≠ 0)
      (e : A (B i) (B j) = r * G (B i) (B j)) (k : ι) :
      A (B j) (B k) = r * G (B j) (B k) := by
    have h := compareAt hG hA hn (hg i) (hg j) (hg k) (ha i) (ha j) (ha k) hne
    rw [e] at h
    apply mul_left_cancel₀ hne
    rw [h]
    ring
  have hso : G (B s) (B o) ≠ 0 := by rw [hG.eq]; exact star s hs
  have row := step s o hso (div_mul_cancel₀ _ hso).symm
  refine ⟨r, LinearMap.BilinForm.ext_basis B ?_⟩
  intro i j
  change A (B i) (B j) = r * G (B i) (B j)
  by_cases hi : i = o
  · subst i; exact row j
  exact step o i (star i hi) (row i) j

variable {d : ℕ}

private lemma zero_of_time_zero (o : Fin d) (ho : o.val = 0)
    (k : Fin d → ℝ) (hk : (η d).toBilin' k k = 0) (ht : k o = 0) : k = 0 := by
  have e : η d *ᵥ k = k := by
    ext i
    rw [η, mulVec_diagonal]
    by_cases h : i.val = 0
    · have hi : i = o := Fin.ext (h.trans ho.symm)
      simp [hi, ht]
    simp [h]
  rwa [Matrix.toBilin'_apply', e, dotProduct_self_eq_zero] at hk

/-- For the core metric the pairing condition follows from independence. -/
private lemma paired (B : Module.Basis (Fin d) ℝ (Fin d → ℝ))
    (hg : ∀ i, (η d).toBilin' (B i) (B i) = 0)
    (o : Fin d) (ho : o.val = 0) (i : Fin d) (hi : i ≠ o) :
    (η d).toBilin' (B o) (B i) ≠ 0 := by
  intro h
  have sym := Matrix.isSymm_toBilin'_iff_isSymm.mpr
    (show (η d).IsSymm from isSymm_diagonal _)
  have e : B o o • B i - B i o • B o = 0 := by
    apply zero_of_time_zero o ho
    · simp only [map_sub, map_smul, LinearMap.sub_apply, LinearMap.smul_apply,
        sym.eq (B i) (B o), h, hg, smul_zero, sub_zero]
    · simp [mul_comm]
  have z := congrArg (fun v => B.repr v i) e
  have ht : B o o = 0 := by
    simpa [B.repr_self_apply, hi.symm] using z
  exact B.ne_zero o (zero_of_time_zero o ho _ (hg o) ht)

/-- Under the all-ray second law it suffices to check d independent
light rays at each point. The basis may vary with the point. -/
theorem einstein_iff_basis {M : Type*} (H : Horizons M d) (hd : 3 ≤ d)
    (B : M → Module.Basis (Fin d) ℝ (Fin d → ℝ))
    (hb : ∀ x i, IsNull (B x i)) :
    (∀ x i, H.waste x (B x i) (hb x i) = 0) ↔
      ∃ Λ : ℝ, ∀ x, H.R x - (1 / 2 * (η d * H.R x).trace) • η d + Λ • η d =
        (8 * Real.pi * H.G) • H.T x := by
  rw [← H.einstein_iff_nothing_wasted hd]
  refine ⟨?_, fun h x i => h x _ (hb x i)⟩
  intro h x k hk
  let o : Fin d := ⟨0, by omega⟩
  let s : Fin d := ⟨1, by omega⟩
  let A := (8 * Real.pi * H.G) • H.T x - H.R x
  have pos : 0 < H.ħ * H.s / (2 * Real.pi) := by
    have := H.ħ_pos
    have := H.s_pos
    positivity
  have hg : ∀ i, (η d).toBilin' (B x i) (B x i) = 0 := fun i => by
    rw [Matrix.toBilin'_apply']; exact (hb x i).1
  have ha : ∀ i, A.toBilin' (B x i) (B x i) = 0 := by
    intro i
    rw [Matrix.toBilin'_apply']
    have e := h x i
    rw [H.waste_eq] at e
    exact (mul_eq_zero.mp e).resolve_left pos.ne'
  have hn : ∀ v, (η d).toBilin' v v = 0 → 0 ≤ A.toBilin' v v := by
    intro v hv
    by_cases h0 : v = 0
    · simp [h0]
    rw [Matrix.toBilin'_apply'] at hv ⊢
    have hnull : IsNull v := ⟨hv, h0⟩
    exact nonneg_of_mul_nonneg_right
      ((H.waste_nonneg x v hnull).trans_eq (H.waste_eq x v hnull)) pos
  obtain ⟨r, e⟩ := proportional (B x) o s (by simp [s, o, Fin.ext_iff])
    (Matrix.isSymm_toBilin'_iff_isSymm.mpr (isSymm_diagonal _))
    (Matrix.isSymm_toBilin'_iff_isSymm.mpr (((H.T_symm x).smul _).sub (H.R_symm x)))
    hn hg ha (paired (B x) hg o rfl)
  have z : A.toBilin' k k = 0 := by
    rw [e]
    change r * (η d).toBilin' k k = 0
    rw [Matrix.toBilin'_apply', show k ⬝ᵥ η d *ᵥ k = 0 from hk.1, mul_zero]
  rw [Matrix.toBilin'_apply'] at z
  rw [H.waste_eq, show on A k = 0 from z, mul_zero]

end NullWaste

#print axioms NullWaste.proportional
#print axioms NullWaste.einstein_iff_basis
