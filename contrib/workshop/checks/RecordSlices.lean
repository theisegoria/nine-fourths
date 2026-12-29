-- SPDX-License-Identifier: Apache-2.0
import DimensionalUnification.Record

/-!
# Exact slices of a Haar equivalence class

Standalone check against todd866/dimensional-unification at
1fef1424a502c1cf667b154dde56a313e6859d15. Run from that project's root
with `lake build` then `lake env lean ../workshop/checks/RecordSlices.lean`.

* The full reduced matrix descends to Haar equivalence classes.
  The holding hypothesis of `record` can be weakened to a.e. agreement.
* For each pair of globally a.e. equal amplitudes, a.e. conditioning
  phase works simultaneously at all resolutions. This follows from
  invariance of the splice map in distribution and Fubini.
* At a prescribed phase, even the global class of the constant one
  admits any conditional probability law at a chosen resolution.
  One spare coordinate suffices. For example take d = 1, N = 2 and
  probabilities (1/3, 2/3) and (2/3, 1/3) on the two readings.
* If both representatives are continuous, a.e. equality implies equality
  everywhere. This does not assert existence of a continuous representative.

The original `one_state` is pointwise. The exceptional set in the first
result may depend on the pair. None of the results assigns a positive
probability of observing the specified conditioning phase.
-/

namespace DimensionalUnification.RecordSlices

open MeasureTheory Set Function Filter
open scoped Classical
noncomputable section

variable {d N : ℕ} [NeZero N] {p q : Fin d → Nat.Primes}
variable {ψ χ : State → ℂ}

/-- An exact value of even one prime phase is a Haar null event.
It lies in a single cell at every positive resolution. -/
theorem phase_null (r : Nat.Primes) (a : Phase) :
    haar {θ : State | θ r = a} = 0 := by
  apply (measureReal_eq_zero_iff (measure_ne_top _ _)).mp
  apply le_antisymm _ measureReal_nonneg
  by_contra! h
  obtain ⟨m, hm⟩ := exists_nat_one_div_lt h
  let f : Fin 1 → Nat.Primes := fun _ => r
  let c : Fin 1 → ZMod (m + 1) := fun _ => step (m + 1) a
  have hs : {θ : State | θ r = a} ⊆ read (m + 1) f ⁻¹' {c} := by
    intro θ he
    change θ r = a at he
    change read _ _ _ = c
    funext i
    exact congrArg (step (m + 1)) he
  have hn := measureReal_mono (μ := haar) hs
  rw [haar_reading (injective_of_subsingleton f) c, pow_one, Nat.cast_add, Nat.cast_one] at hn
  exact (not_lt_of_ge hn) hm

/-- The unconditional Born law depends only on the Haar class. -/
theorem born_congr (N : ℕ) [NeZero N] (p : Fin d → Nat.Primes) (h : ψ =ᵐ[haar] χ) :
    born N p ψ = born N p χ := by
  funext a
  unfold born
  apply integral_congr_ae
  filter_upwards [ae_restrict_of_ae h] with θ he
  rw [he]

/-- The full reduced matrix also depends only on the global Haar class.
Each shifted evaluation pulls a null set back to a null set. -/
theorem view_congr (N : ℕ) [NeZero N] (p : Fin d → Nat.Primes) (h : ψ =ᵐ[haar] χ) :
    view N p ψ = view N p χ := by
  have he (a : Fin d → ZMod N) : ∀ᵐ θ ∂haar, ψ (shift N p a + θ) = χ (shift N p a + θ) :=
    (measurePreserving_add_left haar (shift N p a)).quasiMeasurePreserving.ae
      (p := fun θ => ψ θ = χ θ) h
  apply Matrix.ext
  intro a b
  unfold view
  apply integral_congr_ae
  filter_upwards [ae_restrict_of_ae (he a), ae_restrict_of_ae (he b)] with θ ha hb
  rw [ha, hb]

/-- The record conclusion needs the holding condition only almost everywhere.
Repair the representative on the exceptional set and use the original theorem. -/
theorem record_ae (hp : Injective p) (hpq : ∀ i j, p i ≠ q j)
    (h : ∀ᵐ θ ∂haar, ψ θ ≠ 0 → read N q θ = read N p θ) :
    view N p ψ = Matrix.diagonal fun c => (born N p ψ c : ℂ) := by
  let F : State → ℂ := fun θ => if read N q θ = read N p θ then ψ θ else 0
  have hs : Holds N p q F := fun θ ht => by_contra fun hn => ht (by simp [F, hn])
  have he : ψ =ᵐ[haar] F := by
    filter_upwards [h] with θ hθ
    by_cases hzero : ψ θ = 0
    · simp [F, hzero]
    · simp [F, hθ hzero]
  rw [view_congr N p he, born_congr N p he]
  exact record hp hpq hs

/-- Outside one null set of conditioning phases the raw slices agree
almost everywhere in the free coordinates. -/
theorem splice_ae (S : Set Nat.Primes) (h : ψ =ᵐ[haar] χ) :
    ∀ᵐ φ ∂haar, ∀ᵐ θ ∂haar,
      ψ (S.piecewise θ φ) = χ (S.piecewise θ φ) := by
  let F : State × State → State := fun x => S.piecewise x.2 x.1
  have hf : Measurable F := by
    refine measurable_pi_iff.mpr fun r => ?_
    by_cases hr : r ∈ S
    · simp only [F, piecewise_eq_of_mem _ _ _ hr]
      exact (measurable_pi_apply r).comp (measurable_snd : Measurable (Prod.snd : State × State → State))
    · simp only [F, piecewise_eq_of_notMem _ _ _ hr]
      exact (measurable_pi_apply r).comp (measurable_fst : Measurable (Prod.fst : State × State → State))
  let μ := haar.prod haar
  have hp : IsProbabilityMeasure (μ.map F) := by
    constructor
    rw [Measure.map_apply hf MeasurableSet.univ, preimage_univ]
    simp [μ]
  have hh : μ.map F = haar := by
    apply only_haar
    intro t
    let a : State × State := (evolution t, evolution t)
    have eq : (evolution t + ·) ∘ F = F ∘ (a + ·) := by
      funext x r
      by_cases hr : r ∈ S <;> simp [F, a, hr]
    have htrans : MeasurePreserving (a + ·) μ μ :=
      ((measurePreserving_add_left haar (evolution t)).prod
        (measurePreserving_add_left haar (evolution t)))
    refine ⟨measurable_const_add _, ?_⟩
    rw [Measure.map_map (measurable_const_add _) hf, eq,
      ← Measure.map_map hf htrans.measurable, htrans.map_eq]
  rw [← hh] at h
  exact Measure.ae_ae_of_ae_prod (p := fun x => ψ (F x) = χ (F x))
    (ae_of_ae_map (p := fun θ => ψ θ = χ θ) hf.aemeasurable h)

/-- Almost-everywhere equality survives normalization, even if the
denominator is zero under the library's total division convention. -/
theorem normalized_congr (h : ψ =ᵐ[haar] χ) : normalized ψ =ᵐ[haar] normalized χ := by
  have he : (∫ θ, Complex.normSq (ψ θ) ∂haar) = ∫ θ, Complex.normSq (χ θ) ∂haar := by
    apply integral_congr_ae
    filter_upwards [h] with θ hx
    rw [hx]
  filter_upwards [h] with θ hx
  rw [normalized, normalized, he, hx]

/-- One full-measure set of conditioning phases works for every resolution. -/
theorem almost_all_given (p q : Fin d → Nat.Primes) (h : ψ =ᵐ[haar] χ) :
    ∀ᵐ φ ∂haar, given p q ψ φ =ᵐ[haar] given p q χ φ ∧
      ∀ (N : ℕ) [NeZero N], born N p (given p q ψ φ) = born N p (given p q χ φ) ∧
        view N p (given p q ψ φ) = view N p (given p q χ φ) := by
  filter_upwards [splice_ae (range p ∪ range q) h] with φ hx
  have he : given p q ψ φ =ᵐ[haar] given p q χ φ := by
    unfold given
    apply normalized_congr
    filter_upwards [hx] with θ hθ
    convert hθ using 1 <;> congr 1 <;> funext r <;>
      by_cases hr : r ∈ range p ∪ range q <;> simp [hr]
  exact ⟨he, fun N _ => ⟨born_congr N p he, view_congr N p he⟩⟩

/-- If both representatives are continuous, there is no exceptional phase. -/
theorem given_continuous_congr (p q : Fin d → Nat.Primes) (h : ψ =ᵐ[haar] χ)
    (hψ : Continuous ψ) (hχ : Continuous χ) : given p q ψ = given p q χ :=
  congrArg (given p q) (Measure.eq_of_ae_eq h hψ hχ)

/-- At any *specified* phase and resolution one can prescribe the entire
conditional law within the same global Haar class. The modified function
is measurable, bounded by one, and has the same global mass as the original.
Both the original mass and the new conditional mass can thus be one. -/
theorem prescribe (hp : Injective p) (hq : Injective q) (hpq : ∀ i j, p i ≠ q j)
    (hψ : Measurable ψ) (hb : ∀ θ, ‖ψ θ‖ ≤ 1) (φ : State)
    {P : (Fin d → ZMod N) → ℝ} (hP : ∀ c, 0 ≤ P c) (h1 : ∑ c, P c = 1) :
    ∃ χ : State → ℂ, Measurable χ ∧ (∀ θ, ‖χ θ‖ ≤ 1) ∧ χ =ᵐ[haar] ψ ∧
      (∫ θ, Complex.normSq (χ θ) ∂haar) = (∫ θ, Complex.normSq (ψ θ) ∂haar) ∧
      Holds N p q (given p q χ φ) ∧ (∫ θ, Complex.normSq (given p q χ φ θ) ∂haar) = 1 ∧
      born N p (given p q χ φ) = P := by
  obtain ⟨r, hr⟩ := ((finite_range p).union (finite_range q)).exists_notMem
  let F := correlated N p q (fun c _ => P c)
  let χ : State → ℂ := fun θ => if θ r = φ r then F θ else ψ θ
  have hm : Measurable χ :=
    Measurable.ite (measurableSet_eq_fun (measurable_pi_apply r) measurable_const)
      (measurable_correlated fun _ => measurable_const) hψ
  have le1 : ∀ c, P c ≤ 1 := fun c =>
    h1 ▸ Finset.single_le_sum (fun c _ => hP c) (Finset.mem_univ c)
  have hc : ∀ θ, ‖χ θ‖ ≤ 1 := by
    intro θ
    unfold χ
    split_ifs
    · exact norm_correlated_le (fun c _ => le1 c) θ
    · exact hb θ
  have hae : ∀ᵐ θ ∂haar, θ r ≠ φ r := by
    rw [ae_iff]
    simpa only [not_not] using phase_null r (φ r)
  have he : χ =ᵐ[haar] ψ := by
    filter_upwards [hae] with θ hθ
    simp [χ, hθ]
  refine ⟨χ, hm, hc, he, ?_, ?_⟩
  · apply integral_congr_ae
    filter_upwards [he] with θ hθ
    rw [hθ]
  · have sliced : given p q χ φ = normalized F := by
      refine congrArg normalized (funext fun θ => ?_)
      have rp : read N p ((range p ∪ range q).piecewise θ φ) = read N p θ :=
        funext fun i => by rw [read, piecewise_eq_of_mem _ _ _ (mem_union_left _ (mem_range_self i)), read]
      have rq : read N q ((range p ∪ range q).piecewise θ φ) = read N q θ :=
        funext fun i => by rw [read, piecewise_eq_of_mem _ _ _ (mem_union_right _ (mem_range_self i)), read]
      simp only [χ, piecewise_eq_of_notMem _ _ _ hr, ite_true, F, correlated, rp, rq]
    rw [sliced]
    exact ⟨fun θ h => by_contra fun hne => h (by simp [F, normalized, correlated, hne]),
      born_correlated hp hq hpq hP h1⟩

/-- Any two distinct target probability laws can be separated at a chosen
phase, with normalized representatives of the same global unit state. -/
theorem separate (hp : Injective p) (hq : Injective q) (hpq : ∀ i j, p i ≠ q j)
    (φ : State) {P Q : (Fin d → ZMod N) → ℝ}
    (hP : ∀ c, 0 ≤ P c) (hp1 : ∑ c, P c = 1)
    (hQ : ∀ c, 0 ≤ Q c) (hq1 : ∑ c, Q c = 1) (hne : P ≠ Q) :
    ∃ ψ χ : State → ℂ, Measurable ψ ∧ Measurable χ ∧ ψ =ᵐ[haar] χ ∧
      (∫ θ, Complex.normSq (ψ θ) ∂haar) = 1 ∧ (∫ θ, Complex.normSq (χ θ) ∂haar) = 1 ∧
      view N p ψ = view N p χ ∧ born N p ψ = born N p χ ∧
      Holds N p q (given p q ψ φ) ∧ Holds N p q (given p q χ φ) ∧
      born N p (given p q ψ φ) = P ∧ born N p (given p q χ φ) = Q ∧
      born N p (given p q ψ φ) ≠ born N p (given p q χ φ) := by
  have hb : ∀ _ : State, ‖(1 : ℂ)‖ ≤ 1 := fun _ => le_of_eq norm_one
  have hu : (∫ _ : State, Complex.normSq 1 ∂haar) = 1 := by simp
  obtain ⟨ψ, hm, _, he, hi, hs, _, h⟩ :=
    prescribe hp hq hpq (ψ := fun _ => 1) measurable_const hb φ hP hp1
  obtain ⟨χ, hm', _, he', hi', hs', _, h'⟩ :=
    prescribe hp hq hpq (ψ := fun _ => 1) measurable_const hb φ hQ hq1
  have e : ψ =ᵐ[haar] χ := he.trans he'.symm
  exact ⟨ψ, χ, hm, hm', e, hi.trans hu, hi'.trans hu, view_congr N p e,
    born_congr N p e, hs, hs',
    h, h', fun heq => hne (h.symm.trans (heq.trans h'))⟩

end

end DimensionalUnification.RecordSlices

#print axioms DimensionalUnification.RecordSlices.phase_null
#print axioms DimensionalUnification.RecordSlices.born_congr
#print axioms DimensionalUnification.RecordSlices.view_congr
#print axioms DimensionalUnification.RecordSlices.record_ae
#print axioms DimensionalUnification.RecordSlices.splice_ae
#print axioms DimensionalUnification.RecordSlices.normalized_congr
#print axioms DimensionalUnification.RecordSlices.almost_all_given
#print axioms DimensionalUnification.RecordSlices.given_continuous_congr
#print axioms DimensionalUnification.RecordSlices.prescribe
#print axioms DimensionalUnification.RecordSlices.separate
