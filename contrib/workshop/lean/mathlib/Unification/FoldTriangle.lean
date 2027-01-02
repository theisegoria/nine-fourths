-- SPDX-License-Identifier: Apache-2.0
import Unification.FoldClock
import Unification.RegistrationHeat.Oscillator
import Unification.TripodRecord

/-!
# Triangle readings per fold

The fold clock of a finite cut need not sample the uniform Haar law.
`tendsto_perFold` identifies its normalized Fourier coefficients on the actual
prime flow. For a fixed cut, `triangle_iff` characterizes the paired observations
that converge to the triangle for *every* allowed bump. The sum of the three
frequencies must separate triples even after deleting all primes in the cut.

`tripleCoupling_triangle` applies the criterion to the library's coupling.
For a collision visible only on the cut, the uniform clock can miss it, but
`detects` gives a bump with an off-wire limit of 1/2. An exact collision
of the total frequencies gives 1 for every clock.

This concerns a fixed cut, fixed finite size and the paired readings below.
It provides no convergence rate and does not derive the choice of observables.
-/

namespace Unification.FoldTriangle
open TimeInfiniteD TimeLineHull PrimeDuality FoldClock MeasureTheory Filter
open scoped Topology
noncomputable section
local instance : Fact (0 < 2 * Real.pi) := ⟨Real.two_pi_pos⟩
abbrev Mode := Nat.Primes →₀ ℤ
variable {s : Finset Nat.Primes}

/-- Average per fold. The two factors of 1/T cancel for positive T. -/
def perFold (b : Bump s) (k : Mode) (T : ℝ) : ℂ :=
  timeAvg (fun t => (weight s b t : ℂ) * primeChar k (primeFlow t)) T /
    ↑(T⁻¹ * foldIntegral s b T)

/-- Fourier coefficient of the cut weight, normalized by the fold rate. -/
def coeff (b : Bump s) (k : Mode) : ℂ :=
  (∫ x, (b.f (proj s x) : ℂ) * primeChar k x ∂primeHaar) / (foldRate s b : ℂ)

theorem tendsto_perFold (b : Bump s) (k : Mode) :
    Tendsto (perFold b k) atTop (𝓝 (coeff b k)) := by
  let g : C(PrimeTorus, ℂ) :=
    ⟨fun x => (b.f (proj s x) : ℂ) * primeChar k x,
      (Complex.continuous_ofReal.comp (b.f.continuous.comp (continuous_proj s))).mul
        (primeCharC k).continuous⟩
  have h := (primeFlow_uniform_haar g).tendsto_at 0
  simp only [zero_add] at h
  have hr := (Complex.continuous_ofReal.tendsto _).comp (foldIntegral_rate s b)
  have hn : (foldRate s b : ℂ) ≠ 0 := by exact_mod_cast (foldRate_pos s b).ne'
  exact h.div hr hn

theorem coeff_zero (b : Bump s) : coeff b 0 = 1 := by
  have hn : (foldRate s b : ℂ) ≠ 0 := by exact_mod_cast (foldRate_pos s b).ne'
  rw [coeff, div_eq_iff hn, one_mul]
  simp only [primeChar_zero, Pi.one_apply, Circle.coe_one, mul_one, integral_complex_ofReal]
  rfl

/-- A discarded frequency permits translation without changing the clock. -/
theorem coeff_vanishes (b : Bump s) (k : Mode) (h : dropPart s k ≠ 0) :
    coeff b k = 0 := by
  have ne : primeChar (dropPart s k) ≠ 1 := by
    rw [← primeChar_zero]
    exact primeChar_injective.ne h
  obtain ⟨z, hz⟩ := Function.ne_iff.mp ne
  let a := PrimeDuality.merge s 0 z
  have ha : (primeChar k a : ℂ) ≠ 1 := by
    have he : primeChar k a = primeChar (dropPart s k) z := by
      unfold a
      rw [primeChar_merge]
      simp [primeChar, combinationPhase_zero_right]
    rw [he]
    exact fun e => hz (Circle.coe_inj.mp (by simpa using e))
  have hp (x : PrimeTorus) : proj s (a + x) = proj s x := by
    funext p
    simp [proj, a, PrimeDuality.merge, p.property]
  let f := fun x => (b.f (proj s x) : ℂ) * primeChar k x
  have hh : (primeChar k a : ℂ) * (∫ x, f x ∂primeHaar) = ∫ x, f x ∂primeHaar := by
    rw [← integral_const_mul, ← integral_add_left_eq_self (μ := primeHaar) f a]
    apply integral_congr_ae
    filter_upwards with x
    simp only [f, hp, primeChar_translate, Circle.coe_mul]
    ring
  have h0 : ((primeChar k a : ℂ) - 1) * (∫ x, f x ∂primeHaar) = 0 := by
    rw [sub_mul, hh, one_mul, sub_self]
  rw [coeff, (mul_eq_zero.mp h0).resolve_left (sub_ne_zero.mpr ha), zero_div]

/-- A spectral collision supported on the clock can be detected with a soft
weight 1 + Re χ. It has mean one and leaves half the amplitude. -/
theorem detects (k : Mode) (hk : k ≠ 0) (hs : dropPart s k = 0) :
    ∃ b : Bump s, foldRate s b = 1 ∧ coeff b k = 1 / 2 := by
  have hks : k.support ⊆ s := (dropPart_eq_zero_iff s k).mp hs
  obtain ⟨g, hg, _, he, _⟩ := primeChar_factor_character k hks
  have hg0 : g 0 = 1 := by
    change g (cutProj s 0) = 1
    rw [← Function.comp_apply (f := g), ← he]
    simp [primeChar, combinationPhase_zero_right]
  let b : Bump s := {
    f := ⟨fun y => 1 + (g y : ℂ).re, continuous_const.add
      (Complex.continuous_re.comp (continuous_subtype_val.comp hg))⟩
    nonneg := fun y => by
      have hn := Complex.abs_re_le_norm (g y)
      rw [Circle.norm_coe] at hn
      simp only [ContinuousMap.coe_mk]
      linarith [(abs_le.mp hn).1]
    pos := by simp [hg0] }
  have hb (x : PrimeTorus) : (b.f (proj s x) : ℂ) =
      1 + ((primeChar k x : ℂ) + (primeChar (-k) x : ℂ)) / 2 := by
    rw [primeChar_neg, Circle.coe_inv_eq_conj, Complex.add_conj, he]
    simp only [b, ContinuousMap.coe_mk, Function.comp_apply, Complex.ofReal_add,
      Complex.ofReal_one, Complex.ofReal_mul, Complex.ofReal_ofNat]
    rw [show proj s = cutProj s from rfl]
    ring
  have integ (m : Mode) : Integrable (fun x => (primeChar m x : ℂ)) primeHaar :=
    integrable_cont (primeCharC m)
  have hz : k + k ≠ 0 := by
    intro e
    apply hk
    ext p
    have h := DFunLike.congr_fun e p
    simp only [Finsupp.add_apply, Finsupp.zero_apply] at h ⊢
    omega
  have rate : (foldRate s b : ℂ) = 1 := by
    rw [foldRate, ← integral_complex_ofReal]
    simp_rw [hb]
    have hm : Integrable (fun x => ((primeChar k x : ℂ) + (primeChar (-k) x : ℂ)) / 2)
        primeHaar := ((integ k).add (integ (-k))).div_const _
    rw [integral_add (integrable_const _) hm,
      integral_div, integral_add (integ _) (integ _)]
    simp [integral_primeChar, hk]
  refine ⟨b, by exact_mod_cast rate, ?_⟩
  have hb' (x : PrimeTorus) : (b.f (proj s x) : ℂ) * primeChar k x =
      (primeChar k x : ℂ) + ((primeChar (k + k) x : ℂ) + 1) / 2 := by
    have hinv : (primeChar (-k) x : ℂ) * primeChar k x = 1 := by
      rw [← Circle.coe_mul, ← Pi.mul_apply, ← primeChar_add, neg_add_cancel,
        primeChar_zero, Pi.one_apply, Circle.coe_one]
    rw [hb, primeChar_add, Pi.mul_apply, Circle.coe_mul]
    linear_combination hinv / 2
  rw [coeff, rate, div_one]
  simp_rw [hb']
  have hm : Integrable (fun x => ((primeChar (k + k) x : ℂ) + 1) / 2)
      primeHaar := ((integ (k+k)).add (integrable_const (1 : ℂ))).div_const _
  rw [integral_add (integ _) hm,
    integral_div, integral_add (integ _) (integrable_const _)]
  simp [integral_primeChar, hk, hz]

/-- A mode vanishes for every bump exactly when it uses a prime outside the cut. -/
theorem all_vanish_iff (s : Finset Nat.Primes) (k : Mode) :
    (∀ b : Bump s, Tendsto (perFold b k) atTop (𝓝 0)) ↔ dropPart s k ≠ 0 := by
  constructor
  · intro h hs
    by_cases hk : k = 0
    · subst k
      let b : Bump s := ⟨ContinuousMap.const _ 1, fun _ => zero_le_one, one_pos⟩
      exact one_ne_zero ((coeff_zero b).symm.trans
        (tendsto_nhds_unique (tendsto_perFold b 0) (h b)))
    obtain ⟨b, _, hb⟩ := detects k hk hs
    have hz := tendsto_nhds_unique (tendsto_perFold b k) (h b)
    rw [hb] at hz
    norm_num at hz
  · intro h b
    simpa only [coeff_vanishes b k h] using tendsto_perFold b k

variable {n : ℕ}
abbrev Edge (n : ℕ) := Fin n × Fin n
variable (u v w : Fin n → Mode)

def total (p : Fin n × Fin n × Fin n) := u p.1 + v p.2.1 + w p.2.2

def gap (a b c : Edge n) :=
  total u v w (a.1, b.1, c.1) - total u v w (c.2, a.2, b.2)

/-- The folded readings are products of the three prescribed pair observables. -/
def reading (d : Bump s) (a b c : Edge n) (T : ℝ) : ℂ :=
  timeAvg (fun t => (weight s d t : ℂ) *
    ((primeChar (u a.1) (primeFlow t) : ℂ) * starRingEnd ℂ (primeChar (v a.2) (primeFlow t))) *
    ((primeChar (v b.1) (primeFlow t) : ℂ) * starRingEnd ℂ (primeChar (w b.2) (primeFlow t))) *
    ((primeChar (w c.1) (primeFlow t) : ℂ) * starRingEnd ℂ (primeChar (u c.2) (primeFlow t)))) T /
    ↑(T⁻¹ * foldIntegral s d T)

theorem reading_eq (d : Bump s) (a b c : Edge n) :
    reading u v w d a b c = perFold d (gap u v w a b c) := by
  funext T
  unfold reading perFold gap total
  simp only [← primeChar_mul_conj, primeChar_add, Pi.mul_apply, Circle.coe_mul, map_mul]
  congr 2
  funext t
  ring

/-- A triangle for every admissible clock is equivalent to injectivity
after removing the primes read by that clock. -/
theorem triangle_iff (s : Finset Nat.Primes) :
    (∀ (d : Bump s) (a b c : Edge n),
      Tendsto (reading u v w d a b c) atTop (𝓝 (TripodRecord.triangleWireTensor n a b c))) ↔
    Function.Injective (fun x => dropPart s (total u v w x)) := by
  constructor
  · intro h x y e
    by_contra hxy
    rcases x with ⟨i,j,k⟩
    rcases y with ⟨r,l,m⟩
    have off : ¬(l = j ∧ m = k ∧ r = i) := by
      rintro ⟨rfl, rfl, rfl⟩
      exact hxy rfl
    have h0 := (all_vanish_iff s (gap u v w (i,l) (j,m) (k,r))).mp (fun d => by
      simpa only [reading_eq, TripodRecord.triangleWireTensor, ite_eq_right off]
        using h d (i,l) (j,m) (k,r))
    apply h0
    change dropPart s (total u v w (i,j,k) - total u v w (r,l,m)) = 0
    rw [RegistrationCore.dropPart_sub, sub_eq_zero]
    exact e
  · intro hi d a b c
    rw [reading_eq, TripodRecord.triangleWireTensor]
    by_cases he : a.2 = b.1 ∧ b.2 = c.1 ∧ c.2 = a.1
    · have hz : gap u v w a b c = 0 := by
        unfold gap
        rw [he.1, he.2.1, he.2.2, sub_self]
      rw [ite_eq_left he, hz, ← coeff_zero d]
      exact tendsto_perFold _ _
    · rw [ite_eq_right he]
      refine (all_vanish_iff s _).mpr (fun h => he ?_) d
      rw [gap, RegistrationCore.dropPart_sub, sub_eq_zero] at h
      have e : (a.1, b.1, c.1) = (c.2, a.2, b.2) := hi h
      simp only [Prod.mk.injEq] at e
      exact ⟨e.2.1.symm, e.2.2.symm, e.1.symm⟩

open RegistrationCore

/-- Each prime of the library's triple coupling lies outside the clock cut. -/
def tone (C : TripleCoupling n s) (a : Fin 3) (i : Fin n) : Mode :=
  Finsupp.single (C.prime (a, i)) 1

theorem tripleCoupling_triangle (C : TripleCoupling n s) (d : Bump s) (a b c : Edge n) :
    Tendsto (reading (tone C 0) (tone C 1) (tone C 2) d a b c) atTop
      (𝓝 (TripodRecord.triangleWireTensor n a b c)) :=
  (triangle_iff (tone C 0) (tone C 1) (tone C 2) s).mpr C.label_injective d a b c

/-- The modes can be chosen before the soft indicator is specified. -/
theorem exists_triangle (n : ℕ) (s : Finset Nat.Primes) :
    ∃ u v w : Fin n → Mode, ∀ (d : Bump s) (a b c : Edge n),
      Tendsto (reading u v w d a b c) atTop (𝓝 (TripodRecord.triangleWireTensor n a b c)) := by
  obtain ⟨C⟩ := TripleCoupling.nonempty n s
  exact ⟨tone C 0, tone C 1, tone C 2, tripleCoupling_triangle C⟩

end
end Unification.FoldTriangle

#print axioms Unification.FoldTriangle.tendsto_perFold
#print axioms Unification.FoldTriangle.coeff_zero
#print axioms Unification.FoldTriangle.coeff_vanishes
#print axioms Unification.FoldTriangle.detects
#print axioms Unification.FoldTriangle.all_vanish_iff
#print axioms Unification.FoldTriangle.reading_eq
#print axioms Unification.FoldTriangle.triangle_iff
#print axioms Unification.FoldTriangle.tripleCoupling_triangle
#print axioms Unification.FoldTriangle.exists_triangle
