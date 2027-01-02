-- SPDX-License-Identifier: Apache-2.0
import Unification.FoldClock
import Unification.BitFromIt.EmbeddedFieldLoop
import Unification.PrimeDuality

/-!
# Finite observation of the paired prime characters

For a window [0,T] on the label axis let B bound the width of the angular
frequencies of the n³ triples. The weight is the soft fold indicator of one
finite cut, continuous, nonnegative, positive at alignment. Divide by the
accumulated weight. Every matched entry is exactly one. For n ≥ 2, forcing
all other entries to have magnitude at most ε, with 0 ≤ ε < 1, requires

    T B ≥ 2 arccos(ε) (n³ - 1).

For uniform weight and exact matching, the sharp bound over freely chosen
prime characters is T B ≥ 2π (n³ - 1). One prime with radix positions n²,n,1
attains it over a full period. With independent prime families, exact
matching can instead be impossible on *every* finite uniform window.
See `independent_obstruction` for the precise support hypothesis.

The observation length is a label difference. There is no fixed bandwidth
assumption across sizes, finite-sample model or unrestricted rank bound.
The sharp constant is for uniform exact matching only. This file can be
checked on its own without installing FoldTriangle from todd866/workshop#4.
-/

namespace Unification.FoldWindow
open TimeInfiniteD TimeLineHull PrimeDuality FoldClock MeasureTheory Set
noncomputable section

variable {s : Finset Nat.Primes} (b : Bump s) {T ε : ℝ}
abbrev Mode := Nat.Primes →₀ ℤ

/-- A continuous clock positive at alignment has accumulated positive mass
on every positive window starting at alignment. -/
theorem mass_pos (hT : 0 < T) : 0 < foldIntegral s b T := by
  have h0 : 0 < weight s b 0 := by
    rw [weight, cutReading_eq, Folds.primeFlow_zero]
    exact b.pos
  have h := intervalIntegral.integral_lt_integral_of_continuousOn_of_le_of_exists_lt
    (f := fun _ => 0) hT continuousOn_const (continuous_weight s b).continuousOn
    (fun t _ => b.nonneg _) ⟨0, left_mem_Icc.mpr hT.le, h0⟩
  simpa [foldIntegral] using h

/-- The Fourier reading divided by total clock mass over [0,T]. -/
def response (ω T : ℝ) : ℂ :=
  (∫ t in (0:ℝ)..T, (weight s b t : ℂ) * Complex.exp (↑(t * ω) * Complex.I)) /
    (foldIntegral s b T : ℂ)

/-- Rotation by the midpoint puts the arc in a half plane. Its normalized
barycenter has magnitude at least the cosine of the half-width. -/
theorem arc_bound (ω : ℝ) (hT : 0 < T) (h : T / 2 * |ω| ≤ Real.pi) :
    Real.cos (T / 2 * |ω|) ≤ ‖response b ω T‖ := by
  let z := Complex.exp (↑(-(T / 2) * ω) * Complex.I)
  let g : ℝ → ℂ := fun t => (weight s b t : ℂ) * Complex.exp (↑(t * ω) * Complex.I)
  have hg : Continuous g := by
    have hw := continuous_weight s b
    unfold g
    fun_prop
  have hz : ‖z‖ = 1 := Complex.norm_exp_ofReal_mul_I _
  have bound (t : ℝ) (ht : t ∈ Icc 0 T) :
      Real.cos (T / 2 * |ω|) * weight s b t ≤ (z * g t).re := by
    have he : z * g t =
        (weight s b t : ℂ) * Complex.exp (↑((t - T / 2) * ω) * Complex.I) := by
      unfold z g
      rw [mul_left_comm, ← Complex.exp_add]
      push_cast
      ring_nf
    rw [he, Complex.re_ofReal_mul, Complex.exp_ofReal_mul_I_re, mul_comm _ (weight s b t)]
    apply mul_le_mul_of_nonneg_left _ (b.nonneg _)
    rw [← Real.cos_abs ((t - T / 2) * ω)]
    apply Real.cos_le_cos_of_nonneg_of_le_pi (abs_nonneg _) h
    rw [abs_mul]
    exact mul_le_mul_of_nonneg_right (abs_le.mpr
      ⟨by linarith [ht.1], by linarith [ht.2]⟩) (abs_nonneg _)
  have hc : Continuous (fun t => z * g t) := continuous_const.mul hg
  have hi := intervalIntegral.integral_mono_on (μ := volume) hT.le
    ((continuous_const.mul (continuous_weight s b)).intervalIntegrable _ _)
    ((Complex.continuous_re.comp hc).intervalIntegrable _ _) bound
  have hr : (∫ t in (0:ℝ)..T, (z * g t).re) = (z * ∫ t in (0:ℝ)..T, g t).re := by
    rw [← intervalIntegral.integral_const_mul]
    exact intervalIntegral.intervalIntegral_re (hc.intervalIntegrable _ _)
  change (∫ t in (0:ℝ)..T, Real.cos (T / 2 * |ω|) * weight s b t) ≤
    ∫ t in (0:ℝ)..T, (z * g t).re at hi
  rw [intervalIntegral.integral_const_mul, hr] at hi
  have hn := hi.trans (Complex.re_le_norm _)
  rw [norm_mul, hz, one_mul] at hn
  have hp := mass_pos b hT
  rw [response, norm_div, Complex.norm_real, Real.norm_eq_abs, abs_of_pos hp]
  exact (le_div_iff₀ hp).mpr hn

theorem necessary (ω : ℝ) (hT : 0 < T) (hε : 0 ≤ ε) (hε1 : ε < 1)
    (h : ‖response b ω T‖ ≤ ε) : 2 * Real.arccos ε ≤ T * |ω| := by
  by_contra! hn
  have ha : T / 2 * |ω| < Real.arccos ε := by linarith
  have hc := Real.cos_lt_cos_of_nonneg_of_le_pi (by positivity) (Real.arccos_le_pi ε) ha
  rw [Real.cos_arccos (by linarith) hε1.le] at hc
  exact (not_lt.mpr ((arc_bound b ω hT (ha.le.trans (Real.arccos_le_pi ε))).trans h)) hc

variable {n : ℕ}
abbrev Triple (n : ℕ) := Fin n × Fin n × Fin n
abbrev Edge (n : ℕ) := Fin n × Fin n
variable (u v w : Fin n → Mode)

def total (p : Triple n) := u p.1 + v p.2.1 + w p.2.2

/-- Exactly the three paired characters of FoldTriangle.reading, with timeAvg
in numerator and denominator. The two inverse length factors cancel for T > 0. -/
def reading (a c d : Edge n) (T : ℝ) : ℂ :=
  timeAvg (fun t => (weight s b t : ℂ) *
    ((primeChar (u a.1) (primeFlow t) : ℂ) * starRingEnd ℂ (primeChar (v a.2) (primeFlow t))) *
    ((primeChar (v c.1) (primeFlow t) : ℂ) * starRingEnd ℂ (primeChar (w c.2) (primeFlow t))) *
    ((primeChar (w d.1) (primeFlow t) : ℂ) * starRingEnd ℂ (primeChar (u d.2) (primeFlow t)))) T /
    ↑(T⁻¹ * foldIntegral s b T)

theorem reading_response (a c d : Edge n) (hT : 0 < T) :
    reading b u v w a c d T = response b
      (frequency (total u v w (a.1, c.1, d.1)) - frequency (total u v w (d.2, a.2, c.2))) T := by
  rw [reading, response, timeAvg, Complex.real_smul, Complex.ofReal_mul,
    mul_div_mul_left _ _ (show ((T⁻¹ : ℝ) : ℂ) ≠ 0 by exact_mod_cast inv_ne_zero hT.ne'),
    ← frequency_sub]
  congr 2
  funext t
  rw [mul_comm _ Complex.I, Complex.ofReal_mul, ← primeChar_flow, ← primeChar_mul_conj]
  simp only [total, primeChar_add, Pi.mul_apply, Circle.coe_mul, map_mul]
  ring

/-- The wire constraint is equality of positive and conjugated triples.
Its failure lets every pair of distinct triples be tested. -/
def Resolved (T ε : ℝ) : Prop :=
  ∀ a c d : Edge n, ¬ (a.2 = c.1 ∧ c.2 = d.1 ∧ d.2 = a.1) →
    ‖reading b u v w a c d T‖ ≤ ε

theorem pair_bound (hT : 0 < T) (hε : 0 ≤ ε) (hε1 : ε < 1)
    (hr : Resolved b u v w T ε) {x y : Triple n} (hne : x ≠ y) :
    2 * Real.arccos ε ≤ T * |frequency (total u v w x) - frequency (total u v w y)| := by
  rcases x with ⟨i,j,k⟩
  rcases y with ⟨r,l,m⟩
  have off : ¬(l = j ∧ m = k ∧ r = i) := by
    rintro ⟨rfl, rfl, rfl⟩
    exact hne rfl
  have H := hr (i,l) (j,m) (k,r) off
  rw [reading_response _ _ _ _ _ _ _ hT] at H
  exact necessary b _ hT hε hε1 H

/-- Pack all triple frequencies into one band, allowing arbitrary offset. -/
theorem packing (hn : 2 ≤ n) (hT : 0 < T) {D A B : ℝ}
    (band : ∀ x : Triple n, frequency (total u v w x) ∈ Icc A (A+B))
    (sep : ∀ {x y : Triple n}, x ≠ y →
      D ≤ T * |frequency (total u v w x) - frequency (total u v w y)|) :
    D * (↑(n^3 - 1 : ℕ) : ℝ) ≤ T * B := by
  let e : Triple n ≃ Fin (n^3) :=
    Fintype.equivFinOfCardEq (by simp [Triple, pow_succ, mul_assoc])
  let f := fun i => frequency (total u v w (e.symm i)) - A
  have hf : ∀ i, 0 ≤ f i ∧ f i ≤ B := by
    intro i
    obtain ⟨h₁, h₂⟩ := band (e.symm i)
    dsimp [f]
    constructor <;> linarith
  have hm : 2 ≤ n^3 := le_trans (by decide : 2 ≤ (2:ℕ)^3) (Nat.pow_le_pow_left hn 3)
  obtain ⟨i, j, hne, hg⟩ :=
    BitFromIt.EmbeddedLoop.pigeonhole_min_gap hm f hf
  have hp : (0:ℝ) < ↑(n^3 - 1 : ℕ) := by exact_mod_cast (by omega : 0 < n^3 - 1)
  simp only [f, sub_sub_sub_cancel_right] at hg
  apply (le_div_iff₀ hp).mp
  rw [mul_div_assoc]
  exact (sep (e.symm.injective.ne hne)).trans
    (mul_le_mul_of_nonneg_left hg hT.le)

/-- The band can be offset arbitrarily. Only the spread of total angular
frequencies enters the necessary condition on a positive observation length. -/
theorem window_bound (hn : 2 ≤ n) (hT : 0 < T) (hε : 0 ≤ ε) (hε1 : ε < 1)
    (hr : Resolved b u v w T ε) {A B : ℝ}
    (band : ∀ x : Triple n, frequency (total u v w x) ∈ Icc A (A+B)) :
    2 * Real.arccos ε * (↑(n^3 - 1 : ℕ) : ℝ) ≤ T * B :=
  packing u v w hn hT band (pair_bound b u v w hT hε hε1 hr)

theorem exact_window_bound (hn : 2 ≤ n) (hT : 0 < T)
    (hr : Resolved b u v w T 0) {A B : ℝ}
    (band : ∀ x : Triple n, frequency (total u v w x) ∈ Icc A (A+B)) :
    Real.pi * (↑(n^3 - 1 : ℕ) : ℝ) ≤ T * B := by
  have h := window_bound b u v w hn hT le_rfl zero_lt_one hr band
  rw [Real.arccos_zero] at h
  linarith

/-- A single uniform clock integrates every nonzero integer harmonic in one period. -/
def uniform (s : Finset Nat.Primes) : Bump s :=
  ⟨ContinuousMap.const _ 1, fun _ => zero_le_one, one_pos⟩

theorem one_period {ω : ℝ} (hl : 0 < ω) (j : ℤ) (hj : j ≠ 0) :
    response (uniform ∅) (j * ω) (2 * Real.pi / ω) = 0 := by
  let c : ℂ := Complex.I * (j : ℂ) * ω
  have hc : c ≠ 0 := mul_ne_zero (mul_ne_zero Complex.I_ne_zero
    (by exact_mod_cast hj)) (by exact_mod_cast hl.ne')
  have e (t : ℝ) :
      (weight ∅ (uniform ∅) t : ℂ) * Complex.exp (↑(t * (j * ω)) * Complex.I) =
        Complex.exp (c * t) := by
    simp only [weight, uniform, ContinuousMap.const_apply, Complex.ofReal_one, one_mul]
    unfold c
    push_cast
    ring_nf
  have endpt : c * (↑(2 * Real.pi / ω) : ℂ) = j * (2 * Real.pi * Complex.I) := by
    unfold c
    have he : (ω : ℂ) ≠ 0 := by exact_mod_cast hl.ne'
    push_cast
    field_simp
  unfold response
  simp_rw [e]
  rw [integral_exp_mul_complex hc, endpt, Complex.exp_int_mul_two_pi_mul_I]
  simp

def line (p : Nat.Primes) (d : ℤ) (i : Fin n) : Mode := Finsupp.single p (d * i.val)

theorem line_frequency (p : Nat.Primes) (d : ℤ) (i : Fin n) :
    frequency (line p d i) = ↑(d * (i.val : ℤ)) * Real.log (p.val : ℝ) := by
  rw [frequency_eq_sum, line, Finsupp.sum_single_index (by simp)]

def index (x : Triple n) : Fin (n*n*n) :=
  finProdFinEquiv (finProdFinEquiv (x.1, x.2.1), x.2.2)

theorem line_total (p : Nat.Primes) (x : Triple n) :
    frequency (total (line p ((n : ℤ)^2)) (line p n) (line p 1) x) =
      (index x).val * Real.log (p.val : ℝ) := by
  have he : (index x).val = x.2.2.val + n * (x.2.1.val + n * x.1.val) := rfl
  simp only [total, frequency_add, line_frequency, he]
  push_cast
  ring

theorem line_resolved (p : Nat.Primes) (n : ℕ) :
    Resolved (n := n) (uniform ∅) (line p ((n : ℤ)^2)) (line p n) (line p 1)
      (2 * Real.pi / Real.log (p.val : ℝ)) 0 := by
  have hl : 0 < Real.log (p.val : ℝ) :=
    Real.log_pos (by exact_mod_cast p.property.one_lt)
  intro a c d hoff
  let x : Triple n := (a.1, c.1, d.1)
  let y : Triple n := (d.2, a.2, c.2)
  have hne : (index x).val ≠ (index y).val := by
    intro he
    have hh := finProdFinEquiv.injective (show index x = index y from Fin.ext he)
    have hj := finProdFinEquiv.injective (Prod.mk.inj hh).1
    exact hoff ⟨(Prod.mk.inj hj).2.symm, (Prod.mk.inj hh).2.symm, (Prod.mk.inj hj).1.symm⟩
  have hn : ((index x).val : ℤ) - (index y).val ≠ 0 :=
    sub_ne_zero.mpr (by exact_mod_cast hne)
  rw [reading_response _ _ _ _ _ _ _ (div_pos Real.two_pi_pos hl), line_total, line_total]
  rw [← sub_mul]
  have h := one_period hl _ hn
  push_cast at h
  rw [h, norm_zero]

/-- The line construction occupies an interval of width (n³ - 1) log p.
Together with the period this gives a length-bandwidth product 2π(n³ - 1). -/
theorem line_band (p : Nat.Primes) (x : Triple n) :
    frequency (total (line p ((n : ℤ)^2)) (line p n) (line p 1) x) ∈
      Icc 0 (0 + (↑(n^3 - 1 : ℕ) : ℝ) * Real.log (p.val : ℝ)) := by
  rw [line_total, zero_add]
  have hl : 0 < Real.log (p.val : ℝ) :=
    Real.log_pos (by exact_mod_cast p.property.one_lt)
  have hi : (index x).val < n^3 := by
    simp [pow_succ]
  exact ⟨by positivity, mul_le_mul_of_nonneg_right
    (by exact_mod_cast (by omega : (index x).val ≤ n^3 - 1)) hl.le⟩

theorem wire_one (a c d : Edge n) (hT : 0 < T)
    (h : a.2 = c.1 ∧ c.2 = d.1 ∧ d.2 = a.1) :
    reading b u v w a c d T = 1 := by
  rw [reading_response _ _ _ _ _ _ _ hT, h.1, h.2.1, h.2.2, sub_self]
  have hp : (foldIntegral s b T : ℂ) ≠ 0 := by exact_mod_cast (mass_pos b hT).ne'
  simp only [response, mul_zero, Complex.ofReal_zero, zero_mul, Complex.exp_zero,
    mul_one, intervalIntegral.integral_ofReal]
  exact div_self hp

/-- Orthogonality on a finite interval forces an integer cycle count. -/
theorem uniform_cycles (ω : ℝ) (hT : 0 < T)
    (hr : ‖response (uniform ∅) ω T‖ ≤ 0) :
    ∃ j : ℤ, j ≠ 0 ∧ ω * T = j * (2 * Real.pi) := by
  have hn : ω ≠ 0 := by
    intro he
    have h := necessary (uniform ∅) ω hT le_rfl zero_lt_one hr
    rw [he, abs_zero, mul_zero, Real.arccos_zero] at h
    linarith [Real.pi_pos]
  let c := Complex.I * (ω : ℂ)
  have hc : c ≠ 0 := mul_ne_zero Complex.I_ne_zero (by exact_mod_cast hn)
  have hz : response (uniform ∅) ω T = 0 := norm_le_zero_iff.mp hr
  have hm : (foldIntegral ∅ (uniform ∅) T : ℂ) ≠ 0 := by
    exact_mod_cast (mass_pos (uniform ∅) hT).ne'
  have e (t : ℝ) :
      (weight ∅ (uniform ∅) t : ℂ) * Complex.exp (↑(t * ω) * Complex.I) =
        Complex.exp (c * t) := by
    simp only [weight, uniform, ContinuousMap.const_apply, Complex.ofReal_one, one_mul]
    unfold c
    push_cast
    ring_nf
  unfold response at hz
  simp_rw [e] at hz
  rw [div_eq_zero_iff, or_iff_left hm, integral_exp_mul_complex hc,
    div_eq_zero_iff, or_iff_left hc, sub_eq_zero, Complex.ofReal_zero, mul_zero, Complex.exp_zero] at hz
  obtain ⟨j, hj⟩ := Complex.exp_eq_one_iff.mp hz
  have he : ω * T = j * (2 * Real.pi) := by
    simpa [c, Complex.mul_im, Complex.mul_re] using congrArg Complex.im hj
  have hj0 : j ≠ 0 := by
    intro h0
    rw [h0, Int.cast_zero, zero_mul] at he
    exact mul_ne_zero hn hT.ne' he
  exact ⟨j, hj0, he⟩

/-- A uniform clock needs at least one full turn to kill a mode. -/
theorem uniform_turn (ω : ℝ) (hT : 0 < T)
    (hr : ‖response (uniform ∅) ω T‖ ≤ 0) : 2 * Real.pi ≤ T * |ω| := by
  obtain ⟨j, hj0, he⟩ := uniform_cycles ω hT hr
  have hj1 : (1 : ℝ) ≤ |(j : ℝ)| := by
    exact_mod_cast (show 1 ≤ |j| from by have := abs_pos.mpr hj0; omega)
  rw [mul_comm T, ← abs_of_pos hT, ← abs_mul, he, abs_mul, abs_of_pos Real.two_pi_pos]
  exact le_mul_of_one_le_left Real.two_pi_pos.le hj1

/-- At a finite exact uniform window all killed modes have commensurate
frequencies. A prime appearing in just one of two modes rules this out. -/
theorem support_inclusion (x y : Mode) (hT : 0 < T)
    (hx : ‖response (uniform ∅) (frequency x) T‖ ≤ 0)
    (hy : ‖response (uniform ∅) (frequency y) T‖ ≤ 0)
    (p : Nat.Primes) (hp : y p = 0) : x p = 0 := by
  obtain ⟨j, _, he⟩ := uniform_cycles _ hT hx
  obtain ⟨k, hk, hf⟩ := uniform_cycles _ hT hy
  have eq : k • x = j • y := by
    apply frequency_injective
    simp only [frequency, CombinationTones.integerCombinationTone_eq_linearCombination,
      map_zsmul, zsmul_eq_mul]
    rw [← CombinationTones.integerCombinationTone_eq_linearCombination,
      ← CombinationTones.integerCombinationTone_eq_linearCombination]
    change (k : ℝ) * frequency x = (j : ℝ) * frequency y
    apply mul_right_cancel₀ hT.ne'
    rw [mul_assoc, mul_assoc, he, hf]
    ring
  have h := DFunLike.congr_fun eq p
  simpa [Finsupp.smul_apply, hp, zsmul_eq_mul, hk] using h

/-- One prime changing with the first label and unchanged with the second
suffices to rule out finite exact uniform observation. -/
theorem independent_obstruction (hT : 0 < T) {i j : Fin n} (hij : i ≠ j)
    (p : Nat.Primes) (hu : u i p ≠ u j p) (hv : v i p = v j p) :
    ¬ Resolved (uniform ∅) u v w T 0 := by
  intro hr
  have h₁ := hr (i,i) (i,i) (i,j) (fun e => hij e.2.2.symm)
  have h₂ := hr (i,j) (i,i) (i,i) (fun e => hij e.1.symm)
  rw [reading_response _ _ _ _ _ _ _ hT, ← frequency_sub] at h₁ h₂
  simp only [total, add_sub_add_right_eq_sub, add_sub_add_left_eq_sub] at h₁ h₂
  exact hu (sub_eq_zero.mp (show u i p - u j p = 0 from
    support_inclusion (u i - u j) (v i - v j) hT h₁ h₂ p (by simp [hv])))

/-- Uniform exact resolution costs at least 2π times the number of gaps.
This holds for every placement of the tones in the band. -/
theorem uniform_bound (hn : 2 ≤ n) (hT : 0 < T)
    (hr : Resolved (uniform ∅) u v w T 0) {A B : ℝ}
    (band : ∀ x : Triple n, frequency (total u v w x) ∈ Icc A (A+B)) :
    2 * Real.pi * (↑(n^3 - 1 : ℕ) : ℝ) ≤ T * B := by
  apply packing u v w hn hT band
  rintro ⟨i,j,k⟩ ⟨r,l,m⟩ hne
  have off : ¬(l = j ∧ m = k ∧ r = i) := by
    rintro ⟨rfl, rfl, rfl⟩
    exact hne rfl
  have H := hr (i,l) (j,m) (k,r) off
  rw [reading_response _ _ _ _ _ _ _ hT] at H
  exact uniform_turn _ hT H

/-- A single prime and the three radix positions attain the uniform bound. -/
theorem uniform_optimum (p : Nat.Primes) (n : ℕ) :
    ∃ (u v w : Fin n → Mode) (T B : ℝ), 0 < T ∧
      (∀ x : Triple n, frequency (total u v w x) ∈ Icc 0 (0+B)) ∧
      Resolved (uniform ∅) u v w T 0 ∧
      T * B = 2 * Real.pi * (↑(n^3 - 1 : ℕ) : ℝ) := by
  have hl : 0 < Real.log (p.val : ℝ) :=
    Real.log_pos (by exact_mod_cast p.property.one_lt)
  refine ⟨line p ((n : ℤ)^2), line p n, line p 1, 2 * Real.pi / Real.log (p.val : ℝ),
    (↑(n^3 - 1 : ℕ) : ℝ) * Real.log (p.val : ℝ), div_pos Real.two_pi_pos hl,
    line_band p, line_resolved p n, ?_⟩
  field_simp

end
end Unification.FoldWindow

#print axioms Unification.FoldWindow.mass_pos
#print axioms Unification.FoldWindow.arc_bound
#print axioms Unification.FoldWindow.necessary
#print axioms Unification.FoldWindow.reading_response
#print axioms Unification.FoldWindow.pair_bound
#print axioms Unification.FoldWindow.packing
#print axioms Unification.FoldWindow.window_bound
#print axioms Unification.FoldWindow.exact_window_bound
#print axioms Unification.FoldWindow.one_period
#print axioms Unification.FoldWindow.line_frequency
#print axioms Unification.FoldWindow.line_total
#print axioms Unification.FoldWindow.line_resolved
#print axioms Unification.FoldWindow.line_band
#print axioms Unification.FoldWindow.wire_one
#print axioms Unification.FoldWindow.uniform_cycles
#print axioms Unification.FoldWindow.uniform_turn
#print axioms Unification.FoldWindow.support_inclusion
#print axioms Unification.FoldWindow.independent_obstruction
#print axioms Unification.FoldWindow.uniform_bound
#print axioms Unification.FoldWindow.uniform_optimum
