-- SPDX-License-Identifier: Apache-2.0
import Unification.OmegaUpper
import Unification.PrimeDuality
import Unification.TripodRecord

/-! The three independent blocks in todd866/nine-fourths#415.
The exact rank and change of scalars are unconditional given the stated wiring.
The equality in measured_nine_fourths takes a real lower bound.
HaarTriangleClosed supplies it using OmegaNetworks. -/
noncomputable section
open MeasureTheory
namespace Unification.HaarTriangle
open TimeInfiniteD PrimeDuality TripodRecord

variable {n : ℕ}
abbrev Edge (n : ℕ) := Fin n × Fin n

/-- Three characters and their conjugates on one prime torus. -/
def primeMean (u v w : Fin n → Nat.Primes →₀ ℤ) (a b c : Edge n) : ℂ :=
  ∫ x, ((primeChar (u a.1) x : ℂ) * starRingEnd ℂ (primeChar (v a.2) x)) *
    ((primeChar (v b.1) x : ℂ) * starRingEnd ℂ (primeChar (w b.2) x)) *
    ((primeChar (w c.1) x : ℂ) * starRingEnd ℂ (primeChar (u c.2) x)) ∂primeHaar

/-- Haar averaging keeps all collisions, even when some labels differ. -/
theorem primeMean_eq (u v w : Fin n → Nat.Primes →₀ ℤ) (a b c : Edge n) :
    primeMean u v w a b c =
      if u a.1 + v b.1 + w c.1 = u c.2 + v a.2 + w b.2 then 1 else 0 := by
  have h := haar_orthonormal (u a.1 + v b.1 + w c.1) (u c.2 + v a.2 + w b.2)
  simp only [primeChar_add, Pi.mul_apply, Circle.coe_mul, map_mul] at h
  unfold primeMean
  refine Eq.trans ?_ h
  apply integral_congr_ae
  filter_upwards with x
  ring

/-- The triangle is obtained exactly when the sum of the three frequencies
determines all three labels. This does not require disjoint prime supports. -/
theorem prime_triangle_iff (u v w : Fin n → Nat.Primes →₀ ℤ) :
    (∀ a b c, primeMean u v w a b c = triangleWireTensor n a b c) ↔
      Function.Injective (fun p : Fin n × Fin n × Fin n =>
        u p.1 + v p.2.1 + w p.2.2) := by
  constructor
  · intro h
    rintro ⟨i, j, k⟩ ⟨r, s, t⟩ e
    change u i + v j + w k = u r + v s + w t at e
    have he := h (i, s) (j, t) (k, r)
    simp only [primeMean_eq, triangleWireTensor, e, ite_true] at he
    split_ifs at he with hmatch
    · exact Prod.ext hmatch.2.2.symm (Prod.ext hmatch.1.symm hmatch.2.1.symm)
    · exact absurd he one_ne_zero
  · intro hinj a b c
    have he : u a.1 + v b.1 + w c.1 = u c.2 + v a.2 + w b.2 ↔
        a.2 = b.1 ∧ b.2 = c.1 ∧ c.2 = a.1 := by
      constructor
      · intro e
        have t : (a.1, b.1, c.1) = (c.2, a.2, b.2) := @hinj (a.1, b.1, c.1) (c.2, a.2, b.2) e
        simp only [Prod.mk.injEq] at t
        exact ⟨t.2.1.symm, t.2.2.symm, t.1.symm⟩
      · rintro ⟨h₁, h₂, h₃⟩
        rw [h₁, h₂, h₃]
    simp only [primeMean_eq, he, triangleWireTensor]

/-- Sharing the first two families creates a collision by exchanging the labels.
This also applies when the shared family consists of distinct characters. -/
theorem shared_fails (u w : Fin n → Nat.Primes →₀ ℤ) (i j : Fin n) (hij : i ≠ j) :
    ¬ ∀ a b c, primeMean u u w a b c = triangleWireTensor n a b c := by
  intro h
  have hi := (prime_triangle_iff u u w).mp h
  have e : (i, j, i) = (j, i, i) :=
    @hi (i, j, i) (j, i, i)
      (congrArg (fun z => z + w i) (add_comm (u i) (u j)))
  exact hij (congrArg Prod.fst e)

/-- One prime suffices if the frequency labels occupy different digit positions.
For n ≥ 2 the three families share a coordinate, yet their sums encode all labels. -/
theorem one_prime (p : Nat.Primes) (a b c : Edge n) :
    primeMean (fun i => Finsupp.single p ((n : ℤ)^2 * i.val))
      (fun j => Finsupp.single p ((n : ℤ) * j.val))
      (fun k => Finsupp.single p (k.val : ℤ)) a b c = triangleWireTensor n a b c := by
  refine (prime_triangle_iff (n := n)
     (fun i => Finsupp.single p ((n : ℤ)^2 * i.val))
     (fun j => Finsupp.single p ((n : ℤ) * j.val))
     (fun k => Finsupp.single p (k.val : ℤ))).mpr ?_ a b c
  rintro ⟨i, j, k⟩ ⟨r, s, t⟩ he
  have h := DFunLike.congr_fun he p
  simp only [Finsupp.add_apply, Finsupp.single_eq_same] at h
  have hd : finProdFinEquiv (finProdFinEquiv (i, j), k) =
      finProdFinEquiv (finProdFinEquiv (r, s), t) := by
    apply Fin.ext
    change k.val + n * (j.val + n * i.val) = t.val + n * (s.val + n * r.val)
    zify
    linear_combination h
  obtain ⟨hij, rfl⟩ := Prod.mk.inj (finProdFinEquiv.injective hd)
  obtain ⟨rfl, rfl⟩ := Prod.mk.inj (finProdFinEquiv.injective hij)
  rfl

/-- A distinct prime for each tagged label suffices for unique frequency sums. -/
theorem coordinate_injective (p : Fin 3 × Fin n ↪ Nat.Primes) :
    Function.Injective (fun t : Fin n × Fin n × Fin n =>
      Finsupp.single (p (0,t.1)) (1 : ℤ) + Finsupp.single (p (1,t.2.1)) 1 +
        Finsupp.single (p (2,t.2.2)) 1) := by
  rintro ⟨i,j,k⟩ ⟨r,s,t⟩ e
  have a := DFunLike.congr_fun e (p (0,i))
  have b := DFunLike.congr_fun e (p (1,j))
  have c := DFunLike.congr_fun e (p (2,k))
  simp [Finsupp.single_apply, EmbeddingLike.apply_eq_iff_eq] at a b c
  grind

/-- Pairwise orthogonality with unit norms, in the integral convention. -/
def Normal {X : Type} [MeasurableSpace X] (μ : Measure X) (f : Fin n → X → ℂ) :=
  ∀ i j, (∫ x, f i x * starRingEnd ℂ (f j x) ∂μ) = if i = j then 1 else 0

theorem product_triangle {X Y Z : Type} [MeasurableSpace X] [MeasurableSpace Y]
    [MeasurableSpace Z] {μ : Measure X} {ν : Measure Y} {ρ : Measure Z}
    [IsProbabilityMeasure μ] [IsProbabilityMeasure ν] [IsProbabilityMeasure ρ]
    {u : Fin n → X → ℂ} {v : Fin n → Y → ℂ} {w : Fin n → Z → ℂ}
    (hu : Normal μ u) (hv : Normal ν v) (hw : Normal ρ w) (a b c : Edge n) :
    (∫ p : X × Y × Z, (u a.1 p.1 * starRingEnd ℂ (v a.2 p.2.1)) *
      (v b.1 p.2.1 * starRingEnd ℂ (w b.2 p.2.2)) *
      (w c.1 p.2.2 * starRingEnd ℂ (u c.2 p.1)) ∂(μ.prod (ν.prod ρ))) =
      triangleWireTensor n a b c := by
  let f := fun x => u a.1 x * starRingEnd ℂ (u c.2 x)
  let g := fun y => v b.1 y * starRingEnd ℂ (v a.2 y)
  let h := fun z => w c.1 z * starRingEnd ℂ (w b.2 z)
  trans ∫ p : X × Y × Z, f p.1 * (g p.2.1 * h p.2.2) ∂(μ.prod (ν.prod ρ))
  · apply integral_congr_ae
    filter_upwards with p
    dsimp [f, g, h]
    ring
  rw [integral_prod_mul f (fun p : Y × Z => g p.1 * h p.2), integral_prod_mul g h]
  dsimp [f, g, h]
  rw [hu, hv, hw]
  unfold triangleWireTensor
  split_ifs <;> norm_num <;> grind

/-- Index the nonzero entries by the three free labels. -/
def supportEquiv (n : ℕ) : (Fin n × Fin n × Fin n) ≃
    {p : Edge n × Edge n × Edge n // triangleWireTensor n p.1 p.2.1 p.2.2 ≠ 0} where
  toFun p := ⟨((p.1,p.2.1),(p.2.1,p.2.2),(p.2.2,p.1)), by simp [triangleWireTensor]⟩
  invFun p := (p.val.1.1,p.val.2.1.1,p.val.2.2.1)
  left_inv _ := rfl
  right_inv := by
    rintro ⟨⟨⟨i,j⟩,⟨r,k⟩,⟨s,t⟩⟩, h⟩
    simp [triangleWireTensor] at h
    obtain ⟨rfl,rfl,rfl⟩ := h
    rfl

theorem support_card (n : ℕ) :
    Fintype.card {p : Edge n × Edge n × Edge n //
      triangleWireTensor n p.1 p.2.1 p.2.2 ≠ 0} = n^3 := by
  rw [← Fintype.card_congr (supportEquiv n)]
  simp [pow_succ, mul_assoc]

def flatten (T : Edge n → Edge n → Edge n → ℂ) :
    Matrix (Edge n) (Edge n × Edge n) ℂ :=
  Matrix.of fun a bc => T a bc.1 bc.2

/-- Select the columns obtained by fixing the remaining free label. -/
theorem flat_rank (k : Fin n) : (flatten (triangleWireTensor n)).rank = n^2 := by
  let pick := fun a : Edge n => ((a.2,k),(k,a.1))
  have minor : (flatten (triangleWireTensor n)).submatrix id pick = 1 := by
    ext i j
    simp only [Matrix.submatrix_apply, flatten, Matrix.of_apply, triangleWireTensor,
      pick, id_eq, Matrix.one_apply]
    split_ifs <;> grind
  apply le_antisymm
  · simpa [Edge, sq] using Matrix.rank_le_card_height (flatten (triangleWireTensor n))
  · have h := Matrix.rank_submatrix_le (flatten (triangleWireTensor n)) id pick
    rw [minor, Matrix.rank_one] at h
    simpa [Edge, sq] using h

theorem all_ranks (k : Fin n) (T : Edge n → Edge n → Edge n → ℂ)
    (h : ∀ a b c, T a b c = triangleWireTensor n a b c) :
    (flatten T).rank = n^2 ∧
    (flatten (fun b c a => T a b c)).rank = n^2 ∧
    (flatten (fun c a b => T a b c)).rank = n^2 := by
  have h₁ : (fun b c a => T a b c) = triangleWireTensor n := by
    funext b c a
    rw [h]
    simp [triangleWireTensor, and_assoc, and_comm]
  have h₂ : (fun c a b => T a b c) = triangleWireTensor n := by
    funext c a b
    rw [h]
    simp [triangleWireTensor, and_left_comm, and_comm]
  rw [h₁, h₂, show T = triangleWireTensor n from funext fun a =>
    funext fun b => funext fun c => h a b c]
  exact ⟨flat_rank k, flat_rank k, flat_rank k⟩

#print axioms primeMean_eq
#print axioms prime_triangle_iff
#print axioms shared_fails
#print axioms one_prime
#print axioms coordinate_injective
#print axioms product_triangle
#print axioms supportEquiv
#print axioms support_card
#print axioms flat_rank
#print axioms all_ranks

open Vendor.PaperLib.PiTensorProduct OmegaUpper

/-- Uncurry with the third leg ordered (k,i), as in matMulTensor. -/
def coeff (T : Edge n → Edge n → Edge n → ℂ) (p : Edge n × Edge n × Edge n) :=
  T p.1 p.2.1 p.2.2

/-- Exact tensor rank, without taking real parts or changing the base field. -/
theorem exact_rank (T : Edge n → Edge n → Edge n → ℂ)
    (h : ∀ a b c, T a b c = triangleWireTensor n a b c) :
    triRank ℂ (coeff T) = Whole.separatedRank ℂ n := by
  have he : coeff T = matMulTensor ℂ n n n := funext fun p => h p.1 p.2.1 p.2.2
  rw [he, triRank_matMulTensor_eq_separatedRank]

/-- Three real products suffice for the real part of one complex triple product. -/
theorem real_rank_le (n : ℕ) : Whole.separatedRank ℝ n ≤ 3 * Whole.separatedRank ℂ n := by
  rw [← triRank_matMulTensor_eq_separatedRank, ← triRank_matMulTensor_eq_separatedRank]
  let r := triRank ℂ (matMulTensor ℂ n n n)
  obtain ⟨u, v, w, h⟩ := hasTriRankAtMost_triRank ℂ (matMulTensor ℂ n n n)
  let e : Fin r × Fin 3 ≃ Fin (3 * r) := (Equiv.prodComm _ _).trans finProdFinEquiv
  let f := fun z : ℂ => ![z.re, z.im, z.re + z.im]
  let g := fun z : ℂ => ![z.re + z.im, z.im - z.re, -z.im]
  apply (triRank_le_iff ℝ).mpr
  refine ⟨fun i a => f (u (e.symm i).1 a) (e.symm i).2,
    fun i b => f (v (e.symm i).1 b) (e.symm i).2,
    fun i c => g (w (e.symm i).1 c) (e.symm i).2, ?_⟩
  intro a b c
  have he : matMulTensor ℝ n n n (a,b,c) = (matMulTensor ℂ n n n (a,b,c)).re := by
    unfold matMulTensor
    split <;> simp
  rw [he, h, Complex.re_sum, ← Equiv.sum_comp e, Fintype.sum_prod_type]
  refine Finset.sum_congr rfl fun i _ => ?_
  simp [Fin.sum_univ_three, f, g, Complex.mul_re, Complex.mul_im]
  ring

theorem complex_rank_le (n : ℕ) : Whole.separatedRank ℂ n ≤ Whole.separatedRank ℝ n := by
  rw [← triRank_matMulTensor_eq_separatedRank, ← triRank_matMulTensor_eq_separatedRank]
  obtain ⟨u, v, w, h⟩ := hasTriRankAtMost_triRank ℝ (matMulTensor ℝ n n n)
  apply (triRank_le_iff ℂ).mpr
  refine ⟨fun i a => u i a, fun i b => v i b, fun i c => w i c, ?_⟩
  intro a b c
  have he : matMulTensor ℂ n n n (a,b,c) = (matMulTensor ℝ n n n (a,b,c) : ℂ) := by
    unfold matMulTensor
    split <;> simp
  rw [he, h, Complex.ofReal_sum]
  simp only [Complex.ofReal_mul]

/-- Constant factors disappear for admissible exponents. -/
theorem admissible_iff (τ : ℝ) :
    AdmissibleRankExponent ℂ τ ↔ AdmissibleRankExponent ℝ τ := by
  constructor
  · intro h ε hε
    obtain ⟨C, hC, hb⟩ := h ε hε
    refine ⟨3 * C, by positivity, fun n hn => ?_⟩
    have hr : (Whole.separatedRank ℝ n : ℝ) ≤ 3 * (Whole.separatedRank ℂ n : ℝ) := by
      exact_mod_cast real_rank_le n
    rw [mul_assoc]
    exact hr.trans (mul_le_mul_of_nonneg_left (hb n hn) (by norm_num))
  · intro h ε hε
    obtain ⟨C, hC, hb⟩ := h ε hε
    exact ⟨C, hC, fun n hn => (Nat.cast_le.mpr (complex_rank_le n)).trans (hb n hn)⟩

theorem omega_eq : separatedOmega ℂ = separatedOmega ℝ := by
  unfold separatedOmega
  exact congrArg sInf (Set.ext fun τ => admissible_iff τ)

/-- The actual family of measured coefficients, with the repository's ε convention. -/
def measuredOmega (T : ∀ n, Edge n → Edge n → Edge n → ℂ) : ℝ :=
  sInf {τ : ℝ | ∀ ε : ℝ, 0 < ε → ∃ C : ℝ, 0 < C ∧ ∀ n : ℕ, 1 ≤ n →
    (triRank ℂ (coeff (T n)) : ℝ) ≤ C * (n : ℝ) ^ (τ + ε)}

theorem measured_eq (T : ∀ n, Edge n → Edge n → Edge n → ℂ)
    (h : ∀ n a b c, T n a b c = triangleWireTensor n a b c) :
    measuredOmega T = separatedOmega ℝ := by
  rw [← omega_eq]
  unfold measuredOmega separatedOmega AdmissibleRankExponent
  simp_rw [fun n => exact_rank (T n) (h n)]

/-- The matching lower bound is supplied in the real, separated-rank convention. -/
theorem measured_nine_fourths (T : ∀ n, Edge n → Edge n → Edge n → ℂ)
    (h : ∀ n a b c, T n a b c = triangleWireTensor n a b c)
    (lower : RootNineFourths.ExternalOmegaNineFourths) :
    measuredOmega T = (9 : ℝ) / 4 := by
  rw [measured_eq T h]
  exact (externalOmegaNineFourths_implies_omega_eq_nine_fourths lower).1

/-- Choose distinct primes without requiring a family of embeddings as input. -/
def labels (n : ℕ) : Fin 3 × Fin n ↪ Nat.Primes :=
  (finProdFinEquiv.toEmbedding.trans ⟨Fin.val, Fin.val_injective⟩).trans
    (Infinite.natEmbedding Nat.Primes)

def mode (n : ℕ) (block : Fin 3) (i : Fin n) : Nat.Primes →₀ ℤ :=
  Finsupp.single (labels n (block, i)) 1

def measured (n : ℕ) (a b c : Edge n) : ℂ :=
  primeMean (mode n 0) (mode n 1) (mode n 2) a b c

theorem measured_triangle (n : ℕ) (a b c : Edge n) :
    measured n a b c = triangleWireTensor n a b c :=
  (prime_triangle_iff (mode n 0) (mode n 1) (mode n 2)).mpr (coordinate_injective (labels n)) a b c

/-- No external lower bound enters the identity or the upper bound. -/
theorem haar_cost :
    (∀ n, triRank ℂ (coeff (measured n)) = Whole.separatedRank ℂ n) ∧
    measuredOmega measured = separatedOmega ℝ ∧
    measuredOmega measured ≤ (9 : ℝ) / 4 := by
  refine ⟨fun n => exact_rank _ (measured_triangle n), measured_eq _ measured_triangle, ?_⟩
  rw [measured_eq _ measured_triangle]
  exact separatedOmega_le_nine_fourths ℝ

#print axioms measured_triangle
#print axioms haar_cost

#print axioms exact_rank
#print axioms real_rank_le
#print axioms complex_rank_le
#print axioms admissible_iff
#print axioms omega_eq
#print axioms measured_eq
#print axioms measured_nine_fourths

end Unification.HaarTriangle
