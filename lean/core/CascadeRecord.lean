-- SPDX-License-Identifier: Apache-2.0
/-!
# Exact moment certificates for a heterogeneous cutoff

The list represents a finite collection of nonnegative integer cutoff ratios
after clearing a common denominator. Repeating entries represents rational
fractions. All comparisons are between unnormalised sums. The fourth moment
is the flux budget in the companion model, the third measures adaptive
resolution and the fifth enters the local turnover count.

This file proves moment inequalities and equality certificates. The choice
of physical readout and the comparison with matrix rank are separate.
-/

namespace AdaptiveCutoff

/-- A finite sum over the sample list, including repetitions. -/
def total (f : Int → Int) : List Int → Int
  | [] => 0
  | x :: xs => f x + total f xs

def moment (j : Nat) (xs : List Int) : Int := total (fun x => x^j) xs

private theorem square (x : Int) : 0 ≤ x^2 :=
  Int.pow_nonneg_of_even (by decide)

private theorem sum_nonneg (f : Int → Int) (xs : List Int)
    (h : ∀ x ∈ xs, 0 ≤ f x) : 0 ≤ total f xs := by
  induction xs with
  | nil => simp [total]
  | cons x xs ih =>
    rw [List.forall_mem_cons] at h
    exact Int.add_nonneg h.1 (ih h.2)

private theorem sum_zero (f : Int → Int) (xs : List Int)
    (h : ∀ x ∈ xs, 0 ≤ f x) :
    total f xs = 0 ↔ ∀ x ∈ xs, f x = 0 := by
  induction xs with
  | nil => simp [total]
  | cons x xs ih =>
    rw [List.forall_mem_cons] at h
    rw [total, List.forall_mem_cons, ← ih h.2]
    have hx := h.1
    have ht := sum_nonneg f xs h.2
    omega

/-- Weighted squared distance from the uniform cutoff h. -/
def defect (h x : Int) : Int :=
  (x-h)^2 * (3*x^2 + 2*(x*h) + h^2)

theorem stability (xs : List Int) (h : Int)
    (balance : moment 4 xs = h^4 * (xs.length : Int)) :
    total (defect h) xs = 4 * (h * (h^3 * (xs.length : Int) - moment 3 xs)) := by
  have expansion : total (defect h) xs =
      h^4 * (xs.length : Int) + 3 * moment 4 xs - 4 * (h * moment 3 xs) := by
    clear balance
    unfold moment
    induction xs with
    | nil => simp [total]
    | cons x xs ih =>
      simp only [total, List.length_cons, Int.natCast_succ, ih]
      unfold defect
      grind
  rw [expansion, balance]
  grind

private theorem weight_pos {h x : Int} (hh : 0 < h) (hx : 0 ≤ x) :
    0 < 3*x^2 + 2*(x*h) + h^2 := by
  have a := square x
  have b := Int.mul_nonneg hx (Int.le_of_lt hh)
  have c : 0 < h^2 := Int.pow_pos hh
  omega

/-- Fixed fourth moment bounds the third. Equality requires a uniform list. -/
theorem budget (xs : List Int) (h : Int) (hh : 0 < h)
    (hx : ∀ x ∈ xs, 0 ≤ x) (balance : moment 4 xs = h^4 * (xs.length : Int)) :
    moment 3 xs ≤ h^3 * (xs.length : Int) ∧
    (moment 3 xs = h^3 * (xs.length : Int) ↔ ∀ x ∈ xs, x = h) := by
  have hn : ∀ x ∈ xs, 0 ≤ defect h x := fun x hm =>
    Int.mul_nonneg (square (x-h)) (Int.le_of_lt (weight_pos hh (hx x hm)))
  have s := stability xs h balance
  have hpos := sum_nonneg _ _ hn
  rw [s] at hpos
  constructor
  · by_cases hc : moment 3 xs ≤ h^3 * (xs.length : Int)
    · exact hc
    · have hp : 0 < h * (moment 3 xs - h^3 * (xs.length : Int)) :=
        Int.mul_pos hh (by omega)
      have opposite : h * (moment 3 xs - h^3 * (xs.length : Int)) =
          -(h * (h^3 * (xs.length : Int) - moment 3 xs)) := by grind
      omega
  · constructor
    · intro he x hm
      rw [he] at s
      have hz : total (defect h) xs = 0 := by simpa using s
      have z := (sum_zero _ _ hn).mp hz x hm
      have hw := weight_pos hh (hx x hm)
      have hs : (x-h)^2 = 0 := (Int.mul_eq_zero.mp z).resolve_right (Int.ne_of_gt hw)
      simp [Int.pow_succ, Int.mul_eq_zero] at hs
      exact Int.eq_of_sub_eq_zero hs
    · intro he
      have hz : total (defect h) xs = 0 := (sum_zero _ _ hn).mpr (by
        intro x hm
        simp [defect, he x hm, Int.pow_succ])
      rw [s] at hz
      have hz' : h * (h^3 * (xs.length : Int) - moment 3 xs) = 0 := by omega
      have hsub := (Int.mul_eq_zero.mp hz').resolve_left (Int.ne_of_gt hh)
      omega

/-- Lower supporting polynomial for the fifth moment. -/
theorem lower_certificate (xs : List Int) (a b : Int) :
    total (fun x => x^3 * (a*x-b)^2) xs =
      a^2 * moment 5 xs - 2*a*b * moment 4 xs + b^2 * moment 3 xs := by
  unfold moment
  induction xs with
  | nil => simp [total]
  | cons x xs ih =>
    simp only [total, ih]
    grind

/-- The lower envelope is attained on lists with a single positive cutoff,
possibly together with zeros. -/
theorem lower_bound (xs : List Int) (hx : ∀ x ∈ xs, 0 ≤ x)
    (ha : 0 < moment 3 xs) : (moment 4 xs)^2 ≤ moment 3 xs * moment 5 xs := by
  have hn : ∀ x ∈ xs, 0 ≤ x^3 * (moment 3 xs*x - moment 4 xs)^2 := by
    intro x hm
    have hc : 0 ≤ x^3 := by
      rw [show x^3 = x^2*x by grind]
      exact Int.mul_nonneg (square x) (hx x hm)
    exact Int.mul_nonneg hc (square _)
  have hpos := sum_nonneg (fun x => x^3 * (moment 3 xs*x - moment 4 xs)^2) xs hn
  rw [lower_certificate] at hpos
  by_cases h : (moment 4 xs)^2 ≤ moment 3 xs * moment 5 xs
  · exact h
  · have hp : 0 < moment 3 xs * ((moment 4 xs)^2 - moment 3 xs * moment 5 xs) :=
      Int.mul_pos ha (by omega)
    have iden :
        moment 3 xs * ((moment 4 xs)^2 - moment 3 xs * moment 5 xs) =
        -((moment 3 xs)^2 * moment 5 xs - 2*(moment 3 xs)*(moment 4 xs) * moment 4 xs +
          (moment 4 xs)^2 * moment 3 xs) := by grind
    omega

/-- Upper supporting polynomial at q and the speed cap b. -/
def gap (b q x : Int) : Int :=
  (b-x)*(x-q)^2 * ((q^2+2*(q*b)+3*b^2)*x^2 + b*q*(q+2*b)*x + b^2*q^2)

theorem upper_certificate (xs : List Int) (b q : Int) :
    total (gap b q) xs =
      b^3*q^4*(xs.length : Int) -
      (4*b^3*q+3*b^2*q^2+2*b*q^3+q^4) * moment 3 xs +
      (3*b^3+6*b^2*q+4*b*q^2+2*q^3) * moment 4 xs -
      (q^2+2*(q*b)+3*b^2) * moment 5 xs := by
  unfold moment
  induction xs with
  | nil => simp [total]
  | cons x xs ih =>
    simp only [total, List.length_cons, Int.natCast_succ, ih]
    unfold gap
    grind

/-- Each supporting plane bounds the turnover moment from above. -/
theorem upper_bound (xs : List Int) (b q : Int) (hb : 0 ≤ b) (hq : 0 ≤ q)
    (hx : ∀ x ∈ xs, 0 ≤ x ∧ x ≤ b) :
    (q^2+2*(q*b)+3*b^2) * moment 5 xs ≤
      b^3*q^4*(xs.length : Int) -
      (4*b^3*q+3*b^2*q^2+2*b*q^3+q^4) * moment 3 xs +
      (3*b^3+6*b^2*q+4*b*q^2+2*q^3) * moment 4 xs := by
  have hpos : 0 ≤ total (gap b q) xs := by
    apply sum_nonneg
    intro x hm
    obtain ⟨h₁,h₂⟩ := hx x hm
    have h3 := Int.mul_nonneg hq hb
    have h4 := square q
    have h5 := square b
    have hd : 0 ≤ q^2+2*(q*b)+3*b^2 := by omega
    have he : 0 ≤ q+2*b := by omega
    exact Int.mul_nonneg (Int.mul_nonneg (Int.sub_nonneg.mpr h₂) (square _))
      (Int.add_nonneg (Int.add_nonneg (Int.mul_nonneg hd (square x))
        (Int.mul_nonneg (Int.mul_nonneg (Int.mul_nonneg hb hq) he) h₁))
        (Int.mul_nonneg h5 h4))
  rw [upper_certificate] at hpos
  omega

/-- The upper bound is attained on the two-point support q,b. -/
theorem upper_attained (xs : List Int) (b q : Int)
    (hx : ∀ x ∈ xs, x = q ∨ x = b) : total (gap b q) xs = 0 := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    rw [List.forall_mem_cons] at hx
    rw [total, ih hx.2]
    rcases hx.1 with e | e <;> simp [gap, e, Int.pow_succ]

end AdaptiveCutoff

#print axioms AdaptiveCutoff.stability
#print axioms AdaptiveCutoff.budget
#print axioms AdaptiveCutoff.lower_certificate
#print axioms AdaptiveCutoff.lower_bound
#print axioms AdaptiveCutoff.upper_certificate
#print axioms AdaptiveCutoff.upper_bound
#print axioms AdaptiveCutoff.upper_attained
