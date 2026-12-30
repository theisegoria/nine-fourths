-- SPDX-License-Identifier: Apache-2.0
/-!
# Sharp finite error budget for a matched transfer experiment

MATCHED_FLUX.md gives an orthogonal expansion of the part of the
target invisible to affine predictors. This file proves the scalar
allocation theorem applied to that expansion. Frequencies in the
first list carry weights at least the threshold and those in the
second list carry weights at most the threshold. With a budget of
one full projection per entry in the first list, even fractional
allocations cannot improve on keeping that entire list.

The weights and allocations here are nonnegative integers with a
common allocation scale. The proof covers rational allocations by
clearing denominators. The extension by continuity, the projection
bounds, the Fourier construction and the PDE are separate arguments.
-/

namespace MatchedFlux

/-- The mixed sign coefficient kills every constant and single-sign
component. The order is (++), (+-), (-+), (--). -/
def mixed (a b c d : Int) : Int := a - b - c + d

theorem sign_component (w u v z : Int) :
    mixed (w+u+v+z) (w+u-v-z) (w-u+v-z) (w-u-v+z) = 4*z := by
  unfold mixed
  omega

/-- The third component of the curl removes the pressure term.
A horizontal velocity (y,x) acquires a common longitudinal correction.
The factor a clears the denominator of that correction. -/
theorem curl (x y a b : Int) :
    x*(a*x-b*y) - y*(a*y-b*x) = a*(x^2-y^2) := by grind

/-- In the two hidden packets the curl has a uniform positive gap. -/
theorem gap (x y m : Nat) (hx : 50*m ≤ x) (hy : y ≤ 20*m) :
    2100*m^2 + y^2 ≤ x^2 := by
  calc
    _ ≤ 2100*m^2 + (20*m)^2 :=
      Nat.add_le_add_left (Nat.pow_le_pow_left hy 2) _
    _ = (50*m)^2 := by grind
    _ ≤ x^2 := Nat.pow_le_pow_left hx 2

/-- Squared feature norm and scaled projection of its unit direction. -/
structure Entry where
  weight : Nat
  used : Nat

def total : List Entry → (Entry → Nat) → Nat
  | [], _ => 0
  | x :: xs, f => f x + total xs f

def loss (h : Nat) (x : Entry) : Nat := x.weight * (h - x.used)

private theorem join (xs ys : List Entry) (f : Entry → Nat) :
    total (xs ++ ys) f = total xs f + total ys f := by
  induction xs with
  | nil => simp [total]
  | cons x xs ih => simp only [List.cons_append, total, ih, Nat.add_assoc]

private theorem front_bound (xs : List Entry) (h t : Nat)
    (ok : ∀ x ∈ xs, x.used ≤ h ∧ t ≤ x.weight) :
    t * (xs.length * h) ≤ t * total xs Entry.used + total xs (loss h) := by
  induction xs with
  | nil => simp [total]
  | cons x xs ih =>
    rw [List.forall_mem_cons] at ok
    have a : t * h ≤ t * x.used + loss h x := by
      calc
        t * h = t * (x.used + (h - x.used)) := by
          have e : x.used + (h - x.used) = h := by have := ok.1.1; omega
          rw [e]
        _ = t * x.used + t * (h - x.used) := Nat.mul_add _ _ _
        _ ≤ _ := Nat.add_le_add_left (Nat.mul_le_mul_right _ ok.1.2) _
    have b := ih ok.2
    simp only [List.length_cons, total, Nat.add_mul, Nat.one_mul, Nat.mul_add]
    omega

private theorem back_bound (xs : List Entry) (h t : Nat)
    (ok : ∀ x ∈ xs, x.used ≤ h ∧ x.weight ≤ t) :
    total xs Entry.weight * h ≤ t * total xs Entry.used + total xs (loss h) := by
  induction xs with
  | nil => simp [total]
  | cons x xs ih =>
    rw [List.forall_mem_cons] at ok
    have a : x.weight * h ≤ t * x.used + loss h x := by
      calc
        _ = x.weight * (x.used + (h - x.used)) := by
          have e : x.used + (h - x.used) = h := by have := ok.1.1; omega
          rw [e]
        _ = x.weight * x.used + x.weight * (h - x.used) := Nat.mul_add _ _ _
        _ ≤ _ := Nat.add_le_add (Nat.mul_le_mul_right _ ok.1.2) (Nat.le_refl _)
    have b := ih ok.2
    simp only [total, Nat.add_mul, Nat.mul_add]
    omega

/-- A projection budget corresponding to the front length must lose
at least the total weight of the back, scaled by h. No ordering inside
either list and no strict separation at the threshold are required. -/
theorem tail_bound (front back : List Entry) (h t : Nat)
    (major : ∀ x ∈ front, x.used ≤ h ∧ t ≤ x.weight)
    (minor : ∀ x ∈ back, x.used ≤ h ∧ x.weight ≤ t)
    (budget : total (front ++ back) Entry.used ≤ front.length * h) :
    total back Entry.weight * h ≤ total (front ++ back) (loss h) := by
  have a := front_bound front h t major
  have b := back_bound back h t minor
  rw [join] at budget
  have c := Nat.mul_le_mul_left t budget
  rw [Nat.mul_add] at c
  rw [join]
  omega

def allocate (xs : List Entry) (h : Nat) : List Entry :=
  xs.map (fun x => { x with used := h })

private theorem kept (xs : List Entry) (h : Nat) :
    total (allocate xs h) Entry.used = xs.length*h ∧
    total (allocate xs h) (loss h) = 0 := by
  induction xs with
  | nil => simp [allocate, total]
  | cons x xs ih =>
    unfold allocate at *
    simp only [List.map_cons, List.length_cons, total, ih.1, ih.2]
    simp [loss, Nat.add_mul, Nat.add_comm]

private theorem skipped (xs : List Entry) (h : Nat) :
    total (allocate xs 0) Entry.used = 0 ∧
    total (allocate xs 0) (loss h) = total xs Entry.weight*h := by
  induction xs with
  | nil => simp [allocate, total]
  | cons x xs ih =>
    unfold allocate at *
    simp only [List.map_cons, total, ih.1, ih.2]
    simp [loss, Nat.add_mul]

/-- Keeping the front and dropping the back attains both bounds.
This allocation is integral even for ties and empty lists. -/
theorem attain (front back : List Entry) (h : Nat) :
    let chosen := allocate front h ++ allocate back 0
    total chosen Entry.used = front.length * h ∧
    total chosen (loss h) = total back Entry.weight * h := by
  have a := kept front h
  have b := skipped back h
  simp [join, a.1, a.2, b.1, b.2]

/-- A nonconstant spectrum, a tie at the cut, and a strictly
fractional optimal projection. Scale 2 represents one full direction. -/
theorem fractional_example :
    let xs : List Entry := [⟨7,2⟩, ⟨4,1⟩]
    let ys : List Entry := [⟨4,1⟩, ⟨1,0⟩]
    total (xs ++ ys) Entry.used = xs.length * 2 ∧
    total (xs ++ ys) (loss 2) = total ys Entry.weight * 2 ∧
    total ys Entry.weight = 5 := by decide

end MatchedFlux

#print axioms MatchedFlux.sign_component
#print axioms MatchedFlux.curl
#print axioms MatchedFlux.gap
#print axioms MatchedFlux.tail_bound
#print axioms MatchedFlux.attain
#print axioms MatchedFlux.fractional_example
