-- SPDX-License-Identifier: Apache-2.0
import IncrementGap

/-!
# Which side of filtering is cheap?

Two signed fourth-order responses move energy at the shared carrier
in opposite directions. A two-level spectral test gives the least
direction counts in STATIONARY_FILTER.md, including integer rounding
and the optional common contribution. The block count M is a parameter.

The spectral test assumes that the sorted optimum includes the entire prefix
of common directions. The next twelve have equal weight. At least 2M
further directions have the specified peak weight and the comparison
uses at most those 2M. The Haar integrals, smooth Euler solutions and
spectral interpretation are outside this finite calculation.
-/

namespace FilterReversal

/-- The active pair in the true response is |x₁|². Keep exactly
the assignments with active indices -i and 1-j opposite and of
magnitude one. The positive passive frequency is 1-k. -/
def actual (f : Int → Int) (i j k l : Int) : Int :=
  if (i = 1 ∨ i = -1) ∧ 1-j = i ∧ 1-k = l then f (1-k) else 0

/-- Compare the two alternating fourth-order coefficients against
an arbitrary test weight on the passive frequencies. -/
theorem signed (f : Int → Int) :
    IncrementGap.signed4 (actual f) = f (-1) - f 0 + f 1 - f 2 ∧
    IncrementGap.signed4 (IncrementGap.response f) = 2 * (f 2 - f (-1)) := by
  refine ⟨?_, IncrementGap.redistribute f⟩
  change (0 - 0 - 0 + 0 + 0 - 0) -
    (f 2 - f (-1) - 0 + 0 + 0 - 0) +
    (0 - 0 - 0 + 0 + f 1 - f 0) -
    (0 - 0 - 0 + 0 + 0 - 0) = f (-1) - f 0 + f 1 - f 2
  omega

/-- Constant weights see no shift. The carrier sees opposite signs. -/
theorem carrier :
    let f : Int → Int := fun i => if i = -1 then 1 else 0
    IncrementGap.signed4 (actual f) = 1 ∧
    IncrementGap.signed4 (IncrementGap.response f) = -2 ∧
    IncrementGap.signed4 (actual (fun _ => 1)) = 0 ∧
    IncrementGap.signed4 (IncrementGap.response (fun _ => 1)) = 0 := by
  decide

/-- A positive-frequency power before division by M, for the pair
of arms with relative squared response scale 1/16. Use k=3 for Y
and k=2 for Z after clearing denominators by the factor 4608. -/
def power (k a b : Nat) : Nat := k * (16*a + b)

/-- Unordered positive-frequency powers, with the common carrier first.
All entries after the first describe a sector of 2M quadratures. -/
def spectrum (k : Nat) (rows : List (Nat × Nat)) : List Nat :=
  rows.map (fun r => power k r.1 r.2)

theorem spectra :
    let y := [(2,1),(1,2),(2,1),(1,2)]
    let z := [(2,5),(1,1),(3,3),(3,3),(3,3),(5,2),(3,3),(1,1)]
    spectrum 3 y = [99,54,99,54] ∧
    spectrum 3 (y.map Prod.swap) = [54,99,54,99] ∧
    spectrum 2 z = [74,34,102,102,102,164,102,34] ∧
    spectrum 2 (z.map Prod.swap) = [164,34,102,102,102,74,102,34] := by
  decide

/-- A fractional allocation among three decreasing prices. Think of
x,y,z as rational projection traces on the common, carrier and
residual directions after clearing one denominator.
X,XY,D are upper bounds on the three successive partial sums.
Equality holds when each cap is saturated. The identical expansion
for arbitrary real traces is an external step. -/
theorem allocation (a b c x y z X XY D : Nat)
    (ab : b ≤ a) (bc : c ≤ b)
    (prefix₁ : x ≤ X) (prefix₂ : x+y ≤ XY) (size : x+y+z ≤ D) :
    a*x + b*y + c*z ≤ (a-b)*X + (b-c)*XY + c*D := by
  have iden : a*x + b*y + c*z =
      (a-b)*x + (b-c)*(x+y) + c*(x+y+z) := by
    have ha : a-b+b = a := Nat.sub_add_cancel ab
    have hb : b-c+c = b := Nat.sub_add_cancel bc
    calc
      _ = (a-b+(b-c+c))*x + (b-c+c)*y + c*z := by rw [hb, ha]
      _ = _ := by grind
  rw [iden]
  exact Nat.add_le_add (Nat.add_le_add (Nat.mul_le_mul_left _ prefix₁)
    (Nat.mul_le_mul_left _ prefix₂)) (Nat.mul_le_mul_left _ size)

/-- M blocks, d directions, c leading common directions carrying B,
then 12 directions carrying a and at least 2M carrying w/M each.
T is the total power before adding B. The tolerance is p/q.
The earlier sector assumptions in the header are part of the model. -/
def Fits (M d c B T a w p q : Nat) : Prop :=
  c ≤ d ∧
  ((d-c ≤ 12 ∧ 12*((q-p)*T-p*B) ≤ (q*a)*(d-c)) ∨
   (12 ≤ d-c ∧
    (12*((q-p)*T-p*B))*M ≤ (12*q*a)*M + (12*q*w)*(d-c-12) ∧
    (12*((q-p)*T-p*B))*M ≤ (12*q*a)*M + (12*q*w*2)*M))

/-- The exact threshold without calibration, squared tolerance 4/5. -/
theorem unshifted (M d : Nat) (hM : 24 ≤ M) :
    (Fits M d 0 0 612 198 99 4 5 ↔ 8 ≤ d) ∧
    (Fits M d 0 0 612 108 99 4 5 ↔ 12 + (8*M+54)/55 ≤ d) ∧
    (Fits M d 0 0 1428 148 164 4 5 ↔ 12 + (172*M+204)/205 ≤ d) ∧
    (Fits M d 0 0 1428 328 102 4 5 ↔ 11 ≤ d) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · change (0 ≤ d ∧
       ((d-0 ≤ 12 ∧ 7344 ≤ 990*(d-0)) ∨
       (12 ≤ d-0 ∧ 7344*M ≤ 11880*M + 5940*(d-0-12) ∧
        7344*M ≤ 11880*M + 11880*M))) ↔ _
    omega
  · change (0 ≤ d ∧
       ((d-0 ≤ 12 ∧ 7344 ≤ 540*(d-0)) ∨
       (12 ≤ d-0 ∧ 7344*M ≤ 6480*M + 5940*(d-0-12) ∧
        7344*M ≤ 6480*M + 11880*M))) ↔ _
    omega
  · change (0 ≤ d ∧
       ((d-0 ≤ 12 ∧ 17136 ≤ 740*(d-0)) ∨
       (12 ≤ d-0 ∧ 17136*M ≤ 8880*M + 9840*(d-0-12) ∧
        17136*M ≤ 8880*M + 19680*M))) ↔ _
    omega
  · change (0 ≤ d ∧
       ((d-0 ≤ 12 ∧ 17136 ≤ 1640*(d-0)) ∨
       (12 ≤ d-0 ∧ 17136*M ≤ 19680*M + 6120*(d-0-12) ∧
        17136*M ≤ 19680*M + 12240*M))) ↔ _
    omega

/-- The same two signs reverse the required budget at 10% RMS. -/
theorem calibrated (M d : Nat) (hM : 24 ≤ M) :
    (Fits M d 12 46080 612 198 99 1 100 ↔ 21 ≤ d) ∧
    (Fits M d 12 46080 612 108 99 1 100 ↔ 24 + (103*M+274)/275 ≤ d) ∧
    (Fits M d 48 117504 1428 148 164 1 100 ↔ 60 + (2267*M+4099)/4100 ≤ d) ∧
    (Fits M d 48 117504 1428 328 102 1 100 ↔ 57 ≤ d) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · change (12 ≤ d ∧
       ((d-12 ≤ 12 ∧ 174096 ≤ 19800*(d-12)) ∨
       (12 ≤ d-12 ∧ 174096*M ≤ 237600*M + 118800*(d-12-12) ∧
        174096*M ≤ 237600*M + 237600*M))) ↔ _
    omega
  · change (12 ≤ d ∧
       ((d-12 ≤ 12 ∧ 174096 ≤ 10800*(d-12)) ∨
       (12 ≤ d-12 ∧ 174096*M ≤ 129600*M + 118800*(d-12-12) ∧
        174096*M ≤ 129600*M + 237600*M))) ↔ _
    omega
  · change (48 ≤ d ∧
       ((d-48 ≤ 12 ∧ 286416 ≤ 14800*(d-48)) ∨
       (12 ≤ d-48 ∧ 286416*M ≤ 177600*M + 196800*(d-48-12) ∧
        286416*M ≤ 177600*M + 393600*M))) ↔ _
    omega
  · change (48 ≤ d ∧
       ((d-48 ≤ 12 ∧ 286416 ≤ 32800*(d-48)) ∨
       (12 ≤ d-48 ∧ 286416*M ≤ 393600*M + 122400*(d-48-12) ∧
        286416*M ≤ 393600*M + 244800*M))) ↔ _
    omega

/-- Both hard sectors require more than three times n cubed extra
directions. The easy sectors are feasible at fixed widths. -/
theorem reversal (n d : Nat) (hn : 0 < n) :
    let M := 24*n^3
    Fits M 21 12 46080 612 198 99 1 100 ∧
    Fits M 57 48 117504 1428 328 102 1 100 ∧
    (Fits M d 12 46080 612 108 99 1 100 → 24 + 3*n^3 < d) ∧
    (Fits M d 48 117504 1428 148 164 1 100 → 60 + 3*n^3 < d) := by
  dsimp only
  have h : 24 ≤ 24*n^3 := by
    have pos : 0 < n^3 := Nat.pow_pos hn
    omega
  refine ⟨(calibrated _ 21 h).1.mpr (by decide),
    (calibrated _ 57 h).2.2.2.mpr (by decide), ?_, ?_⟩
  · intro fit
    have width := (calibrated _ d h).2.1.mp fit
    omega
  · intro fit
    have width := (calibrated _ d h).2.2.1.mp fit
    omega

end FilterReversal

#print axioms FilterReversal.signed
#print axioms FilterReversal.carrier
#print axioms FilterReversal.spectra
#print axioms FilterReversal.allocation
#print axioms FilterReversal.unshifted
#print axioms FilterReversal.calibrated
#print axioms FilterReversal.reversal
