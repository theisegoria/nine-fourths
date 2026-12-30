-- SPDX-License-Identifier: Apache-2.0
/-!
# Algebra of the two-increment example

The ordered columns have labels 0, 1, -1, 2. A determinant kills
the characteristic symbol at three sites. The same alternating
functional on the differentiated squared convolution moves weight
from mode -1 to mode 2. Theorems easy, hard and cubic check an integer
budget comparison from CUBIC_GAP.md, conditional on energy and capture
estimates. The last identity is a separate regression calculation.

No Gaussian integration, circuit interpretation or fluid limit is
formalized here. The ring identities do not require a field.
-/

namespace IncrementGap
variable {R : Type} [Lean.Grind.CommRing R]

/-- Alternating sum on three remaining columns. -/
def signed3 (f : Int → Int → Int → R) (a b c : Int) : R :=
  f a b c - f a c b - f b a c + f b c a + f c a b - f c b a

/-- The four columns in the order used in TRANSFER_COUPLING.md. -/
def signed4 (f : Int → Int → Int → Int → R) : R :=
  signed3 (f 0) 1 (-1) 2 - signed3 (f 1) 0 (-1) 2 +
  signed3 (f (-1)) 0 1 2 - signed3 (f 2) 0 1 (-1)

abbrev Row (R : Type) := Int → R

def det (a b c d : Row R) : R :=
  signed4 fun i j k l => a i * b j * c k * d l

/-- Three site weights associated with a row. -/
structure Weights (R : Type) where
  x : R
  y : R
  z : R

def combine (s : Weights R) (a b c : R) : R := s.x*a + s.y*b + s.z*c

def mix (s : Weights R) (u v w : Row R) : Row R :=
  fun i => combine s (u i) (v i) (w i)

private theorem zero_combo (s : Weights R) :
    combine s 0 0 0 = 0 := by unfold combine; grind

private theorem linear₁ (s : Weights R) (u v w b c d : Row R) :
    det (mix s u v w) b c d =
      combine s (det u b c d) (det v b c d) (det w b c d) := by
  unfold det signed4 signed3 mix combine
  grind

private theorem rotate (a b c d : Row R) :
    det a b c d = -det b c d a := by
  unfold det signed4 signed3
  grind

private theorem negative (s : Weights R) (a b c : R) :
    -(combine s a b c) = combine s (-a) (-b) (-c) := by
  unfold combine
  grind

private theorem linear₂ (s : Weights R) (u v w a c d : Row R) :
    det a (mix s u v w) c d =
      combine s (det a u c d) (det a v c d) (det a w c d) := by
  rw [rotate a, linear₁, negative, rotate a u, rotate a v, rotate a w]

private theorem linear₃ (s : Weights R) (u v w a b d : Row R) :
    det a b (mix s u v w) d =
      combine s (det a b u d) (det a b v d) (det a b w d) := by
  rw [rotate a, linear₂, negative, rotate a b u, rotate a b v, rotate a b w]

private theorem linear₄ (s : Weights R) (u v w a b c : Row R) :
    det a b c (mix s u v w) =
      combine s (det a b c u) (det a b c v) (det a b c w) := by
  rw [rotate a, linear₃, negative, rotate a b c u, rotate a b c v, rotate a b c w]

private theorem dup₁₂ (a b c : Row R) : det a a b c = 0 := by
  unfold det signed4 signed3
  grind

private theorem dup₁₃ (a b c : Row R) : det a b a c = 0 := by
  unfold det signed4 signed3
  grind

private theorem dup₁₄ (a b c : Row R) : det a b c a = 0 := by
  rw [rotate a, rotate b, rotate c, dup₁₂]
  grind

private theorem dup₂₃ (a b c : Row R) : det a b b c = 0 := by
  rw [rotate, dup₁₂]
  grind

private theorem dup₂₄ (a b c : Row R) : det a b c b = 0 := by
  rw [rotate, dup₁₃]
  grind

private theorem dup₃₄ (a b c : Row R) : det a b c c = 0 := by
  rw [rotate, dup₂₃]
  grind

/-- The four rows use the same three site vectors u,v,w, with
arbitrary coefficients in each row. Repeated sites are allowed. -/
theorem three_sites (u v w : Row R) (a b c d : Weights R) :
    det (mix a u v w) (mix b u v w) (mix c u v w) (mix d u v w) = 0 := by
  simp only [linear₁, linear₂, linear₃, linear₄,
    dup₁₂, dup₁₃, dup₁₄, dup₂₃, dup₂₄, dup₃₄, zero_combo]

/-- Two derivative assignments for the positive vertical factor.
The first two rows have waves -i, 1-j. The last two have horizontal
frequencies 1-k and -l. Omit missing zero waves and unbalanced terms. -/
def response (f : Int → Int) (i j k l : Int) : Int :=
  if i = 0 ∨ j = 1 ∨ i+j+k+l ≠ 2 then 0
  else f (1-i-k) + f (2-j-k)

/-- Every test weight sees a signed transfer from -1 to 2.
In particular constant weights see no change in total energy. -/
theorem redistribute (f : Int → Int) :
    signed4 (response f) = 2 * (f 2 - f (-1)) := by
  change
    (0 - 0 - 0 +
     0 + 0 - 0) -
    ((f (1) + f (3)) - (f (-2) + f (0)) - (f (0) + f (3)) +
     (f (-2) + f (1)) + (f (0) + f (0)) - (f (1) + f (1))) +
    ((f (1) + f (1)) - (f (0) + f (0)) - 0 +
     0 + (f (2) + f (0)) - (f (1) + f (-1))) -
    ((f (-2) + f (1)) - (f (0) + f (3)) - 0 +
     0 + (f (-1) + f (3)) - (f (-2) + f (2))) = 2 * (f 2 - f (-1))
  omega

theorem total_unchanged : signed4 (response (fun _ => 1)) = 0 := by
  rw [redistribute] <;> decide

/-- The scale test is genuinely nonzero. -/
theorem low_pair :
    signed4 (response (fun i => if i = -1 then 1 else 0)) = -2 := by
  rw [redistribute] <;> decide

/-- Multiplication of the two coordinate classes by t² and 1/t
leaves the product of an active coefficient with *two* passive
coefficients unchanged. This is a trilinear, unconjugated identity. -/
theorem preserve_work (x y z t s : R) (inv : t*s = 1) :
    (t^2*x) * (s*y) * (s*z) = x*y*z := by
  calc
    _ = (t*s)^2 * (x*y*z) := by grind
    _ = _ := by rw [inv]; grind

/-- Integer energy units are 1/(8192 M q) of the common n^(2/3)
factor. M is the number of disjoint blocks, q is any positive scale.
The extra energy of the earlier branches is at most M q units.
A squared relative tolerance of 1/100 suffices on the easy side. -/
theorem easy (M q extra loss : Nat) (hM : 0 < M) (hq : 0 < q)
    (small : extra ≤ M*q)
    (plan : loss + 4*(M*q) ≤ 57344*(M*q) + extra) :
    100*loss < 5734400*(M*q) + extra := by
  have h := Nat.mul_pos hM hq
  omega

/-- Under the hard-side loss bound, attaining the same tolerance
forces more than one direction per 4096 blocks. -/
theorem hard (M q d extra loss : Nat) (hM : 0 < M) (hq : 0 < q)
    (small : extra ≤ M*q)
    (floor : 57347*(M*q) ≤ loss + 6144*(d*q))
    (fit : 100*loss ≤ 5734400*(M*q) + extra) :
    M < 4096*d := by
  have h := Nat.mul_pos hM hq
  have step : M*q < (4096*d)*q := by
    rw [Nat.mul_assoc]
    omega
  apply Nat.lt_of_not_ge
  intro bad
  have rev := Nat.mul_le_mul_right q bad
  omega

/-- The count translated to the actual cutoff, K+1=256n. -/
theorem cubic (n q d extra loss : Nat) (hn : 0 < n) (hq : 0 < q)
    (small : extra ≤ (24*n^3)*q)
    (floor : 57347*((24*n^3)*q) ≤ loss + 6144*(d*q))
    (fit : 100*loss ≤ 5734400*((24*n^3)*q) + extra) :
    3*(256*n)^3 < 8589934592*d := by
  have h := hard (24*n^3) q d extra loss
    (Nat.mul_pos (by decide) (Nat.pow_pos hn)) hq small floor fit
  rw [show 3*(256*n)^3 = 50331648*n^3 by grind]
  omega

/-- The rare-event regression in INCREMENT_BUDGET.md, after
clearing the denominator. This holds without division. -/
theorem regression (p q t c : R) :
    (p+q*t^2) * (q*(1-t*c)^2 + p*c^2) =
      q*p + ((p+q*t^2)*c-q*t)^2 := by grind

end IncrementGap

#print axioms IncrementGap.three_sites
#print axioms IncrementGap.redistribute
#print axioms IncrementGap.total_unchanged
#print axioms IncrementGap.low_pair
#print axioms IncrementGap.preserve_work
#print axioms IncrementGap.easy
#print axioms IncrementGap.hard
#print axioms IncrementGap.cubic
#print axioms IncrementGap.regression
