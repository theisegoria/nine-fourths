-- SPDX-License-Identifier: Apache-2.0
/-!
# Same resolved snapshot, different cost

Finite certificates for HIDDEN_UPDATE.md. Two visible signs and a scale,
an invisible active sign, a midpoint risk identity and a harmonic bound
for the second product gate. The arithmetic uses integer coordinates
after common scaling. The orthogonal projection inequalities, phase
averages and realization by smooth Euler fields are external arguments.
-/

namespace HiddenUpdate

/-- True represents a negative sign, or the small scale in the case of t. -/
def passive (law t a b : Bool) : Bool :=
  Bool.xor law (Bool.xor t (Bool.xor a b))

/-- A change of law is absorbed by reflecting the hidden sign.
It can also be absorbed by reflecting the scale, for the separate
modal-work experiment. -/
theorem relabel (law t a b : Bool) :
    passive (!law) t a (!b) = passive law t a b ∧
    passive (!law) t (!a) b = passive law t a b ∧
    passive (!law) (!t) a b = passive law t a b ∧
    passive (!law) t a b = !(passive law t a b) := by
  cases law <;> cases t <;> cases a <;> cases b <;> decide

/-- Knowing the law and the resolved labels recovers the missing sign.
If the law is unknown, one extra bit of relative sign suffices. -/
theorem recover (law t a b : Bool) :
    passive law t a (passive law t a b) = b ∧
    passive (passive law t a b) t a b = law := by
  cases law <;> cases t <;> cases a <;> cases b <;> decide

def sign (b : Bool) : Int := if b then -1 else 1

/-- Signed speed, before the common scale and factor 1/16. -/
theorem speed (law t a b : Bool) :
    16 * sign a + 15 * sign b =
      sign a * (16 + 15 * sign law * sign t * sign (passive law t a b)) := by
  cases law <;> cases t <;> cases a <;> cases b <;> decide

/-- A complex phase reference reads a signed amplitude.
The real and imaginary parts of i d times the marker are -d y,d x. -/
theorem marker (x y d : Int) :
    (d*x)*x - (-d*y)*y = d*(x^2+y^2) := by grind

/-- The speed corrected by the visible scale uses two more products.
Here D is in units 1/256. -/
theorem scale_read (D : Int) (largeOrSmall : D^2 = 65536 ∨ D^2 = 1) :
    D*(2*D^2-65537) = (if D^2 = 1 then -65535 else 65535)*D := by
  rcases largeOrSmall with h | h
  · rw [h, if_neg (by decide : (65536 : Int) ≠ 1)] <;> grind
  · rw [h, if_pos (rfl : (1 : Int) = 1)] <;> grind

/-- Coordinate identity for the two equally likely opposite labels.
The loss of the shared prediction w has an irreducible part 225 x²
and a square measuring its deviation from the midpoint 16x. -/
theorem two_losses (w x h : Int) (hs : h^2 = 1) :
    (w - (16+15*h)*x)^2 + (w - (16-15*h)*x)^2 =
      2*(w-16*x)^2 + 450*x^2 := by
  calc
    _ = 2*(w-16*x)^2 + 450*h^2*x^2 := by grind
    _ = _ := by rw [hs]; grind

/-- Sum the decision inequality over any list of integer coordinates
including hidden samples, output components and repetitions. -/
def error {I : Type} : List I → (I → Int) → Int
  | [], _ => 0
  | i :: tail, f => (f i)^2 + error tail f

theorem shared {I : Type} (xs : List I) (x w h : I → Int)
    (hs : ∀ i, (h i)^2 = 1) :
    error xs (fun i => w i - (16+15*h i)*x i) +
    error xs (fun i => w i - (16-15*h i)*x i) =
    2 * error xs (fun i => w i - 16*x i) + 450 * error xs x := by
  induction xs with
  | nil => simp [error]
  | cons j js ih =>
    simp only [error]
    have row := two_losses (w j) (x j) (h j) (hs j)
    omega

/-- If both targets have energy 481 times the reference energy,
at least one label costs 225 times that reference energy.
The midpoint makes both losses exactly 225 times the reference. -/
theorem minimax {I : Type} (xs : List I) (x w h : I → Int)
    (hs : ∀ i, (h i)^2 = 1) :
    225 * error xs x ≤ error xs (fun i => w i - (16+15*h i)*x i) ∨
    225 * error xs x ≤ error xs (fun i => w i - (16-15*h i)*x i) := by
  have nn : 0 ≤ error xs (fun i => w i - 16*x i) := by
    induction xs with
    | nil => exact Int.le_refl _
    | cons j js ih => exact Int.add_nonneg (Int.pow_nonneg_of_even (by decide)) ih
  have hsum := shared xs x w h hs
  omega

theorem midpoint {I : Type} (xs : List I) (x h : I → Int)
    (hs : ∀ i, (h i)^2 = 1) :
    error xs (fun i => 16*x i - (16+15*h i)*x i) = 225 * error xs x := by
  induction xs with
  | nil => simp [error]
  | cons j js ih =>
    have row : (16*x j - (16+15*h j)*x j)^2 = 225*(x j)^2 := by
      calc
        _ = 225*(h j)^2*(x j)^2 := by grind
        _ = _ := by rw [hs]; grind
    simp only [error]
    rw [row, ih]
    omega

/-- A pointwise harmonic estimate. The three first-harmonic summands
and the third harmonic have the same squared absolute value. -/
def power (p : Int × Int) : Int := p.1^2+p.2^2

def plus (p q : Int × Int) : Int × Int := (p.1+q.1, p.2+q.2)
def minus (p q : Int × Int) : Int × Int := (p.1-q.1, p.2-q.2)
def conj (p : Int × Int) : Int × Int := (p.1, -p.2)
def mul (p q : Int × Int) : Int × Int :=
  (p.1*q.1 - p.2*q.2, p.1*q.2 + p.2*q.1)

private theorem power_nonneg (p : Int × Int) : 0 ≤ power p :=
  Int.add_nonneg (Int.pow_nonneg_of_even (by decide)) (Int.pow_nonneg_of_even (by decide))

private theorem power_mul (p q : Int × Int) :
    power (mul p q) = power p * power q := by simp only [power, mul]; grind

private theorem power_conj (p : Int × Int) :
    power (conj p) = power p := by simp only [power, conj]; grind

private theorem three (p q r : Int × Int) :
    power (plus (plus p q) r) ≤ 3*(power p + power q + power r) := by
  have iden : 3*(power p + power q + power r) =
      power (plus (plus p q) r) + power (minus p q) +
      power (minus p r) + power (minus q r) := by
    simp only [power, plus, minus]
    grind
  have a := power_nonneg (minus p q)
  have b := power_nonneg (minus p r)
  have c := power_nonneg (minus q r)
  omega

def first (p q r : Int × Int) :=
  plus (plus (mul (mul (conj p) q) r) (mul (mul p (conj q)) r)) (mul (mul p q) (conj r))
def third (p q r : Int × Int) := mul (mul p q) r

theorem harmonics (p q r : Int × Int) :
    power (first p q r) ≤ 9 * power (third p q r) := by
  have h := three (mul (mul (conj p) q) r) (mul (mul p (conj q)) r) (mul (mul p q) (conj r))
  simp only [power_mul, power_conj] at h
  simp only [first, third, power_mul]
  omega

/-- The first-harmonic covariance inequality after projecting away affine
terms. V is retained first-harmonic power, W is third-harmonic power
and s is the captured power in one output coordinate of power y. -/
theorem fraction (V W y s : Int) (mass : 0 < V+W)
    (harmonic : V ≤ 9*W) (hy : 0 ≤ y)
    (regression : s*(V+W) ≤ y*V) :
    10*s ≤ 9*y := by
  have left : 10*s*(V+W) ≤ 9*y*(V+W) := by
    have h := Int.mul_nonneg hy (Int.sub_nonneg_of_le harmonic)
    rw [show 10*s*(V+W) = 10*(s*(V+W)) by grind,
        show 9*y*(V+W) = 10*(y*V) + y*(9*W-V) by grind]
    omega
  apply Classical.byContradiction
  intro bad
  have neg : 0 < 10*s-9*y := by omega
  have h := Int.mul_pos neg mass
  rw [Int.sub_mul] at h
  omega

/-- Integer energies. Units suppress the common probability factors.
Among the four scale/location cases the strongest carrier contributes
31² times 256, the weakest contributes 1. -/
def mainPower : Nat := 31^2*256 + 1
def sidePower : Nat := 256 + 31^2
def allPower : Nat := mainPower + sidePower

theorem energy :
    mainPower = 246017 ∧ sidePower = 1217 ∧ allPower = 247234 ∧
    allPower = 2*481*257 ∧
    100*(sidePower + 30^2) < allPower ∧
    100*(120*allPower-119*mainPower) > 120*allPower := by decide

/-- At 10 percent RMS any successful circuit satisfying the second-gate
bound needs at least 14 products. At most g-2 directions at full price,
one at 9/10 of full price. The explicit decoder uses 2+12 products. -/
theorem easy_min (g : Nat) (two : 2 ≤ g)
    (fit : 99*120*allPower ≤ 100*mainPower*(10*(g-2)+9)) :
    2+12 ≤ g := by
  change 2937139920 ≤ 24601700*(10*(g-2)+9) at fit
  omega

/-- In the hard law allow the whole carrier for free. Even at 25 percent
RMS, at most d high directions of equal weight cannot suffice for
d ≤ 3M/2. The numerator is the budget after removing 1/16 of total
power. This bound does not require a spectral ordering assumption. -/
theorem hard_min (M d : Nat) (hm : 0 < M)
    (fit : (2*(16*mainPower-allPower))*M ≤ 16*mainPower*d) :
    3*M < 2*d := by
  change 7378076*M ≤ 3936272*d at fit
  omega

/-- At 10 percent RMS the exact sorted thresholds on the hard law.
The first line uses the high sector first. The second one includes
all 12 shared directions first. The hypotheses that justify selecting
one ordering or the other are checked separately. -/
theorem sorted (M d : Nat) :
    ((2*99*allPower)*M ≤ 100*mainPower*d ↔
      (48952332*M+24601699)/24601700 ≤ d) ∧
    ((12 ≤ d ∧ (2*(100*mainPower-allPower))*M ≤ 100*mainPower*(d-12)) ↔
      12 + (48708932*M+24601699)/24601700 ≤ d) := by
  constructor
  · change (48952332*M ≤ 24601700*d) ↔ _
    omega
  · change (12 ≤ d ∧ 48708932*M ≤ 24601700*(d-12)) ↔ _
    omega

theorem order (n : Nat) :
    (6*mainPower ≤ sidePower*(24*n^3) ↔ 4 ≤ n) := by
  change (1476102 ≤ 1217*(24*n^3)) ↔ _
  constructor
  · intro h
    apply Classical.byContradiction
    intro no
    have small : n ≤ 3 := by omega
    have h3 : n^3 ≤ 27 := Nat.pow_le_pow_left small 3
    omega
  · intro h
    have pos : 4^3 ≤ n^3 := Nat.pow_le_pow_left h 3
    omega

/-- The first high active harmonic carrying the hidden sign in a block. -/
theorem cutoff (Q n i : Nat) :
    (4*(45*n+3*i) ≤ Q ↔ 180*n+12*i ≤ Q) := by omega

end HiddenUpdate

#print axioms HiddenUpdate.relabel
#print axioms HiddenUpdate.recover
#print axioms HiddenUpdate.speed
#print axioms HiddenUpdate.marker
#print axioms HiddenUpdate.scale_read
#print axioms HiddenUpdate.two_losses
#print axioms HiddenUpdate.shared
#print axioms HiddenUpdate.minimax
#print axioms HiddenUpdate.midpoint
#print axioms HiddenUpdate.harmonics
#print axioms HiddenUpdate.fraction
#print axioms HiddenUpdate.energy
#print axioms HiddenUpdate.easy_min
#print axioms HiddenUpdate.hard_min
#print axioms HiddenUpdate.sorted
#print axioms HiddenUpdate.order
#print axioms HiddenUpdate.cutoff
