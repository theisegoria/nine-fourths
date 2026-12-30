-- SPDX-License-Identifier: Apache-2.0
/-!
# The separator calculation for matrix trace measurements

Finite integer certificate for the last step of CUBIC_TREE.md.
Blocks have nonnegative size g and recovered energy p, with
27 p² ≤ g³. The spatial argument gives g ≤ 45 d per block and
total size at most 5 n², with d the cut communication budget.
A total recovered energy at least (a/b)n³ then forces
3 a² n² ≤ 125 b² d. The list formulation allows unequal blocks.

The decomposition of a computation into blocks, orthogonal
projection and Gaussian measurement interpretation are separate.
-/

namespace RecordSeparator

structure Block where
  size : Nat
  power : Nat

def total : List Block → (Block → Nat) → Nat
  | [], _ => 0
  | x :: xs, f => f x + total xs f

def admissible (d : Nat) (x : Block) : Prop :=
  x.size ≤ 45*d ∧ 27*x.power^2 ≤ x.size^3

private theorem local_bound {d : Nat} {x : Block} (h : admissible d x) :
    3*x.power^2 ≤ 5*d*x.size^2 := by
  have t := Nat.le_trans h.2 (show x.size^3 ≤ 45*d*x.size^2 by
    rw [show x.size^3 = x.size*x.size^2 by rw [Nat.pow_succ, Nat.mul_comm]]
    exact Nat.mul_le_mul_right _ h.1)
  rw [Nat.mul_assoc 45] at t
  rw [Nat.mul_assoc 5]
  omega

/-- A two-term Cauchy calculation, with no square roots. -/
private theorem combine (p q g h d : Nat)
    (hp : 3*p^2 ≤ 5*d*g^2) (hq : 3*q^2 ≤ 5*d*h^2) :
    3*(p+q)^2 ≤ 5*d*(g+h)^2 := by
  have cross : 3*p*q ≤ 5*d*g*h := by
    apply (Nat.pow_le_pow_iff_left (n := 2) (by decide)).mp
    calc
      _ = (3*p^2)*(3*q^2) := by grind
      _ ≤ (5*d*g^2)*(5*d*h^2) := Nat.mul_le_mul hp hq
      _ = _ := by grind
  calc
    _ = 3*p^2 + 2*(3*p*q) + 3*q^2 := by grind
    _ ≤ 5*d*g^2 + 2*(5*d*g*h) + 5*d*h^2 :=
      Nat.add_le_add (Nat.add_le_add hp (Nat.mul_le_mul_left 2 cross)) hq
    _ = _ := by grind

theorem aggregate (xs : List Block) (d : Nat)
    (ok : ∀ x ∈ xs, admissible d x) :
    3*(total xs Block.power)^2 ≤ 5*d*(total xs Block.size)^2 := by
  induction xs with
  | nil => simp [total]
  | cons x xs ih =>
    rw [List.forall_mem_cons] at ok
    exact combine _ _ _ _ d (local_bound ok.1) (ih ok.2)

/-- A fraction a/b of the power requires a sufficiently large cut.
The form with no divisions also covers a = 0. -/
theorem cut_bound (xs : List Block) (n d a b : Nat) (hn : 0 < n)
    (ok : ∀ x ∈ xs, admissible d x)
    (budget : total xs Block.size ≤ 5*n^2)
    (recover : a*n^3 ≤ b*total xs Block.power) :
    3*a^2*n^2 ≤ 125*b^2*d := by
  have h := Nat.le_trans (aggregate xs d ok)
    (Nat.mul_le_mul_left (5*d) (Nat.pow_le_pow_left budget 2))
  have t : (3*a^2*n^2)*n^4 ≤ (125*b^2*d)*n^4 := by
    calc
      _ = 3*(a*n^3)^2 := by grind
      _ ≤ 3*(b*total xs Block.power)^2 :=
        Nat.mul_le_mul_left _ (Nat.pow_le_pow_left recover 2)
      _ = b^2 * (3*(total xs Block.power)^2) := by grind
      _ ≤ b^2 * (5*d*(5*n^2)^2) := Nat.mul_le_mul_left _ h
      _ = _ := by grind
  exact Nat.le_of_mul_le_mul_right t (Nat.pow_pos hn)

/-- At the n = s⁴, time = s³ scale with unit occupancy and full
recovery, this argument imposes five powers of s on separator width. -/
theorem width (xs : List Block) (s w : Nat) (hs : 0 < s)
    (ok : ∀ x ∈ xs, admissible (s^3*w) x)
    (budget : total xs Block.size ≤ 5*(s^4)^2)
    (recover : (s^4)^3 ≤ total xs Block.power) :
    3*s^5 ≤ 125*w := by
  have h := cut_bound xs (s^4) (s^3*w) 1 1 (Nat.pow_pos hs) ok budget
    (by simpa using recover)
  have t : 3*s^5*s^3 ≤ 125*w*s^3 := by
    calc
      _ = 3*1^2*(s^4)^2 := by grind
      _ ≤ 125*1^2*(s^3*w) := h
      _ = _ := by grind
  exact Nat.le_of_mul_le_mul_right t (Nat.pow_pos hs)

end RecordSeparator

#print axioms RecordSeparator.aggregate
#print axioms RecordSeparator.cut_bound
#print axioms RecordSeparator.width
