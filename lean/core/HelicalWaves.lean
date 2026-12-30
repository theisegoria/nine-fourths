-- SPDX-License-Identifier: Apache-2.0
/-!
# The helical bracket and the one-wave collision bound

This is the algebraic part of docs/HELICAL_WAVES.md. The integers encode
cleared coefficients. The finite count theorem takes a collision bound
and an incidence estimate as inputs. The argument about the number of
directions and the real point-plane theorem remain in the note.
-/

namespace HelicalWaves

/-- Coefficient of the in-plane component after scaling both helices. -/
theorem gap_factor (a b : Int) : b^2 - a^2 = (b-a)*(b+a) := by grind

/-- E = N × h with the factor H absorbed. Here a,b are the components of the
test against E and u,v against N. The equations express bracket cancellation
with m the squared wave length and s the sum of signed input lengths. -/
theorem axes (m s a b u v : Int) (hm : m ≠ 0)
    (re : s*a = m*v) (im : s*b = -(m*u)) :
    a*u + b*v = 0 ∧
    (m*(u^2+v^2) = a^2+b^2 → s^2 = m ∨ a^2+b^2 = 0) := by
  have t : m*(a*u+b*v) = b*(s*a)-a*(s*b) := by rw [re, im]; grind
  have z : m*(a*u+b*v) = 0 := by rw [t]; grind
  refine ⟨(Int.mul_eq_zero.mp z).resolve_left hm, ?_⟩
  intro eq
  have h : s^2*(a^2+b^2) = m*(m*(u^2+v^2)) := by
    calc
      _ = (s*a)^2 + (s*b)^2 := by grind
      _ = _ := by rw [re, im]; grind
  rw [eq] at h
  have d : (s^2-m)*(a^2+b^2) = 0 := by
    rw [Int.sub_mul, h, Int.sub_self]
  rcases Int.mul_eq_zero.mp d with e | e
  · exact Or.inl (Int.eq_of_sub_eq_zero e)
  · exact Or.inr e

/-- Multiplying the conic in the note by H² clears the projection.
Set m=H², t=p·h, f=|p|² and s=α+β. -/
theorem centered_conic (m t f s : Int)
    (h : 4*s^2*f = (s^2 + 2*t - m)^2) :
    (s^2-m)*(2*t-m)^2 + 4*s^2*(m*f-t^2) = m*s^2*(s^2-m) := by
  calc
    _ = m*s^2*(s^2-m) + m*(4*s^2*f - (s^2 + 2*t - m)^2) := by grind
    _ = _ := by rw [h]; grind

/-- If Z ≤ C (n³+Kn²), the collision inequality gives a linear side
bound, expressed in cubes. The two counting estimates are hypotheses. -/
theorem collision_cap (K n Z C : Nat) (hn : 0 < n) (hk : 0 < K)
    (pack : n^6 ≤ (3*K+1)^3*(n^3+2*Z))
    (zero : Z ≤ C*(n^3+K*n^2)) :
    n^3 ≤ (4*K)^3*(1+4*C) := by
  by_cases small : n ≤ 4*K
  · have t := Nat.pow_le_pow_left small 3
    exact Nat.le_trans t (Nat.le_mul_of_pos_right _ (by omega))
  · have e : K*n^2 ≤ n^3 := by
      rw [show n^3 = n*n^2 by rw [Nat.pow_succ, Nat.mul_comm]]
      exact Nat.mul_le_mul_right _ (by omega)
    have z := Nat.le_trans zero (Nat.mul_le_mul_left C
      (Nat.add_le_add_left e (n^3)))
    have sz : n^3 + 2*Z ≤ (1+4*C)*n^3 := by
      rw [Nat.mul_add] at z
      rw [Nat.add_mul, Nat.one_mul, Nat.mul_assoc]
      omega
    have le := Nat.le_trans pack (Nat.mul_le_mul
      (Nat.pow_le_pow_left (show 3*K+1 ≤ 4*K by omega) 3) sz)
    rw [show n^6 = n^3*n^3 from (Nat.pow_add n 3 3), ← Nat.mul_assoc] at le
    exact Nat.le_of_mul_le_mul_right le (Nat.pow_pos hn)

end HelicalWaves

#print axioms HelicalWaves.gap_factor
#print axioms HelicalWaves.axes
#print axioms HelicalWaves.centered_conic
#print axioms HelicalWaves.collision_cap
