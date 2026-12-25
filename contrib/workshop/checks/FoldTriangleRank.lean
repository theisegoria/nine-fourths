-- SPDX-License-Identifier: Apache-2.0
import Unification.FoldTriangle
import Unification.HaarTriangleClosed

/-!
Optional joint check. Alongside the module FoldTriangle, place HaarTriangle
and HaarTriangleClosed from todd866/workshop#1 under lean/mathlib/Unification.
Build Unification.FoldTriangle and Unification.HaarTriangleClosed, then run
`lake env lean ../../checks/FoldTriangleRank.lean` from lean/mathlib.
The long-label limit is taken first at each n. This is an exponent for the
family of limiting tensors, with no uniformity claim in n.
-/

open Filter Unification
open scoped Topology

namespace Unification.FoldTriangle

/-- For any sequence of cuts there is a sequence of paired families chosen
before specifying the clocks. For every sequence of bumps the coefficientwise
limit is the same triangle. Its rank exponent uses Workshop's epsilon convention. -/
theorem limiting_cost (s : ℕ → Finset Nat.Primes) :
    ∃ u v w : ∀ n, Fin n → Mode,
      ∃ L : ∀ n, Edge n → Edge n → Edge n → ℂ,
      (∀ n (d : FoldClock.Bump (s n)) (a b c : Edge n),
        Tendsto (reading (u n) (v n) (w n) d a b c) atTop (𝓝 (L n a b c))) ∧
      (∀ n a b c, L n a b c = TripodRecord.triangleWireTensor n a b c) ∧
      HaarTriangle.measuredOmega L = (9 : ℝ) / 4 := by
  choose u v w h using fun n => exists_triangle n (s n)
  exact ⟨u, v, w, HaarTriangle.measured,
    fun n d a b c => by rw [HaarTriangle.measured_triangle]; exact h n d a b c,
    HaarTriangle.measured_triangle, HaarTriangle.measured_omega_closed⟩

end Unification.FoldTriangle

#print axioms Unification.FoldTriangle.limiting_cost
