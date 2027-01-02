-- SPDX-License-Identifier: Apache-2.0
import CascadeRecord
import MeshDepth

/-!
# Capacity and causal width under a finite dictionary

A list of local cutoffs has prescribed mean fourth power R³ = H⁴.
Suppose a separated matrix scheme needs one unit of mean third moment
per product and satisfies the external rank floor n⁹ ≤ r⁴. Then n ≤ R.
At n = R all cutoffs equal H and r = H³. With the stated port, routing,
slot and ball assumptions, the causal width 6T+1 must reach H as well.

The comparison of slots to mean volume is an explicit model assumption.
The module neither proves a physical law nor supplies a rank-optimal
scheme. Denominators for nonuniform rational weights can be cleared
by repeating entries. R and H in this certificate are integers.
-/

namespace RecordBridge
open AdaptiveCutoff MatrixPortRadius

/-- A finite normalized model. Each repetition in the list has the
same volume. The final inequality is the unit slot-price assumption. -/
structure Cut (xs : List Int) (R H r : Nat) : Prop where
  populated : 0 < xs.length
  positive : 0 < H
  nonnegative : ∀ x ∈ xs, 0 ≤ x
  scale : H^4 = R^3
  flux : moment 4 xs = (H : Int)^4 * (xs.length : Int)
  slots : (r : Int) * (xs.length : Int) ≤ moment 3 xs

variable {xs : List Int} {R H n r T : Nat}

/-- Cubic capacity and its rigidity for the finite model. -/
theorem capacity (c : Cut xs R H r) :
    r ≤ H^3 ∧ (r = H^3 → ∀ x ∈ xs, x = (H : Int)) := by
  have h := AdaptiveCutoff.budget xs (H : Int)
    (Int.ofNat_lt.mpr c.positive) c.nonnegative c.flux
  have hr := c.slots
  constructor
  · apply Classical.byContradiction
    intro bad
    have he : (H : Int)^3 < (r : Int) := by
      rw [← Int.natCast_pow]
      exact Int.ofNat_lt.mpr (Nat.lt_of_not_ge bad)
    have contradiction := Int.mul_lt_mul_of_pos_right he (Int.ofNat_lt.mpr c.populated)
    have upper := h.1
    omega
  · intro he
    rw [he, Int.natCast_pow] at hr
    exact h.2.mp (Int.le_antisymm h.1 hr)

/-- The side comparison and its equality case use no routing assumptions. -/
theorem side (c : Cut xs R H r) (rank : n^9 ≤ r^4) :
    n ≤ R ∧ (n = R → r = H^3 ∧ ∀ x ∈ xs, x = (H : Int)) := by
  have cap := capacity c
  have iden : (H^3)^4 = R^9 := by
    rw [← Nat.pow_mul, show 3*4 = 4*3 by decide, Nat.pow_mul, c.scale, ← Nat.pow_mul]
  have high := Nat.pow_le_pow_left cap.1 4
  rw [iden] at high
  refine ⟨(Nat.pow_le_pow_iff_left (n := 9) (by decide)).mp
    (Nat.le_trans rank high), ?_⟩
  intro he
  have rev : H^3 ≤ r := by
    apply (Nat.pow_le_pow_iff_left (n := 4) (by decide)).mp
    rw [iden, ← he]
    exact rank
  have eq := Nat.le_antisymm cap.1 rev
  exact ⟨eq, cap.2 eq⟩

/-- With one assigned product per site and the cubic ball bound,
matching the Reynolds label forces both spatial and causal conditions. -/
theorem matched {P F : Type} [Lean.Grind.CommRing F]
    {D : Scheme F R r} {G : Hops P} {p : Ports P R} {site : Fin r → P}
    (one : (1 : F) ≠ 0) (c : Cut xs R H r) (rank : R^9 ≤ r^4)
    (route : Routing D G p site T)
    (active : ∀ t, ∃ x, D.u t x ≠ 0) (k₀ j₀ : Fin R)
    (inj : ∀ s t, site s = site t → s = t)
    (places : List P)
    (ball : ∀ x, G.dist x (p.b (k₀,j₀)) ≤ 3*T → x ∈ places)
    (size : places.length ≤ (6*T+1)^3) :
    r = H^3 ∧ (∀ x ∈ xs, x = (H : Int)) ∧ H ≤ 6*T+1 := by
  obtain ⟨hr, hx⟩ := (side c rank).2 rfl
  have hh := cube_bound one route active k₀ j₀ inj places ball size rank
  rw [← c.scale] at hh
  exact ⟨hr, hx, (Nat.pow_le_pow_iff_left (n := 4) (by decide)).mp hh⟩

/-- Equal total fourth moments need not give equal capacity. The two
lists have the same size, positive transfer and positive third moment.
The uniform case has twice the mean capacity of the concentrated case. -/
theorem transfer_control :
    let u := List.replicate 16 (8 : Int)
    let v := (16 : Int) :: List.replicate 15 (0 : Int)
    moment 4 u = moment 4 v ∧ moment 4 u = 16^3*16 ∧
    moment 3 u = 2 * moment 3 v ∧ 0 < moment 3 v := by
  decide

end RecordBridge

#print axioms RecordBridge.capacity
#print axioms RecordBridge.side
#print axioms RecordBridge.matched
#print axioms RecordBridge.transfer_control
