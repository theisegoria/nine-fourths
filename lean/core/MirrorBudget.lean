-- SPDX-License-Identifier: Apache-2.0
/-!
# What a reflected pair hides from increment measurements

On the additive group of a site ring, a reflected and sign-reversed template
has exactly the same single increments up to a
change of the base point that depends on the chosen separation.
A four-sample contrast kills a free affine response and preserves the
even, displaced component. A finite Hilbert-space budget bounds the
number of fixed directions needed to fit this component.

This is the finite part of FOUR_FIFTHS_RECORD.md. Integer coordinates
suffice for polynomial identities and denominator-cleared estimates.
Two disjoint increments retain
symmetric fourth-order pairs by taking a four-point contrast.
No spatial regularity, physical scaling or Fourier limit is assumed.
-/

namespace MirrorBudget

section Sites

variable {P : Type} [Lean.Grind.CommRing P]

/-- We use only the additive structure of the site ring. -/
def reflected (f : P → Int) (x : P) : Int := -f (-x)
def delta (f : P → Int) (x h : P) : Int := f (x+h) - f x
def swapBase (x h : P) : P := -x-h

theorem reindex (x h : P) : swapBase (swapBase x h) h = x := by
  unfold swapBase
  grind

theorem increments (f : P → Int) (x h : P) :
    delta (reflected f) x h = delta f (swapBase x h) h := by
  unfold delta reflected swapBase
  rw [show -(x+h) = -x-h by grind, show -x-h+h = -x by grind]
  omega

end Sites

/-- A scalar coordinate of a four-sample contrast. The sign pairing
gives equal sums of the affine terms on the two base points. -/
theorem contrast (a b c d z w : Int) (paired : a+b = c+d) :
    (a+z) + (b+z) - (c+w) - (d+w) = 2*(z-w) := by omega

section Energy

variable {I S : Type}

def total : List I → (I → Int) → Int
  | [], _ => 0
  | x :: xs, f => f x + total xs f

private theorem total_add (xs : List I) (f g : I → Int) :
    total xs (fun i => f i + g i) = total xs f + total xs g := by
  induction xs with
  | nil => rfl
  | cons x xs ih => simp only [total, ih]; omega

private theorem zeros (xs : List I) : total xs (fun _ => 0) = 0 := by
  induction xs with
  | nil => rfl
  | cons x xs ih => simp [total, ih]

private theorem exchange (xs : List I) (ss : List S) (a : I → S → Int) :
    total xs (fun i => total ss (a i)) =
      total ss (fun s => total xs (fun i => a i s)) := by
  induction xs with
  | nil => simp [total, zeros]
  | cons x xs ih => simp only [total, ih, total_add]

private theorem cap (xs : List I) (f : I → Int) (b : Int)
    (h : ∀ i ∈ xs, f i ≤ b) :
    total xs f ≤ (xs.length : Int) * b := by
  induction xs with
  | nil => simp [total]
  | cons x xs ih =>
    rw [List.forall_mem_cons] at h
    have bound := Int.add_le_add h.1 (ih h.2)
    simp only [total, List.length_cons, Int.natCast_succ]
    rw [Int.add_mul, Int.one_mul]
    omega

/-- A frame certificate. Each sample has orthogonal coordinate
energies captured by the chosen directions and a remaining loss.
The aggregate capture per unit direction is bounded by peak. -/
theorem directions (samples : List I) (basis : List S)
    (capture : I → S → Int) (rem : I → Int) (peak energy err : Int)
    (split : energy = total samples (fun i => rem i + total basis (capture i)))
    (approx : total samples rem ≤ err)
    (per : ∀ s ∈ basis, total samples (fun i => capture i s) ≤ peak) :
    energy - err ≤ (basis.length : Int) * peak := by
  rw [total_add, exchange] at split
  have h := cap basis (fun s => total samples (fun i => capture i s)) peak per
  omega

end Energy
section Centered

/-- A difference in each of two independent endpoints. Averaging the
primed endpoints implements the two centering operations. -/
def mixed2 (t : Int → Int → Int) (a a' b b' : Int) :=
  t a b - t a' b - t a b' + t a' b'

/-- The fourth difference is a pair of second differences. -/
def mixed4 (t : Int → Int → Int → Int → Int)
    (a a' b b' c c' d d' : Int) :=
  mixed2 (fun x y => mixed2 (t x y) c c' d d') a a' b b'

/-- Scalar polarization for disjoint increments. The contrast kills
every term missing at least one of the four slots. -/
theorem two_segments (a a' b b' c c' d d' : Int) :
    mixed4 (fun x y z w => (x-y)^2 * (z-w)^2) a a' b b' c c' d d' =
      4 * (a-a') * (b-b') * (c-c') * (d-d') := by
  unfold mixed4 mixed2
  grind

/-- Two components of a vector increment leave the symmetric pair. -/
theorem symmetric_pair (a a' b b' u u' v v' : Int) :
    (a-b)*(u-v) - (a'-b)*(u'-v) - (a-b')*(u-v') + (a'-b')*(u'-v') =
      -((a-a')*(v-v') + (b-b')*(u-u')) := by grind

/-- The two directed increments needed by the contrast can also be
formed from three increments at a common origin. -/
theorem difference (a b c d : Int) :
    (b-a, (d-a) - (c-a)) = (b-a, d-c) := by
  rw [show d-a-(c-a) = d-c by omega]

end Centered

end MirrorBudget

#print axioms MirrorBudget.reindex
#print axioms MirrorBudget.increments
#print axioms MirrorBudget.contrast
#print axioms MirrorBudget.directions
#print axioms MirrorBudget.two_segments
#print axioms MirrorBudget.symmetric_pair
#print axioms MirrorBudget.difference
