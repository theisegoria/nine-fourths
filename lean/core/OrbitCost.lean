-- SPDX-License-Identifier: Apache-2.0
/-!
# A common cubic and the product threshold of a translated record

The first two real product gates in ORBIT_COST.md have a joint odd
normal form. Every output has its own linear part, a scalar times the
same product of three linear forms, and a term in the span of the
remaining charged wires. The later wires may be arbitrary functions,
so their depth and reuse do not enter this statement. Odd parts are
doubled to keep the algebra valid over a commutative ring.

The last theorems combine the integer budgets for the first two gates
and the remaining output directions. The analytic estimates on moments,
Gram projections, Gaussian small balls and the Euler realization are
separate hypotheses or written arguments, outside this certificate.
-/

namespace OrbitCost

variable {R V : Type} [Lean.Grind.CommRing R] [Add V] [SMul R V]

/-- Available homogeneous linear forms. -/
structure Form (R V : Type) [Lean.Grind.CommRing R] [Add V] [SMul R V] where
  val : V → R
  add : ∀ x y, val (x+y) = val x + val y
  scale : ∀ (c : R) x, val (c • x) = c * val x

def lin (a b : R) (p q : Form R V) : Form R V where
  val x := a * p.val x + b * q.val x
  add x y := by rw [p.add, q.add]; grind
  scale c x := by rw [p.scale, q.scale]; grind

/-- The first product can be taken homogeneous without losing its
constant and linear parts. This holds inside any later affine wire. -/
theorem normalize (a b d s : R) (p q l : Form R V) (x : V) :
    d + l.val x + s*((a+p.val x)*(b+q.val x)) =
    (d+s*a*b) + (lin 1 s l (lin b a p q)).val x + s*(p.val x*q.val x) := by
  dsimp [lin]
  grind

/-- First two paid operations after normalization of the first. -/
structure Front (R V : Type) [Lean.Grind.CommRing R] [Add V] [SMul R V] where
  p : Form R V
  q : Form R V
  l : Form R V
  m : Form R V
  a : R
  b : R
  s : R
  t : R

variable (u : Front R V)

def quad (x : V) : R := u.p.val x * u.q.val x

def second (x : V) : R :=
  (u.a + u.l.val x + u.s*quad u x) * (u.b + u.m.val x + u.t*quad u x)

def cubic (x : V) : R :=
  u.p.val x * u.q.val x * (lin u.t u.s u.l u.m).val x

theorem second_odd (x : V) :
    second u x - second u ((-1 : R) • x) =
      2*((lin u.b u.a u.l u.m).val x + cubic u x) := by
  dsimp [second, quad, cubic, lin]
  rw [u.p.scale, u.q.scale, u.l.scale, u.m.scale]
  grind

/-- Span of the later scalar features. -/
inductive Span (fs : List (V → R)) : (V → R) → Prop
  | zero : Span fs (fun _ => 0)
  | use {f} : f ∈ fs → Span fs f
  | combine {f g} (a b : R) : Span fs f → Span fs g →
      Span fs (fun x => a*f x + b*g x)

/-- Free scalar output. Every coordinate may use the same two gates
and the very same list of later wires, with different coefficients. -/
inductive Output (u : Front R V) (fs : List (V → R)) : (V → R) → Prop
  | base (a : R) (l : Form R V) : Output u fs (fun x => a + l.val x)
  | firstGate : Output u fs (quad u)
  | secondGate : Output u fs (second u)
  | later {f} : f ∈ fs → Output u fs f
  | combine {f g} (a b : R) : Output u fs f → Output u fs g →
      Output u fs (fun x => a*f x + b*g x)

def odd (f : V → R) (x : V) : R := f x - f ((-1 : R) • x)

/-- A *common*, factored cubic across all outputs, modulo linear
terms and the odd parts of the later wires. -/
theorem odd_form {fs : List (V → R)} {f : V → R} (hf : Output u fs f) :
    ∃ l : Form R V, ∃ c : R, ∃ g : V → R, Span (fs.map odd) g ∧
      ∀ x, odd f x = l.val x + c*cubic u x + g x := by
  induction hf with
  | base a l =>
    refine ⟨lin 2 0 l l, 0, _, Span.zero, ?_⟩
    intro x
    dsimp [odd, lin]
    rw [l.scale]
    grind
  | firstGate =>
    refine ⟨lin 0 0 u.p u.q, 0, _, Span.zero, ?_⟩
    intro x
    dsimp [odd, lin, quad]
    rw [u.p.scale, u.q.scale]
    grind
  | secondGate =>
    refine ⟨lin (2*u.b) (2*u.a) u.l u.m, 2, _, Span.zero, ?_⟩
    intro x
    unfold odd
    rw [second_odd]
    dsimp [lin]
    grind
  | @later f hf =>
    refine ⟨lin 0 0 u.p u.q, 0, odd f, Span.use ?_, ?_⟩
    · exact List.mem_map.mpr ⟨f, hf, rfl⟩
    · intro x
      dsimp [lin]
      grind
  | combine a b _ _ ih jh =>
    obtain ⟨l, c, g, hg, eg⟩ := ih
    obtain ⟨m, d, h, hh, eh⟩ := jh
    refine ⟨lin a b l m, a*c+b*d, _, Span.combine a b hg hh, ?_⟩
    intro x
    have h₁ := eg x
    have h₂ := eh x
    dsimp [odd] at h₁ h₂
    dsimp [lin, odd]
    grind

/-- The radial marker uses two squares. The following identity
also computes both signed responses without a division gate. -/
theorem radial (x y z e s : R) (inverse : s*e = 1) :
    e*(s*((x*x+y*y)-1)*z) = (x^2+y^2-1)*z := by
  calc
    _ = (s*e)*((x*x+y*y)-1)*z := by grind
    _ = _ := by rw [inverse]; grind

/-- A path and its reversed orientation agree at a point after
conjugating each occupied coefficient at that point. The second
identity is the two-time phase test without a division. -/
theorem phase (a b c s : R) :
    a*c + b*s = a*c + (-b)*(-s) ∧
    (a*c+b*s) - (a*c-b*s) = 2*b*s := by
  constructor <;> grind

/-- The gain from the second gate, divided by one unit of target
power, is bounded in the paper by (9/4) 2^24 ε² V. These are the
cleared comparisons with ε = 10⁻⁶ and V ≤ 5001/5000. -/
theorem margins :
    2*99*5 > 100*8 ∧
    2*32*8^6 = 2^24 ∧
    25000*9*2^24*5001 < 4*10^12*5000 ∧
    100*1 < 5000 := by decide

/-- There are m moving complex pairs with two transverse
polarizations. The scalar coordinates of their derivative have
equal target variance. -/
def keep (m : Nat) := (99*m + 24)/25

theorem width (m d : Nat) :
    (99*(4*m) ≤ 100*d ↔ keep m ≤ d) := by
  unfold keep
  omega

/-- This includes the exact-integer endpoint. -/
theorem rounding (m : Nat) (hm : 0 < m) :
    100*(keep m - 1) + 4 ≤ 99*(4*m) ∧
    99*(4*m) ≤ 100*keep m := by
  unfold keep
  omega

/-- Four units of slack on the scale of 100 suffice. Given the
analytic capture estimate for the common cubic and g-2 paid wires,
the smallest feasible gate count is exactly two above the width. -/
theorem threshold (m g : Nat) (hm : 0 < m) :
    (2 ≤ g ∧ 99*(4*m)*25000 ≤ 100*(25000*(g-2)+1)) ↔
    keep m + 2 ≤ g := by
  have h := rounding m hm
  omega

/-- Orthogonal projection in the equal-variance case leads to this
integer tradeoff. The same count covers every subset of d coordinates. -/
theorem coordinate_error (m d : Nat) :
    (100*(4*m-d) ≤ 4*m ↔ keep m ≤ d) := by
  rw [← width]
  omega

/-- Unsigned, signed and common prediction in the contrasting sector
where the two targets are opposite. Repetitions give integer weights. -/
def loss : List (Int × Int) → Int
  | [] => 0
  | (p,t) :: xs => (p-t)^2 + loss xs

def opposite (xs : List (Int × Int)) :=
  xs.map fun z => (z.1,-z.2)

def squareSum (xs : List (Int × Int)) (f : Int × Int → Int) : Int :=
  (xs.map fun z => (f z)^2).sum

theorem midpoint (xs : List (Int × Int)) :
    loss xs + loss (opposite xs) =
      2*squareSum xs Prod.fst + 2*squareSum xs Prod.snd := by
  induction xs with
  | nil => decide
  | cons z zs ih =>
    rcases z with ⟨a,b⟩
    simp only [opposite, squareSum] at ih
    simp only [opposite, loss, List.map_cons, squareSum, List.sum_cons]
    grind

end OrbitCost

#print axioms OrbitCost.normalize
#print axioms OrbitCost.second_odd
#print axioms OrbitCost.odd_form
#print axioms OrbitCost.radial
#print axioms OrbitCost.phase
#print axioms OrbitCost.margins
#print axioms OrbitCost.width
#print axioms OrbitCost.rounding
#print axioms OrbitCost.threshold
#print axioms OrbitCost.coordinate_error
#print axioms OrbitCost.midpoint
