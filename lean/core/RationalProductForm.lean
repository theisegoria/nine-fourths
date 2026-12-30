-- SPDX-License-Identifier: Apache-2.0
/-!
Shared quadratic products for regular rational two-jets in Lean core.
A trace consists of affine combinations, reusable registers, multiplication
and division by a wire whose constant coefficient has a supplied inverse.
All available outputs share a list of n quadratic products and their polars
share a list of 2n separated products for a trace with n paid gates.

The written companion proves that formal rational programs at a regular
base produce such traces. This file does not identify pointwise functions
with formal polynomials or import the Mathlib definitions.
-/
namespace RationalProductForm

variable {K : Type} [Lean.Grind.CommRing K] {V : Type}

/-- A degree-one coefficient. Only the two linearity identities are used. -/
structure Form (K V : Type) [Lean.Grind.CommRing K] [Add V] [SMul K V] where
  eval : V → K
  add : ∀ x y, eval (x+y) = eval x + eval y
  scale : ∀ (c : K) x, eval (c • x) = c * eval x

variable [Add V] [SMul K V]

def Form.axpy (a b : K) (p q : Form K V) : Form K V where
  eval x := a * p.eval x + b * q.eval x
  add x y := by rw [p.add, q.add]; grind
  scale c x := by rw [p.scale, q.scale]; grind

/-- Coefficients of a wire in a formal parameter through degree two. -/
structure Jet (K V : Type) [Lean.Grind.CommRing K] [Add V] [SMul K V] where
  c : K
  l : Form K V
  q : V → K

def affine (a b : K) (u v : Jet K V) : Jet K V :=
  ⟨a*u.c + b*v.c, Form.axpy a b u.l v.l, fun x => a*u.q x + b*v.q x⟩

def times (u v : Jet K V) : Jet K V :=
  ⟨u.c*v.c, Form.axpy v.c u.c u.l v.l,
    fun x => (v.c*u.q x + u.c*v.q x) + u.l.eval x * v.l.eval x⟩

/-- Available wires, with free constants, linear inputs and arbitrary
affine combinations of previous results. -/
inductive Free (w : List (Jet K V)) : Jet K V → Prop
  | input (c : K) (l : Form K V) : Free w ⟨c, l, fun _ => 0⟩
  | use {u} : u ∈ w → Free w u
  | combine {u v} (a b : K) : Free w u → Free w v → Free w (affine a b u v)

/-- A quotient wire z is certified by the coefficientwise equation u = v*z.
Supplying an inverse for the constant rules out singular divisions. -/
inductive Trace : Nat → List (Jet K V) → Prop
  | nil : Trace 0 []
  | mul {n w u v} : Trace n w → Free w u → Free w v →
      Trace (n+1) (times u v :: w)
  | div {n w u v z} (d : K) : Trace n w → Free w u → Free w v →
      d * v.c = 1 → u = times v z → Trace (n+1) (z :: w)

abbrev Pair (K V : Type) [Lean.Grind.CommRing K] [Add V] [SMul K V] :=
  Form K V × Form K V

def term (p : Pair K V) (x : V) : K := p.1.eval x * p.2.eval x

/-- A scalar coefficient for each product in the given order. -/
def Weighted : List (Pair K V) → (V → K) → Prop
  | [], f => f = fun _ => 0
  | p :: ps, f => ∃ c : K, ∃ g : V → K, Weighted ps g ∧
      f = fun x => c * term p x + g x

private theorem zeros (ps : List (Pair K V)) : Weighted ps (fun _ => 0) := by
  induction ps with
  | nil => rfl
  | cons p ps ih =>
    refine ⟨0, _, ih, ?_⟩
    funext x
    grind

private theorem combine {ps : List (Pair K V)} {f g : V → K}
    (a b : K) (hf : Weighted ps f) (hg : Weighted ps g) :
    Weighted ps (fun x => a * f x + b * g x) := by
  induction ps generalizing f g with
  | nil =>
    change f = (fun _ => 0) at hf
    change g = (fun _ => 0) at hg
    rw [hf, hg]
    change (fun _ : V => a * 0 + b * 0) = fun _ => 0
    funext x
    grind
  | cons p ps ih =>
    obtain ⟨c, u, hu, rfl⟩ := hf
    obtain ⟨d, v, hv, rfl⟩ := hg
    refine ⟨a*c + b*d, _, ih hu hv, ?_⟩
    funext x
    grind

private theorem pad (p : Pair K V) {ps : List (Pair K V)} {f : V → K}
    (h : Weighted ps f) : Weighted (p :: ps) f := by
  refine ⟨0, f, h, ?_⟩
  funext x
  grind

private theorem available {w : List (Jet K V)} {ps : List (Pair K V)}
    (h : ∀ u ∈ w, Weighted ps u.q) {u : Jet K V} (hu : Free w u) :
    Weighted ps u.q := by
  induction hu with
  | input => exact zeros ps
  | use hm => exact h _ hm
  | combine a b _ _ ih jh => exact combine a b ih jh

private theorem extend {w : List (Jet K V)} {ps : List (Pair K V)}
    (h : ∀ u ∈ w, Weighted ps u.q) (p : Pair K V) (z : Jet K V)
    (hz : Weighted (p :: ps) z.q) :
    ∀ u ∈ z :: w, Weighted (p :: ps) u.q := by
  intro u hu
  rcases List.mem_cons.mp hu with he | hm
  · rw [he]
    exact hz
  · exact pad p (h _ hm)

/-- All available outputs of an n-gate trace share n products of linear forms. -/
theorem shared {n : Nat} {w : List (Jet K V)} (run : Trace n w) :
    ∃ ps : List (Pair K V), ps.length = n ∧ ∀ u, Free w u → Weighted ps u.q := by
  suffices ∃ ps : List (Pair K V), ps.length = n ∧ ∀ u ∈ w, Weighted ps u.q by
    obtain ⟨ps, hlen, h⟩ := this
    exact ⟨ps, hlen, fun _ hu => available h hu⟩
  induction run with
  | nil => exact ⟨[], rfl, by simp⟩
  | @mul n w u v prev hu hv ih =>
    obtain ⟨ps, hlen, h⟩ := ih
    let p : Pair K V := (u.l, v.l)
    refine ⟨p :: ps, by simp [hlen], extend h p (times u v) ?_⟩
    have a := combine v.c u.c (available h hu) (available h hv)
    refine ⟨1, _, a, ?_⟩
    funext x
    dsimp [times, term, p]
    grind
  | @div n w u v z d prev hu hv hi he ih =>
    obtain ⟨ps, hlen, h⟩ := ih
    let p : Pair K V := (v.l, z.l)
    refine ⟨p :: ps, by simp [hlen], extend h p z ?_⟩
    have a := combine d (-(d*z.c)) (available h hu) (available h hv)
    refine ⟨-d, _, a, ?_⟩
    funext x
    rw [he]
    dsimp [times, term, p]
    have hdz : d * v.c * z.q x = z.q x := by
      rw [hi, Lean.Grind.Semiring.one_mul]
    grind

/-- Products with separate arguments, in a common order for all outputs. -/
def Separated : List (Pair K V) → (V → V → K) → Prop
  | [], f => f = fun _ _ => 0
  | p :: ps, f => ∃ c : K, ∃ g : V → V → K, Separated ps g ∧
      f = fun x y => c * (p.1.eval x * p.2.eval y) + g x y

def doubled : List (Pair K V) → List (Pair K V)
  | [] => []
  | (p,q) :: ps => (p,q) :: (q,p) :: doubled ps

private theorem doubled_length (ps : List (Pair K V)) :
    (doubled ps).length = 2 * ps.length := by
  induction ps with
  | nil => rfl
  | cons p ps ih =>
    cases p
    simp only [doubled, List.length_cons, ih]
    omega

def polar (f : V → K) (x y : V) : K := f (x + y) - f x - f y

private theorem polarize {ps : List (Pair K V)} {f : V → K} (hf : Weighted ps f) :
    Separated (doubled ps) (polar f) := by
  induction ps generalizing f with
  | nil =>
    change f = (fun _ => 0) at hf
    rw [hf]
    change polar (fun _ : V => (0 : K)) = fun _ _ => 0
    funext x y
    dsimp [polar]
    grind
  | cons p ps ih =>
    rcases p with ⟨u, v⟩
    obtain ⟨c, g, hg, rfl⟩ := hf
    refine ⟨c, (fun x y => c * (v.eval x * u.eval y) + polar g x y),
      ⟨c, polar g, ih hg, rfl⟩, ?_⟩
    funext x y
    dsimp [polar, term]
    rw [u.add, v.add]
    grind

/-- All polar outputs share two separated products per charged gate.
This also applies when 2 is not invertible. -/
theorem shared_polar {n : Nat} {w : List (Jet K V)} (run : Trace n w) :
    ∃ ps : List (Pair K V), ps.length = 2 * n ∧
      ∀ u, Free w u → Separated ps (polar u.q) := by
  obtain ⟨ps, hn, h⟩ := shared run
  exact ⟨doubled ps, by rw [doubled_length, hn], fun u hu => polarize (h u hu)⟩

#print axioms shared
#print axioms shared_polar

end RationalProductForm
