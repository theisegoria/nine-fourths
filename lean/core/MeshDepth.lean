-- SPDX-License-Identifier: Apache-2.0
/-!
# A causal radius for separated matrix multiplication

One location per matrix entry at input and output. A term can use a
coefficient only within its communication radii before and after the
product. The triangle inequality gives a common ball for every product
with a live first factor, even with cancellation and overlapping covers.
The finite rank floor, local capacity bound and hop budgets are inputs.
There is no mesh algorithm, cascade model or physical identification here.
-/

namespace MatrixPortRadius

/-- Undirected hop distances. Only symmetry and subadditivity are used. -/
structure Hops (P : Type) where
  dist : P → P → Nat
  rev : ∀ x y, dist x y = dist y x
  tri : ∀ x y z, dist x z ≤ dist x y + dist y z

variable {P : Type} {n r b d T : Nat}

abbrev Pair (n : Nat) := Fin n × Fin n

/-- A single input location per A or B entry and one sink per output. -/
structure Ports (P : Type) (n : Nat) where
  a : Pair n → P
  b : Pair n → P
  c : Pair n → P

section Coefficients
variable {F : Type} [Lean.Grind.CommRing F]

/-- A finite sum, with the specified order of terms. -/
def total {I : Type} (f : I → F) : List I → F
  | [] => 0
  | i :: rest => f i + total f rest

private theorem total_zero {I : Type} (f : I → F) (h : ∀ i, f i = 0) (xs : List I) :
    total f xs = 0 := by
  induction xs with
  | nil => rfl
  | cons x xs ih => rw [total, h x, ih, Lean.Grind.Semiring.add_zero]

/-- Matrix tensor in coordinates (i,k), (k',j), (i',j'). -/
def entry (F : Type) [Lean.Grind.CommRing F] (x y z : Pair n) : F :=
  if x.2 = y.1 ∧ x.1 = z.1 ∧ y.2 = z.2 then 1 else 0

/-- Exact separated decomposition. The coefficient vectors u,v are input forms, w is
the matrix of output coefficients of one scalar product. -/
structure Scheme (F : Type) [Lean.Grind.CommRing F] (n r : Nat) where
  u : Fin r → Pair n → F
  v : Fin r → Pair n → F
  w : Fin r → Pair n → F
  exactEntry : ∀ x y z, total (fun t => u t x * v t y * w t z) (List.finRange r)
    = entry F x y z

variable (D : Scheme F n r)

/-- Every legal triple has a term witnessing all three incidences.
No disjointness or uniqueness of that term is required. -/
theorem live_triple (one : (1 : F) ≠ 0) (i k j : Fin n) :
    ∃ t, D.u t (i,k) ≠ 0 ∧ D.v t (k,j) ≠ 0 ∧ D.w t (i,j) ≠ 0 := by
  classical
  apply Classical.byContradiction
  intro bad
  have h (t : Fin r) : D.u t (i,k) * D.v t (k,j) * D.w t (i,j) = 0 := by
    by_cases hu : D.u t (i,k) = 0
    · rw [hu, Lean.Grind.Semiring.zero_mul, Lean.Grind.Semiring.zero_mul]
    by_cases hv : D.v t (k,j) = 0
    · rw [hv, Lean.Grind.Semiring.mul_zero, Lean.Grind.Semiring.zero_mul]
    by_cases hw : D.w t (i,j) = 0
    · rw [hw, Lean.Grind.Semiring.mul_zero]
    exact False.elim (bad ⟨t, hu, hv, hw⟩)
  have hc := D.exactEntry (i,k) (k,j) (i,j)
  rw [total_zero (fun t => D.u t (i,k) * D.v t (k,j) * D.w t (i,j)) h] at hc
  have eq : (0 : F) = 1 := by simpa [entry] using hc
  exact one eq.symm

/-- Consequences of finite propagation for separated evaluation.
The radii may depend on the term, allowing several product times. -/
structure Routing (G : Hops P) (p : Ports P n) (site : Fin r → P) (T : Nat) : Prop where
  budget : ∀ t, ∃ u v : Nat, u + v ≤ T ∧
    (∀ x, D.u t x ≠ 0 → G.dist (site t) (p.a x) ≤ u) ∧
    (∀ y, D.v t y ≠ 0 → G.dist (site t) (p.b y) ≤ u) ∧
    (∀ z, D.w t z ≠ 0 → G.dist (site t) (p.c z) ≤ v)

variable {D} {G : Hops P} {p : Ports P n} {site : Fin r → P}

/-- A common output sink lies within T hops of each of its inputs. -/
theorem port_paths (one : (1 : F) ≠ 0) (h : Routing D G p site T) (i k j : Fin n) :
    G.dist (p.a (i,k)) (p.c (i,j)) ≤ T ∧ G.dist (p.b (k,j)) (p.c (i,j)) ≤ T := by
  obtain ⟨t, hu, hv, hw⟩ := live_triple D one i k j
  obtain ⟨u, v, lim, a, b', c⟩ := h.budget t
  have hu' := a (i,k) hu
  have hv' := b' (k,j) hv
  have hw' := c (i,j) hw
  rw [G.rev] at hu'
  rw [G.rev] at hv'
  have ta := G.tri (p.a (i,k)) (site t) (p.c (i,j))
  have tb := G.tri (p.b (k,j)) (site t) (p.c (i,j))
  exact ⟨Nat.le_trans ta (Nat.le_trans (Nat.add_le_add hu' hw') lim),
    Nat.le_trans tb (Nat.le_trans (Nat.add_le_add hv' hw') lim)⟩

/-- Every product has a common anchor, any fixed B port. It suffices
to delete terms with an identically zero first linear form. -/
theorem radius_three (one : (1 : F) ≠ 0) (h : Routing D G p site T)
    (active : ∀ t, ∃ x, D.u t x ≠ 0) (k₀ j₀ : Fin n) (t : Fin r) :
    G.dist (site t) (p.b (k₀,j₀)) ≤ 3*T := by
  obtain ⟨⟨i,k⟩, hu⟩ := active t
  obtain ⟨u, v, lim, a, _, _⟩ := h.budget t
  have h₁ := a (i,k) hu
  have h₂ := (port_paths one h i k j₀).1
  have h₃ := (port_paths one h i k₀ j₀).2
  rw [G.rev] at h₃
  have h₄ := G.tri (site t) (p.a (i,k)) (p.c (i,j₀))
  have h₅ := G.tri (site t) (p.c (i,j₀)) (p.b (k₀,j₀))
  omega

private theorem slots_length (xs : List P) (b : Nat) :
    (xs.flatMap (fun x => (List.finRange b).map (fun y => (x,y)))).length = xs.length * b := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    simp only [List.flatMap_cons, List.length_append, List.length_map,
      List.length_finRange, ih, List.length_cons, Nat.succ_mul]
    exact Nat.add_comm _ _

/-- An explicit injection from terms into b numbered slots per site
inside one ball. The covering list may overcount sites. -/
theorem slots_bound (one : (1 : F) ≠ 0) (h : Routing D G p site T)
    (active : ∀ t, ∃ x, D.u t x ≠ 0) (k₀ j₀ : Fin n)
    (slot : Fin r → Fin b)
    (sep : ∀ s t, site s = site t → slot s = slot t → s = t)
    (xs : List P) (ball : ∀ x, G.dist x (p.b (k₀,j₀)) ≤ 3*T → x ∈ xs) :
    r ≤ xs.length * b := by
  classical
  let f (t : Fin r) := (site t, slot t)
  have nd : ((List.finRange r).map f).Nodup := by
    unfold List.Nodup
    rw [List.pairwise_map]
    exact (List.nodup_finRange r).imp (fun hst he =>
      hst (sep _ _ (congrArg Prod.fst he) (congrArg Prod.snd he)))
  have sub : (List.finRange r).map f ⊆
      xs.flatMap (fun x => (List.finRange b).map (fun y => (x,y))) := by
    intro z hz
    obtain ⟨t, _, rfl⟩ := List.mem_map.mp hz
    exact List.mem_flatMap.mpr ⟨site t, ball _ (radius_three one h active k₀ j₀ t),
      List.mem_map.mpr ⟨slot t, List.mem_finRange _, rfl⟩⟩
  have le := nd.length_le_of_subset sub
  rw [slots_length] at le
  simpa using le

/-- With one product per site, the d-dimensional ball bound and
an external matrix rank floor put a lower bound on causal depth.
The rank theorem and the ball volume estimate are separate inputs. -/
theorem causal_power (one : (1 : F) ≠ 0) (h : Routing D G p site T)
    (active : ∀ t, ∃ x, D.u t x ≠ 0) (k₀ j₀ : Fin n)
    (inj : ∀ s t, site s = site t → s = t)
    (xs : List P) (ball : ∀ x, G.dist x (p.b (k₀,j₀)) ≤ 3*T → x ∈ xs)
    (size : xs.length ≤ (6*T+1)^d) (rank : n^9 ≤ r^4) :
    n^9 ≤ (6*T+1)^(d*4) := by
  have hr := slots_bound one h active k₀ j₀ (fun _ => (0 : Fin 1))
    (fun s t hst _ => inj s t hst) xs ball
  rw [Nat.mul_one] at hr
  rw [Nat.pow_mul]
  exact Nat.le_trans rank (Nat.pow_le_pow_left (Nat.le_trans hr size) 4)

/-- In three dimensions the fourth power of the causal width must
reach the cube of the input side. Same external hypotheses as above. -/
theorem cube_bound (one : (1 : F) ≠ 0) (h : Routing D G p site T)
    (active : ∀ t, ∃ x, D.u t x ≠ 0) (k₀ j₀ : Fin n)
    (inj : ∀ s t, site s = site t → s = t)
    (xs : List P) (ball : ∀ x, G.dist x (p.b (k₀,j₀)) ≤ 3*T → x ∈ xs)
    (size : xs.length ≤ (6*T+1)^3) (rank : n^9 ≤ r^4) :
    n^3 ≤ (6*T+1)^4 := by
  have z := causal_power one h active k₀ j₀ inj xs ball size rank
  apply (Nat.pow_le_pow_iff_left (n := 3) (by decide)).mp
  rw [← Nat.pow_mul, ← Nat.pow_mul]
  exact z

end Coefficients

/-- For a readout that only assigns histories to positions, each
one-coordinate move has a common incident port. This weaker argument
does not require any algebraic decomposition or a factor realization. -/
theorem history_diameter (G : Hops P) (p : Ports P n)
    (f : Fin n → Fin n → Fin n → P)
    (ha : ∀ i k j, G.dist (f i k j) (p.a (i,k)) ≤ T)
    (hb : ∀ i k j, G.dist (f i k j) (p.b (k,j)) ≤ T)
    (hc : ∀ i k j, G.dist (f i k j) (p.c (i,j)) ≤ T)
    (i k j i' k' j' : Fin n) :
    G.dist (f i k j) (f i' k' j') ≤ 6*T := by
  have shared (x y z : P) (hx : G.dist x z ≤ T) (hy : G.dist y z ≤ T) :
      G.dist x y ≤ 2*T := by
    rw [G.rev] at hy
    have tr := G.tri x z y
    omega
  have h₁ := shared _ _ _ (hb i k j) (hb i' k j)
  have h₂ := shared _ _ _ (hc i' k j) (hc i' k' j)
  have h₃ := shared _ _ _ (ha i' k' j) (ha i' k' j')
  have h₄ := G.tri (f i k j) (f i' k j) (f i' k' j)
  have h₅ := G.tri (f i k j) (f i' k' j) (f i' k' j')
  omega

end MatrixPortRadius

#print axioms MatrixPortRadius.live_triple
#print axioms MatrixPortRadius.port_paths
#print axioms MatrixPortRadius.radius_three
#print axioms MatrixPortRadius.slots_bound
#print axioms MatrixPortRadius.causal_power
#print axioms MatrixPortRadius.cube_bound
#print axioms MatrixPortRadius.history_diameter
