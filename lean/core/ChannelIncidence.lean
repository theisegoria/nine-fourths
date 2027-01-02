-- SPDX-License-Identifier: Apache-2.0
/-!
How many channels touch a matrix entry?

In any exact scalar-channel decomposition of square matrix multiplication
over a field, a fixed matrix entry on one leg touches at least n channels.
If two entries on that leg each touch exactly n channels, their lists have
no common channel unless the entries agree. Summing the lower bounds gives
a necessary interface budget. Apply cyclically to treat the other legs.

This standalone Lean core file concerns the coefficient tables of a
decomposition. It neither assumes a physical interpretation of their
nonzero entries nor counts gates in circuits that share linear forms.
-/

namespace ChannelIncidence

variable {K A I : Type} [Lean.Grind.CommRing K]

/-- The two field facts needed in addition to a commutative ring. -/
structure FieldLaws (K : Type) [Lean.Grind.CommRing K] : Prop where
  nonzero : (1 : K) ≠ 0
  unit : ∀ x : K, x ≠ 0 → ∃ y : K, x * y = 1

def dot : List A → (A → K) → (A → K) → K
  | [], _, _ => 0
  | t :: ts, x, y => x t * y t + dot ts x y

private theorem dot_zero {ts : List A} {x y : A → K}
    (h : ∀ t ∈ ts, x t * y t = 0) : dot ts x y = 0 := by
  induction ts with
  | nil => rfl
  | cons t ts ih =>
    rw [dot, h t (by simp), ih (fun u hu => h u (by simp [hu]))]
    grind

private theorem dot_sub (ts : List A) (x y z : A → K) (c : K) :
    dot ts (fun t => x t - c * y t) z = dot ts x z - c * dot ts y z := by
  induction ts with
  | nil => simp only [dot]; grind
  | cons t ts ih => simp only [dot, ih]; grind

private theorem split_term {t : A} {ts : List A} (ht : t ∈ ts) :
    ∃ s : List A, ts.length = s.length + 1 ∧ (∀ a ∈ ts, a = t ∨ a ∈ s) ∧
      ∀ x y : A → K, dot ts x y = x t * y t + dot s x y := by
  induction ts with
  | nil => cases ht
  | cons a ts ih =>
    rcases List.mem_cons.mp ht with rfl | hm
    · exact ⟨ts, rfl, fun _ h => List.mem_cons.mp h, fun _ _ => rfl⟩
    · obtain ⟨s, hlen, hmem, hs⟩ := ih hm
      refine ⟨a :: s, by simp [hlen], ?_, ?_⟩
      · intro b hb
        rcases List.mem_cons.mp hb with hab | hbt
        · exact Or.inr (List.mem_cons.mpr (Or.inl hab))
        · rcases hmem b hbt with e | h
          · exact Or.inl e
          · exact Or.inr (List.mem_cons.mpr (Or.inr h))
      · intro x y
        simp only [dot, hs x y]
        grind

/-- An identity submatrix needs at least one coordinate per row.
At equality a vector orthogonal to all its left rows vanishes there. -/
private theorem dual [DecidableEq I] (F : FieldLaws K) (keys : List I)
    (ts : List A) (u v : I → A → K) :
    keys.Nodup → (∀ i ∈ keys, ∀ j ∈ keys, dot ts (u i) (v j) = if i = j then 1 else 0) →
    keys.length ≤ ts.length ∧
      (keys.length = ts.length → ∀ z : A → K,
        (∀ i ∈ keys, dot ts (u i) z = 0) → ∀ a ∈ ts, z a = 0) := by
  induction keys generalizing ts u with
  | nil =>
    intro _ _
    refine ⟨Nat.zero_le _, ?_⟩
    intro he
    have et : ts = [] := List.length_eq_zero_iff.mp he.symm
    simp [et]
  | cons i keys ih =>
    intro hd h
    obtain ⟨hni, hd'⟩ := List.nodup_cons.mp hd
    have first : dot ts (u i) (v i) = 1 := by
      simpa using h i (by simp) i (by simp)
    obtain ⟨t, ht, hp⟩ : ∃ t ∈ ts, u i t ≠ 0 := by
      apply Classical.byContradiction
      intro no
      apply F.nonzero
      rw [← first]
      apply dot_zero
      intro t ht
      have zt : u i t = 0 := Classical.byContradiction (fun hn => no ⟨t, ht, hn⟩)
      rw [zt]
      grind
    obtain ⟨b, hb⟩ := F.unit _ hp
    obtain ⟨s, hlen, hmem, hs⟩ := split_term (K := K) ht
    let w : I → A → K := fun j a => u j a - (u j t * b) * u i a
    have skip (j : I) (z : A → K) (hz : dot ts (u i) z = 0) :
        dot s (w j) z = dot ts (u j) z := by
      have hw : w j t = 0 := by
        change u j t - (u j t * b) * u i t = 0
        calc
          _ = u j t - u j t * (u i t * b) := by grind
          _ = 0 := by rw [hb]; grind
      have e : dot ts (w j) z = dot ts (u j) z - (u j t * b) * dot ts (u i) z :=
        dot_sub ts (u j) (u i) z (u j t * b)
      rw [hs (w j) z, hw, hz] at e
      grind
    have reduced : ∀ j ∈ keys, ∀ k ∈ keys,
        dot s (w j) (v k) = if j = k then 1 else 0 := by
      intro j hj k hk
      have hne : i ≠ k := fun e => hni (e.symm ▸ hk)
      have zero : dot ts (u i) (v k) = 0 := by
        rw [h i (by simp) k (by simp [hk]), ite_eq_right hne]
      rw [skip j (v k) zero]
      exact h j (by simp [hj]) k (by simp [hk])
    obtain ⟨bound, vanish⟩ := ih s w hd' reduced
    rw [List.length_cons]
    refine ⟨by omega, ?_⟩
    intro he z hz a ha
    have zi := hz i (by simp)
    have rest : ∀ j ∈ keys, dot s (w j) z = 0 := by
      intro j hj
      rw [skip j z zi]
      exact hz j (by simp [hj])
    have empty := vanish (by omega) z rest
    rcases hmem a ha with eq | hm
    · rw [eq]
      have zero : dot s (u i) z = 0 := by
        apply dot_zero
        intro y hy
        rw [empty y hy]
        grind
      rw [hs (u i) z, zero] at zi
      calc
        _ = (u i t * b) * z t := by rw [hb]; grind
        _ = b * (u i t * z t + 0) := by grind
        _ = 0 := by rw [zi]; grind
    · exact empty a hm

variable {n : Nat}

private theorem full (F : FieldLaws K) (ts : List A) (u v : Fin n → A → K)
    (h : ∀ i j, dot ts (u i) (v j) = if i = j then 1 else 0) :
    n ≤ ts.length ∧ (n = ts.length → ∀ z : A → K,
      (∀ i, dot ts (u i) z = 0) → ∀ a ∈ ts, z a = 0) := by
  have d := dual F (List.finRange n) ts u v (List.nodup_finRange n)
    (fun i _ j _ => h i j)
  rw [List.length_finRange] at d
  exact ⟨d.1, fun he z hz => d.2 he z (fun i _ => hz i)⟩

private theorem apart (F : FieldLaws K) (ts ss : List A)
    (u v w z : Fin n → A → K)
    (h : ∀ i j, dot ts (u i) (v j) = if i = j then 1 else 0)
    (g : ∀ i j, dot ss (w i) (z j) = if i = j then 1 else 0)
    (cross : ∀ i j, dot ts (u i) (z j) = 0)
    (ht : n = ts.length) (hs : n = ss.length)
    (a : A) (ha : a ∈ ts) (hb : a ∈ ss) : False := by
  have za (j : Fin n) : z j a = 0 :=
    (full F ts u v h).2 ht (z j) (fun i => cross i j) a ha
  obtain ⟨s, hlen, _, splitEq⟩ := split_term (K := K) hb
  have shorter : ∀ i j, dot s (w i) (z j) = if i = j then 1 else 0 := by
    intro i j
    have eq := g i j
    rw [splitEq (w i) (z j), za j] at eq
    calc
      _ = w i a * 0 + dot s (w i) (z j) := by grind
      _ = _ := eq
  have b := (full F s w z shorter).1
  omega

/-- The three coefficient tables for one scalar multiplication. -/
structure Channel (K : Type) (n : Nat) where
  a : Fin n → Fin n → K
  b : Fin n → Fin n → K
  c : Fin n → Fin n → K

abbrev Bank (K : Type) (n : Nat) := List (Channel K n)

/-- Coefficient identity for the trilinear form trace(ABC). -/
def Exact (ts : Bank K n) : Prop :=
  ∀ i j l k r s : Fin n,
    dot ts (fun t => t.a i j * t.b l k) (fun t => t.c r s) =
      if j = l ∧ k = r ∧ i = s then 1 else 0

variable [DecidableEq K]

/-- Count positions, including repeated terms, with nonzero first-leg weight. -/
def active (i j : Fin n) : Bank K n → Bank K n
  | [] => []
  | t :: ts => if t.a i j = 0 then active i j ts else t :: active i j ts

private theorem restrict (ts : Bank K n) (i j l k r s : Fin n) :
    dot (active i j ts) (fun t => t.a i j * t.b l k) (fun t => t.c r s) =
      dot ts (fun t => t.a i j * t.b l k) (fun t => t.c r s) := by
  induction ts with
  | nil => rfl
  | cons t ts ih =>
    by_cases e : t.a i j = 0
    · simp only [active, ite_eq_left e, ih, dot]
      rw [e]
      grind
    · simp only [active, ite_eq_right e, dot, ih]

omit [DecidableEq K] in
private theorem swap (ts : Bank K n) (i j l k r s : Fin n) :
    dot ts (fun t => t.a i j * t.c r s) (fun t => t.b l k) =
      dot ts (fun t => t.a i j * t.b l k) (fun t => t.c r s) := by
  induction ts with
  | nil => rfl
  | cons t ts ih => simp only [dot, ih]; grind

private theorem rightRows {ts : Bank K n} (h : Exact ts) (i j s k r : Fin n) :
    dot (active i j ts) (fun t => t.a i j * t.b j k) (fun t => t.c r s) =
      if k = r ∧ i = s then 1 else 0 := by
  rw [restrict, h i j j k r s]
  simp

private theorem leftRows {ts : Bank K n} (h : Exact ts) (i j l k r : Fin n) :
    dot (active i j ts) (fun t => t.a i j * t.c k i) (fun t => t.b l r) =
      if j = l ∧ r = k then 1 else 0 := by
  rw [swap, restrict, h i j l r k i]
  simp

/-- Each individual entry on the first leg touches at least n channels. -/
theorem entry_floor (F : FieldLaws K) {ts : Bank K n} (h : Exact ts) (i j : Fin n) :
    n ≤ (active i j ts).length :=
  (full F (active i j ts) (fun k t => t.a i j * t.b j k) (fun r t => t.c r i)
    (fun k r => by simpa using rightRows h i j i k r)).1

/-- Two entries attaining that floor cannot share a term. -/
theorem tight_unique (F : FieldLaws K) {ts : Bank K n} (h : Exact ts)
    (i j s l : Fin n) (ht : n = (active i j ts).length)
    (hs : n = (active s l ts).length)
    (a : Channel K n) (ha : a ∈ active i j ts) (hb : a ∈ active s l ts) :
    i = s ∧ j = l := by
  constructor
  · apply Classical.byContradiction
    intro ne
    exact apart F (active i j ts) (active s l ts)
      (fun k t => t.a i j * t.b j k) (fun r t => t.c r i)
      (fun k t => t.a s l * t.b l k) (fun r t => t.c r s)
      (fun k r => by simpa using rightRows h i j i k r)
      (fun k r => by simpa using rightRows h s l s k r)
      (fun k r => by simpa [ne] using rightRows h i j s k r) ht hs a ha hb
  · apply Classical.byContradiction
    intro ne
    exact apart F (active i j ts) (active s l ts)
      (fun k t => t.a i j * t.c k i) (fun r t => t.b j r)
      (fun k t => t.a s l * t.c k s) (fun r t => t.b l r)
      (fun k r => by simpa [eq_comm] using leftRows h i j j k r)
      (fun k r => by simpa [eq_comm] using leftRows h s l l k r)
      (fun k r => by simpa [ne] using leftRows h i j l k r) ht hs a ha hb

private def total {B : Type} (f : B → Nat) : List B → Nat
  | [] => 0
  | x :: xs => f x + total f xs

private theorem sum_add {B : Type} (f g : B → Nat) (xs : List B) :
    total (fun x => f x + g x) xs = total f xs + total g xs := by
  induction xs with
  | nil => rfl
  | cons x xs ih => simp only [total, ih]; omega

private theorem sum_zero {B : Type} (f : B → Nat) (xs : List B)
    (h : ∀ x ∈ xs, f x = 0) : total f xs = 0 := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    rw [total, h x (by simp), ih (fun y hy => h y (by simp [hy]))]

private theorem sum_bound {B : Type} (f : B → Nat) (xs : List B) (k : Nat)
    (h : ∀ x ∈ xs, k ≤ f x) :
    xs.length * k ≤ total f xs ∧
      (total f xs ≤ xs.length * k → ∀ x ∈ xs, f x = k) := by
  induction xs with
  | nil => simp [total]
  | cons x xs ih =>
    have hx := h x (by simp)
    obtain ⟨lo, eq⟩ := ih (fun y hy => h y (by simp [hy]))
    rw [total, List.length_cons, Nat.succ_mul]
    refine ⟨by omega, ?_⟩
    intro hi y hy
    rcases List.mem_cons.mp hy with e | he
    · rw [e]; omega
    · exact eq (by omega) y he

private theorem sum_cap {B : Type} (f : B → Nat) (xs : List B) (k : Nat)
    (h : ∀ x ∈ xs, f x ≤ k) : total f xs ≤ xs.length * k := by
  induction xs with
  | nil => simp [total]
  | cons x xs ih =>
    have hx := h x (by simp)
    have ht := ih (fun y hy => h y (by simp [hy]))
    rw [total, List.length_cons, Nat.succ_mul]
    omega

private theorem sum_one {B : Type} (f : B → Nat) (xs : List B) (hd : xs.Nodup)
    (h : ∀ x ∈ xs, f x ≤ 1)
    (u : ∀ x ∈ xs, ∀ y ∈ xs, f x ≠ 0 → f y ≠ 0 → x = y) : total f xs ≤ 1 := by
  induction xs with
  | nil => simp [total]
  | cons x xs ih =>
    obtain ⟨hx, hd'⟩ := List.nodup_cons.mp hd
    rw [total]
    by_cases e : f x = 0
    · rw [e, Nat.zero_add]
      exact ih hd' (fun y hy => h y (by simp [hy]))
        (fun y hy z hz => u y (by simp [hy]) z (by simp [hz]))
    · have z : ∀ y ∈ xs, f y = 0 := by
        intro y hy
        apply Classical.byContradiction
        intro ne
        exact hx ((u x (by simp) y (by simp [hy]) e ne).symm ▸ hy)
      rw [sum_zero f xs z, Nat.add_zero]
      exact h x (by simp)

private def used (t : Channel K n) (i j : Fin n) : Nat := if t.a i j = 0 then 0 else 1

/-- Number of nonzero entries of the first coefficient matrix of a channel. -/
def width (t : Channel K n) : Nat :=
  total (fun i => total (used t i) (List.finRange n)) (List.finRange n)

/-- Total first-leg incidences, counting repeated terms with multiplicity. -/
def budget (ts : Bank K n) : Nat := total width ts

private theorem member {t : Channel K n} {ts : Bank K n} (ht : t ∈ ts)
    {i j : Fin n} (h : used t i j ≠ 0) : t ∈ active i j ts := by
  induction ts with
  | nil => cases ht
  | cons a ts ih =>
    rw [active]
    rcases List.mem_cons.mp ht with he | hm
    · subst a
      have ne : t.a i j ≠ 0 := fun e => h (by simp [used, e])
      rw [ite_eq_right ne]
      exact List.mem_cons.mpr (Or.inl rfl)
    · split
      · exact ih hm
      · exact List.mem_cons.mpr (Or.inr (ih hm))

private theorem rearrange (ts : Bank K n) :
    budget ts = total (fun i => total (fun j => (active i j ts).length)
      (List.finRange n)) (List.finRange n) := by
  induction ts with
  | nil =>
    change 0 = _
    symm
    apply sum_zero
    intro i _
    exact sum_zero _ _ (fun _ _ => rfl)
  | cons t ts ih =>
    have cnt (i j : Fin n) :
        (active i j (t :: ts)).length = used t i j + (active i j ts).length := by
      by_cases he : t.a i j = 0 <;> simp [active, used, he, Nat.add_comm]
    change width t + budget ts = _
    rw [ih]
    have row (i : Fin n) :
        total (fun j => (active i j (t :: ts)).length) (List.finRange n) =
          total (used t i) (List.finRange n) +
            total (fun j => (active i j ts).length) (List.finRange n) := by
      simp only [cnt]
      exact sum_add _ _ _
    simp only [row]
    exact (sum_add _ _ _).symm

private theorem aggregate (F : FieldLaws K) {ts : Bank K n} (h : Exact ts) :
    n ^ 3 ≤ budget ts ∧ (budget ts ≤ n ^ 3 → ∀ i j, n = (active i j ts).length) := by
  let row := fun i => total (fun j => (active i j ts).length) (List.finRange n)
  have perRow (i : Fin n) : n * n ≤ row i ∧
      (row i ≤ n * n → ∀ j, n = (active i j ts).length) := by
    have b := sum_bound (fun j => (active i j ts).length) (List.finRange n) n
      (fun j _ => entry_floor F h i j)
    rw [List.length_finRange] at b
    exact ⟨b.1, fun hi j => (b.2 hi j (List.mem_finRange j)).symm⟩
  have bound := sum_bound row (List.finRange n) (n * n) (fun i _ => (perRow i).1)
  rw [List.length_finRange] at bound
  have cube : n ^ 3 = n * (n * n) := by
    rw [Nat.pow_succ, Nat.pow_succ, Nat.pow_succ, Nat.pow_zero, Nat.one_mul, Nat.mul_assoc]
  rw [rearrange, cube]
  refine ⟨bound.1, ?_⟩
  intro le i
  exact (perRow i).2 (Nat.le_of_eq (bound.2 le i (List.mem_finRange i)))

/-- The first interface of any exact decomposition has at least n³ incidences. -/
theorem cubic_floor (F : FieldLaws K) {ts : Bank K n} (h : Exact ts) :
    n ^ 3 ≤ budget ts :=
  (aggregate F h).1

private theorem tight_cap (F : FieldLaws K) {ts : Bank K n} (h : Exact ts)
    (tight : ∀ i j, n = (active i j ts).length) (t : Channel K n) (ht : t ∈ ts) :
    width t ≤ 1 := by
  have unique (i j s l : Fin n) (a : used t i j ≠ 0) (b : used t s l ≠ 0) :
      i = s ∧ j = l :=
    tight_unique F h i j s l (tight i j) (tight s l) t (member ht a) (member ht b)
  have someCol (i : Fin n) (hi : total (used t i) (List.finRange n) ≠ 0) :
      ∃ j, used t i j ≠ 0 := by
    apply Classical.byContradiction
    intro no
    exact hi (sum_zero _ _ (fun j _ => Classical.byContradiction (fun ne => no ⟨j,ne⟩)))
  unfold width
  apply sum_one _ _ (List.nodup_finRange n)
  · intro i _
    apply sum_one _ _ (List.nodup_finRange n)
    · intro j _
      unfold used
      split <;> decide
    · exact fun j _ l _ a b => (unique i j i l a b).2
  · intro i _ s _ a b
    obtain ⟨j, hj⟩ := someCol i a
    obtain ⟨l, hl⟩ := someCol s b
    exact (unique i j s l hj hl).1

/-- Saving even one scalar product forces strictly more than n³ incidences. -/
theorem strict_floor (F : FieldLaws K) {ts : Bank K n} (h : Exact ts)
    (compressed : ts.length < n ^ 3) : n ^ 3 < budget ts := by
  apply Nat.lt_of_not_ge
  intro small
  have tight := (aggregate F h).2 small
  have c : budget ts ≤ ts.length * 1 := sum_cap width ts 1 (tight_cap F h tight)
  rw [Nat.mul_one] at c
  have b := cubic_floor F h
  omega

/-- At side s⁴, using at most s⁹ channels forces a first-leg form with
more than s³ nonzero coefficients, assuming s > 1. This is a conditional
obstruction and supplies no such exact decomposition. -/
theorem exceeds_crossing (F : FieldLaws K) {s : Nat} (hs : 1 < s)
    {ts : Bank K (s ^ 4)} (h : Exact ts) (few : ts.length ≤ s ^ 9) :
    ∃ t ∈ ts, s ^ 3 < width t := by
  have size : (s ^ 4) ^ 3 = s ^ 9 * s ^ 3 := by
    rw [← Nat.pow_mul, show 4 * 3 = 9 + 3 from rfl, Nat.pow_add]
  have small : ts.length < (s ^ 4) ^ 3 := by
    rw [← Nat.pow_mul]
    exact Nat.lt_of_le_of_lt few (Nat.pow_lt_pow_of_lt hs (by decide))
  have strict := strict_floor F h small
  apply Classical.byContradiction
  intro no
  have cap : budget ts ≤ ts.length * s ^ 3 :=
    sum_cap width ts _ (fun t ht => Nat.le_of_not_gt (fun g => no ⟨t, ht, g⟩))
  rw [size] at strict
  exact Nat.not_le_of_lt strict (Nat.le_trans cap (Nat.mul_le_mul_right _ few))

#print axioms entry_floor
#print axioms tight_unique
#print axioms cubic_floor
#print axioms strict_floor
#print axioms exceeds_crossing

end ChannelIncidence
