-- SPDX-License-Identifier: Apache-2.0
/-!
# A calibration bound for a sum of local records

Integer coordinates with denominator-cleared inequalities. The first
certificate bounds a triangle contraction, including the reshaped
projectors of the matrix trace problem. The second works in any finite
list of orthonormal coordinates. Each event has a predictor with the
same pairing against its response as the target has. Given a lower
bound on excess risk from calibration, the sum of predictor energies
bounds the attainable accuracy. No assumption of exact recovery.

The Gaussian interpretation of the predictors, the covariance model
and the identification of a spatial clock are in CALIBRATED_MESH.md.
-/

namespace RecordNoise

variable {I J K S : Type}

def total : List I → (I → Int) → Int
  | [], _ => 0
  | x :: rest, f => f x + total rest f

private theorem monotone (xs : List I) (f g : I → Int)
    (h : ∀ x ∈ xs, f x ≤ g x) : total xs f ≤ total xs g := by
  induction xs with
  | nil => exact Int.le_refl _
  | cons x xs ih =>
    rw [List.forall_mem_cons] at h
    exact Int.add_le_add h.1 (ih h.2)

private theorem nonneg (xs : List I) (f : I → Int)
    (h : ∀ x ∈ xs, 0 ≤ f x) : 0 ≤ total xs f := by
  induction xs with
  | nil => simp [total]
  | cons x xs ih =>
    rw [List.forall_mem_cons] at h
    exact Int.add_nonneg h.1 (ih h.2)

private theorem factor (xs : List I) (f : I → Int) (k : Int) :
    total xs (fun i => k * f i) = k * total xs f := by
  induction xs with
  | nil => simp [total]
  | cons x xs ih => simp only [total, ih]; grind

def dot (xs : List I) (f g : I → Int) : Int :=
  total xs (fun i => f i * g i)

def sq (xs : List I) (f : I → Int) : Int := total xs (fun i => (f i)^2)

private theorem positive_sq (xs : List I) (f : I → Int) : 0 ≤ sq xs f :=
  nonneg xs _ (fun _ _ => Int.pow_nonneg_of_even (by decide))

private theorem expansion (xs : List I) (f g : I → Int) (a b : Int) :
    sq xs (fun i => a*f i - b*g i) =
      a^2 * sq xs f - 2*a*b*dot xs f g + b^2 * sq xs g := by
  unfold sq dot
  induction xs with
  | nil => simp [total]
  | cons x xs ih => simp only [total, ih]; grind

theorem cauchy (xs : List I) (f g : I → Int) :
    (dot xs f g)^2 ≤ sq xs f * sq xs g := by
  induction xs with
  | nil => simp [dot, sq, total]
  | cons x xs ih =>
    have h := positive_sq xs (fun i => g x*f i - f x*g i)
    rw [expansion] at h
    have aux : sq (x :: xs) f * sq (x :: xs) g - (dot (x :: xs) f g)^2 =
        sq xs f * sq xs g - (dot xs f g)^2 +
          ((g x)^2 * sq xs f - 2*g x*f x*dot xs f g + (f x)^2 * sq xs g) := by
      simp only [sq, dot, total]
      grind
    apply Int.le_of_sub_nonneg
    rw [aux]
    exact Int.add_nonneg (Int.sub_nonneg_of_le ih) h

def frob (xs : List I) (ys : List J) (a : I → J → Int) : Int :=
  total xs (fun i => sq ys (a i))

private theorem frob_nonneg (xs : List I) (ys : List J) (a : I → J → Int) :
    0 ≤ frob xs ys a := nonneg xs _ (fun i _ => positive_sq ys (a i))

private theorem product (xs : List I) (ys : List J) (zs : List K)
    (a : I → J → Int) (b : K → J → Int) :
    frob xs zs (fun i k => dot ys (a i) (b k)) ≤ frob xs ys a * frob zs ys b := by
  have row (i : I) :
      sq zs (fun k => dot ys (a i) (b k)) ≤ sq ys (a i) * frob zs ys b := by
    unfold frob
    rw [← factor]
    exact monotone zs _ _ (fun k _ => cauchy ys (a i) (b k))
  calc
    _ ≤ total xs (fun i => frob zs ys b * sq ys (a i)) := by
      apply monotone
      intro i _
      rw [Int.mul_comm]
      exact row i
    _ = _ := by unfold frob; rw [factor, Int.mul_comm]

private theorem flatten (xs : List I) (zs : List K) (f : I → K → Int) :
    total (xs.flatMap (fun i => zs.map (fun k => (i,k)))) (fun t => f t.1 t.2) =
      total xs (fun i => total zs (f i)) := by
  have app (us vs : List (I × K)) (g : I × K → Int) :
      total (us ++ vs) g = total us g + total vs g := by
    induction us with
    | nil => simp [total]
    | cons i us ih => simp only [List.cons_append, total, ih, Int.add_assoc]
  have row (i : I) :
      total (zs.map (fun k => (i,k))) (fun t => f t.1 t.2) = total zs (f i) := by
    induction zs with
    | nil => rfl
    | cons k ks ih => simp only [List.map_cons, total, ih]
  induction xs with
  | nil => rfl
  | cons i xs ih => simp only [List.flatMap_cons, app, row, ih, total]

/-- Frobenius bound on the cycle. Store the second and third matrices
in transposed order so each inner product runs over rows. -/
theorem triangle (xs : List I) (ys : List J) (zs : List K)
    (a : I → J → Int) (b : K → J → Int) (c : I → K → Int) :
    (total xs (fun i => dot zs (fun k => dot ys (a i) (b k)) (c i)))^2 ≤
      frob xs ys a * frob zs ys b * frob xs zs c := by
  let d (i : I) (k : K) := dot ys (a i) (b k)
  have bound (us : List I) :
      (total us (fun i => dot zs (d i) (c i)))^2 ≤ frob us zs d * frob us zs c := by
    have h := cauchy (us.flatMap (fun i => zs.map (fun k => (i,k))))
      (fun t => d t.1 t.2) (fun t => c t.1 t.2)
    unfold dot sq at h
    rw [flatten us zs (fun i k => d i k * c i k),
        flatten us zs (fun i k => (d i k)^2), flatten us zs (fun i k => (c i k)^2)] at h
    exact h
  exact Int.le_trans (bound xs) (Int.mul_le_mul_of_nonneg_right
    (product xs ys zs a b) (frob_nonneg xs zs c))

/-- Local response, its sum, and predictors. All share the same
coordinate list. The predictor is needed only for a pairing identity. -/
def response (ss : List S) (f : S → I → Int) (i : I) : Int :=
  total ss (fun s => f s i)

def cost (xs : List I) (ss : List S) (f : S → I → Int) : Int :=
  total ss (fun s => sq xs (f s))

def loss (xs : List I) (ss : List S) (y : I → Int) (f : S → I → Int)
    (w v : Int) : Int :=
  w * sq xs (fun i => response ss f i - y i) + v * cost xs ss f

private theorem dot_sum (xs : List I) (ss : List S) (f : S → I → Int) (y : I → Int) :
    dot xs (response ss f) y = total ss (fun s => dot xs (f s) y) := by
  have linear (a b : I → Int) :
      dot xs (fun i => a i + b i) y = dot xs a y + dot xs b y := by
    unfold dot
    induction xs with
    | nil => simp [total]
    | cons x xs ih => simp only [total, ih]; grind
  induction ss with
  | nil =>
    clear linear
    unfold response dot
    induction xs with
    | nil => rfl
    | cons x xs ih => simpa [total] using ih
  | cons s ss ih =>
    change dot xs (fun i => f s i + response ss f i) y =
      dot xs (f s) y + total ss (fun z => dot xs (f z) y)
    rw [linear, ih]

private theorem residual (xs : List I) (ss : List S) (y : I → Int) (f u : S → I → Int)
    (pair : ∀ s ∈ ss, dot xs (f s) (u s) = dot xs (f s) y) (D b : Int) :
    cost xs ss (fun s i => D*f s i - b*u s i) =
      D^2 * cost xs ss f - 2*D*b*dot xs (response ss f) y + b^2 * cost xs ss u := by
  rw [dot_sum]
  unfold cost
  induction ss with
  | nil => simp [total]
  | cons s ss ih =>
    rw [List.forall_mem_cons] at pair
    simp only [total, ih pair.2]
    rw [expansion xs (f s) (u s) D b, pair.1]
    grind

/-- Exact sum-of-squares gap for calibration variance v/w. The loss
here has been multiplied by w. M is a budget for the sum of predictor
energies. The equality itself holds even before bounding that sum. -/
theorem gap (xs : List I) (ss : List S) (y : I → Int) (f u : S → I → Int)
    (pair : ∀ s ∈ ss, dot xs (f s) (u s) = dot xs (f s) y)
    (w v M N D : Int) (energy : N = sq xs y) (den : D = w*M + v*N) :
    D * (D * loss xs ss y f w v - w*v*N^2) =
      w * sq xs (fun i => D * response ss f i - w*M*y i) +
      v * cost xs ss (fun s i => D*f s i - w*N*u s i) +
      v * (w*N)^2 * (M - cost xs ss u) := by
  have base := expansion xs (response ss f) y 1 1
  simp only [Int.one_mul] at base
  unfold loss
  rw [base, expansion xs (response ss f) y D (w*M), residual xs ss y f u pair, ← energy, den]
  grind

/-- The finite calibration floor with a lower variance bound.
Risk is scaled by w, the denominator of the variance. -/
theorem floor (xs : List I) (ss : List S) (y : I → Int) (f u : S → I → Int)
    (pair : ∀ s ∈ ss, dot xs (f s) (u s) = dot xs (f s) y)
    {w v M N risk : Int} (hw : 0 < w) (hv : 0 < v)
    (energy : N = sq xs y) (hn : 0 < N)
    (budget : cost xs ss u ≤ M) (cal : loss xs ss y f w v ≤ risk) :
    w*v*N^2 ≤ (w*M + v*N) * risk := by
  have hw' := Int.le_of_lt hw
  have hv' := Int.le_of_lt hv
  have hcost (g : S → I → Int) : 0 ≤ cost xs ss g :=
    nonneg ss _ (fun s _ => positive_sq xs (g s))
  have hm := Int.le_trans (hcost u) budget
  have hd : 0 < w*M + v*N := Int.lt_of_lt_of_le (Int.mul_pos hv hn)
    (Int.le_add_of_nonneg_left (Int.mul_nonneg hw' hm))
  refine Int.le_trans ?_ (Int.mul_le_mul_of_nonneg_left cal (Int.le_of_lt hd))
  apply Int.le_of_sub_nonneg
  refine Int.nonneg_of_mul_nonneg_right ?_ hd
  rw [gap xs ss y f u pair w v M N _ energy rfl]
  exact Int.add_nonneg (Int.add_nonneg (Int.mul_nonneg hw' (positive_sq xs _))
    (Int.mul_nonneg hv' (hcost _))) (Int.mul_nonneg
      (Int.mul_nonneg hv' (Int.pow_nonneg_of_even (by decide))) (Int.sub_nonneg_of_le budget))

/-- Unit variance and relative mean-square error at most one half
require total predictive budget at least the energy of the target. -/
theorem half (xs : List I) (ss : List S) (y : I → Int) (f u : S → I → Int)
    (pair : ∀ s ∈ ss, dot xs (f s) (u s) = dot xs (f s) y)
    {M N risk : Int} (energy : N = sq xs y) (hn : 0 < N)
    (budget : cost xs ss u ≤ M) (cal : loss xs ss y f 1 1 ≤ risk)
    (accuracy : 2*risk ≤ N) : N ≤ M := by
  have h := floor xs ss y f u pair (w := 1) (v := 1) (by decide) (by decide) energy hn budget cal
  have hc : 0 ≤ cost xs ss u := nonneg ss _ (fun s _ => positive_sq xs _)
  have aux := Int.mul_le_mul_of_nonneg_left accuracy
    (Int.add_nonneg (Int.le_trans hc budget) (Int.le_of_lt hn))
  apply Int.le_of_sub_nonneg
  refine Int.nonneg_of_mul_nonneg_right ?_ hn
  have eq : N*(M-N) = ((M+N)*N - (M+N)*(2*risk)) +
      2*((1*M+1*N)*risk - 1*1*N^2) := by grind
  rw [eq]
  omega

/-- One bounded predictor per event. To clear a common denominator L
of the response and predictor coordinates, multiply all coordinates
(including the target) by L and use scale = L². The original trace
has energy n³. Both risk and the per-event energy cap scale by L².
The count is an upper bound, so idle events are free. -/
theorem crossing (xs : List I) (ss : List S) (y : I → Int) (f u : S → I → Int)
    (pair : ∀ s ∈ ss, dot xs (f s) (u s) = dot xs (f s) y)
    {n width sites : Nat} {risk scale : Int} (hs : 0 < scale)
    (energy : scale * ((n^3 : Nat) : Int) = sq xs y) (hn : 0 < n)
    (predict : ∀ s ∈ ss, sq xs (u s) ≤ scale)
    (cal : loss xs ss y f 1 1 ≤ risk) (accuracy : 2*risk ≤ scale * ((n^3 : Nat) : Int))
    (events : ss.length ≤ sites * width) (volume : sites ≤ width^3) :
    n^3 ≤ width^4 := by
  have cap (ts : List S) (h : ∀ s ∈ ts, sq xs (u s) ≤ scale) :
      cost xs ts u ≤ scale * (ts.length : Int) := by
    unfold cost
    induction ts with
    | nil => simp [total]
    | cons s ts ih =>
      rw [List.forall_mem_cons] at h
      have step := Int.add_le_add h.1 (ih h.2)
      simp only [total, List.length_cons, Int.natCast_succ]
      calc
        _ ≤ scale + scale * (ts.length : Int) := step
        _ = scale * ((ts.length : Int) + 1) := by grind
  have h := half xs ss y f u pair energy
    (Int.mul_pos hs (Int.ofNat_lt.mpr (Nat.pow_pos hn))) (cap ss predict) cal accuracy
  have bound : ((n^3 : Nat) : Int) ≤ (ss.length : Int) := by
    apply Int.le_of_sub_nonneg
    refine Int.nonneg_of_mul_nonneg_right ?_ hs
    calc
      0 ≤ scale * (ss.length : Int) - scale * ((n^3 : Nat) : Int) := Int.sub_nonneg_of_le h
      _ = scale * ((ss.length : Int) - ((n^3 : Nat) : Int)) := by grind
  have count := Int.ofNat_le.mp bound
  calc
    n^3 ≤ sites * width := Nat.le_trans count events
    _ ≤ width^3 * width := Nat.mul_le_mul_right _ volume
    _ = width^4 := (Nat.pow_succ width 3).symm

/-- All hypotheses of crossing hold with equality at the one-event
endpoint. The unit-variance optimal response is half the target,
so multiply the coordinates by two and energies by four. -/
theorem crossing_witness :
    let xs := [()]
    let ss := [()]
    let y : Unit → Int := fun _ => 2
    let f : Unit → Unit → Int := fun _ _ => 1
    let u : Unit → Unit → Int := fun _ => y
    let n : Nat := 1
    let scale : Int := 4
    let risk : Int := 2
    (∀ s ∈ ss, dot xs (f s) (u s) = dot xs (f s) y) ∧
    0 < scale ∧ scale * ((n^3 : Nat) : Int) = sq xs y ∧ 0 < n ∧
    (∀ s ∈ ss, sq xs (u s) ≤ scale) ∧
    loss xs ss y f 1 1 ≤ risk ∧ 2*risk ≤ scale * ((n^3 : Nat) : Int) ∧
    ss.length ≤ 1 * 1 ∧ (1 : Nat) ≤ 1^3 := by
  dsimp only
  exact ⟨fun _ _ => rfl, by decide, by decide, by decide,
    fun _ _ => show sq [()] (fun _ => 2) ≤ 4 by decide,
    by decide, by decide, by decide, by decide⟩

end RecordNoise

#print axioms RecordNoise.cauchy
#print axioms RecordNoise.triangle
#print axioms RecordNoise.gap
#print axioms RecordNoise.floor
#print axioms RecordNoise.half
#print axioms RecordNoise.crossing
#print axioms RecordNoise.crossing_witness
