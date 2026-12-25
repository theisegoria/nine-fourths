-- SPDX-License-Identifier: Apache-2.0
import Unification.RegistrationHeat.KrausBound

/-!
# When does a pinching produce the full entropy of its label?

Optional standalone check for nine-fourths #311. From `lean/mathlib` run
`lake build Unification.RegistrationHeat.KrausBound`, then
`lake env lean ../../checks/PinchEquality.lean`.

The shortfall in `vonNeumann_pinch_sub_le` is the sum of two nonnegative terms.
For the spectral resolution in `branchMatrix`, equality requires both that
the spectral index and label be independent and that the projected spectral
columns be mutually orthogonal. Each occupied block must therefore have
room for the full rank of the input. No division by a label probability or
assumption of simple spectrum is needed. With repeated eigenvalues, the two terms
can depend on the chosen eigenbasis even though their sum does not.

For a given state, use `pinch_gain_eq_label_iff_compression`. For existence
at a prescribed positive rank and label law, use `exists_pinch_eq_iff`.
The latter constructs a normalized projector onto an embedded rank space.
-/

namespace Unification.RegistrationCore

open MeasurementAsErasure Matrix Landauer
open scoped ComplexOrder

noncomputable section

variable {ι β : Type*} [Fintype ι] [DecidableEq ι] [Fintype β] [DecidableEq β]
  (blk : ι → β) (ρ : DensityMatrix ι)

/-- The two Gram matrices of the branch columns have the same spectral entropy. -/
theorem branchGram_entropy :
    vonNeumannEntropy (branchGram blk ρ) = vonNeumannEntropy (pinchDensity blk ρ) := by
  symm
  rw [vonNeumannEntropy_eq_specEntropy, vonNeumannEntropy_eq_specEntropy,
    specEntropy_congr _ (isHermitian_mul_conjTranspose_self (branchMatrix blk ρ))
      (by rw [pinchDensity_mat, branchMatrix_mul_conjTranspose]),
    specEntropy_mul_conjTranspose]
  rfl

/-- The label entropy minus the entropy gain splits into classical mutual information
and the relative entropy lost by removing off-diagonal entries of the branch Gram matrix. -/
theorem pinch_deficit_eq :
    shannonEntropy (blockDist blk ρ) -
        (vonNeumannEntropy (pinchDensity blk ρ) - vonNeumannEntropy ρ) =
      mutualInfo (diagDist (branchGram blk ρ)) +
        quantumRelEnt (branchGram blk ρ) (pinchDensity id (branchGram blk ρ)) := by
  have h : shannonEntropy (fstDist (diagDist (branchGram blk ρ))) =
      vonNeumannEntropy ρ := by
    unfold shannonEntropy vonNeumannEntropy
    exact Finset.sum_congr rfl fun j _ => by rw [branchGram_fst]
  rw [← vonNeumann_pinch_sub_eq_relEnt, show vonNeumannEntropy (pinchDensity id (branchGram blk ρ)) =
    shannonEntropy (diagDist (branchGram blk ρ)) from vonNeumann_pinch_id _,
    mutualInfo, branchGram_snd, branchGram_entropy,
    shannonEntropy_eq_add_condEntropy (diagDist (branchGram blk ρ)), h]
  ring

/-- Saturation is equivalent to a diagonal Gram matrix and a product diagonal. -/
theorem pinch_gain_eq_label_iff :
    vonNeumannEntropy (pinchDensity blk ρ) - vonNeumannEntropy ρ =
      shannonEntropy (blockDist blk ρ) ↔
    IsBlockDiagonal id (branchGram blk ρ).mat ∧
      diagDist (branchGram blk ρ) =
        (fstDist (diagDist (branchGram blk ρ))).prod (blockDist blk ρ) := by
  let G := branchGram blk ρ
  have hi : mutualInfo (diagDist G) = 0 ↔
      diagDist G = (fstDist (diagDist G)).prod (blockDist blk ρ) := by
    rw [mutualInfo, sub_eq_zero, eq_comm, condEntropy_eq_iff_indep]
    rw [show sndDist (diagDist G) = blockDist blk ρ from branchGram_snd blk ρ]
  have hd : quantumRelEnt G (pinchDensity id G) = 0 ↔ IsBlockDiagonal id G.mat := by
    rw [← vonNeumann_pinch_sub_eq_relEnt, sub_eq_zero, vonNeumann_pinch_eq_iff]
  have hn := (quantumRelEnt_nonneg_and_eq_zero_iff (ρ := G) (σ := pinchDensity id G)
    (ker_pinch_le_ker id G)).1
  rw [eq_comm, ← sub_eq_zero, pinch_deficit_eq]
  exact (add_eq_zero_iff_of_nonneg (mutualInfo_nonneg (diagDist G)) hn).trans
    ((and_comm).trans (and_congr hd hi))

/-- Fix one label in the Gram matrix. Its slice must be the product of
the label probability and the diagonal matrix of spectral weights. -/
theorem pinch_gain_eq_label_iff_slices :
    vonNeumannEntropy (pinchDensity blk ρ) - vonNeumannEntropy ρ =
      shannonEntropy (blockDist blk ρ) ↔
    ∀ (b : β) (j k : ι), (branchGram blk ρ).mat (j, b) (k, b) =
      if j = k then ((blockDist blk ρ).prob b : ℂ) * (ρ.isHermitian.eigenvalues j : ℂ)
      else 0 := by
  rw [pinch_gain_eq_label_iff]
  constructor
  · rintro ⟨hd, hi⟩ b j k
    by_cases hjk : j = k
    · subst k
      rw [ite_eq_left rfl, ← (branchGram blk ρ).diag_eq_ofReal]
      change (((diagDist (branchGram blk ρ)).prob (j, b) : ℝ) : ℂ) = _
      rw [hi]
      simp only [ProbDist.prod, branchGram_fst, Complex.ofReal_mul, mul_comm]
    · rw [ite_eq_right hjk]
      exact hd _ _ (fun h => hjk (congrArg Prod.fst h))
  · intro h
    constructor
    · rintro ⟨j, b⟩ ⟨k, c⟩ hne
      by_cases he : b = c
      · subst c
        rw [h, ite_eq_right (show j ≠ k from fun e => hne (by simp [e]))]
      · change ((branchMatrix blk ρ)ᴴ * branchMatrix blk ρ) (j, b) (k, c) = 0
        rw [Matrix.mul_apply]
        refine Finset.sum_eq_zero fun i _ => ?_
        by_cases hi : blk i = b
        · have hc : blk i ≠ c := fun e => he (hi.symm.trans e)
          simp [conjTranspose_apply, branchMatrix, hc]
        · simp [conjTranspose_apply, branchMatrix, hi]
    · ext ⟨j, b⟩
      change ((branchGram blk ρ).mat (j, b) (j, b)).re =
        (fstDist (diagDist (branchGram blk ρ))).prob j * (blockDist blk ρ).prob b
      rw [h, ite_eq_left rfl, branchGram_fst, ← Complex.ofReal_mul, Complex.ofReal_re, mul_comm]

omit [DecidableEq ι] in
/-- Sandwiching with a density matrix can be tested using any rectangular factor.
The two implications use no inverse, including on the kernel. -/
theorem sandwich_factor_iff {κ : Type*} [Fintype κ] (W : Matrix ι κ ℂ) (B : Matrix ι ι ℂ) :
    (W * Wᴴ) * B * (W * Wᴴ) = 0 ↔ Wᴴ * B * W = 0 := by
  rw [mul_self_mul_conjTranspose_eq_zero, Matrix.mul_assoc (W * Wᴴ),
    self_mul_conjTranspose_mul_eq_zero, Matrix.mul_assoc]

/-- An eigenbasis-free equality test. Each projector acts as its label probability
when compressed to the support of the input. It suffices to test the displayed
matrix identities, including for states of deficient rank. -/
theorem pinch_gain_eq_label_iff_compression :
    vonNeumannEntropy (pinchDensity blk ρ) - vonNeumannEntropy ρ =
      shannonEntropy (blockDist blk ρ) ↔
    ∀ b, ρ.mat * blockProj blk b * ρ.mat =
      ((blockDist blk ρ).prob b : ℂ) • (ρ.mat * ρ.mat) := by
  let U := ρ.isHermitian.eigenvectorUnitary.val
  let D := diagonal (fun j => ((Real.sqrt (ρ.isHermitian.eigenvalues j) : ℝ) : ℂ))
  let W := U * D
  have hW : W * Wᴴ = ρ.mat := by
    conv_rhs => rw [spectral_mat ρ]
    unfold W
    rw [conjTranspose_mul, ← Matrix.mul_assoc, Matrix.mul_assoc U,
      show D * Dᴴ = _ from sqrtDiag_mul_conjTranspose ρ]
  have hw : Wᴴ * W =
      diagonal (fun j => (ρ.isHermitian.eigenvalues j : ℂ)) := by
    have hU : Uᴴ * U = 1 := ρ.isHermitian.eigenvectorUnitary.2.1
    unfold W
    rw [conjTranspose_mul, Matrix.mul_assoc, ← Matrix.mul_assoc Uᴴ, hU, Matrix.one_mul]
    unfold D
    rw [diagonal_conjTranspose, diagonal_mul_diagonal]
    congr 1
    funext j
    rw [Pi.star_apply, mul_comm]
    exact sqrt_mul_star ρ j
  have hg (b : β) (j k : ι) :
      (Wᴴ * blockProj blk b * W) j k = (branchGram blk ρ).mat (j, b) (k, b) := by
    change _ = ((branchMatrix blk ρ)ᴴ * branchMatrix blk ρ) (j, b) (k, b)
    rw [Matrix.mul_assoc, Matrix.mul_apply, Matrix.mul_apply]
    refine Finset.sum_congr rfl fun i _ => ?_
    by_cases hi : blk i = b <;>
      simp [conjTranspose_apply, W, D, U, blockProj, branchMatrix, diagonal_mul, mul_diagonal, hi]
  rw [pinch_gain_eq_label_iff_slices]
  apply forall_congr'
  intro b
  let p : ℂ := (blockDist blk ρ).prob b
  have h := sandwich_factor_iff W (blockProj blk b - p • (1 : Matrix ι ι ℂ))
  rw [hW] at h
  simp only [Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_smul, Matrix.smul_mul,
    Matrix.mul_one, sub_eq_zero] at h
  rw [h, hw, ← Matrix.ext_iff]
  apply forall_congr'
  intro j
  apply forall_congr'
  intro k
  by_cases he : j = k <;> simp [hg, he, p]

/-- A positive-probability block must contain at least as many basis states
as there are nonzero eigenvalues of the input. -/
theorem rank_le_block_card_of_pinch_eq
    (heq : vonNeumannEntropy (pinchDensity blk ρ) - vonNeumannEntropy ρ =
      shannonEntropy (blockDist blk ρ)) (b : β) (hb : (blockDist blk ρ).prob b ≠ 0) :
    ρ.mat.rank ≤ (Finset.univ.filter fun i => blk i = b).card := by
  classical
  have h := (pinch_gain_eq_label_iff_compression blk ρ).mp heq b
  have hp : ((blockDist blk ρ).prob b : ℂ) ≠ 0 := by exact_mod_cast hb
  calc
    ρ.mat.rank = (ρ.mat * ρ.mat).rank := by
      simpa only [ρ.isHermitian.eq] using (rank_conjTranspose_mul_self ρ.mat).symm
    _ = (ρ.mat * blockProj blk b * ρ.mat).rank := by
      rw [h, rank_smul_of_mem_nonZeroDivisors _ (mem_nonZeroDivisors_of_ne_zero hp)]
    _ ≤ (blockProj blk b).rank := (rank_mul_le_left _ _).trans (rank_mul_le_right _ _)
    _ = _ := by simp [blockProj, rank_diagonal, Fintype.card_subtype]

/-- An occupied block smaller than the input rank forces a strict entropy bound. -/
theorem pinch_gain_lt_label_of_small_block (b : β) (hb : (blockDist blk ρ).prob b ≠ 0)
    (h : (Finset.univ.filter fun i => blk i = b).card < ρ.mat.rank) :
    vonNeumannEntropy (pinchDensity blk ρ) - vonNeumannEntropy ρ <
      shannonEntropy (blockDist blk ρ) :=
  lt_of_le_of_ne (vonNeumann_pinch_sub_le blk ρ)
    fun heq => h.not_ge (rank_le_block_card_of_pinch_eq blk ρ heq b hb)

/-- Embed a copy of the rank space in each occupied block. The resulting
isometry has the prescribed squared projection onto every label. -/
theorem exists_block_isometry (p : ProbDist β) (r : ℕ)
    (h : ∀ b, p.prob b ≠ 0 → r ≤ (Finset.univ.filter fun i => blk i = b).card) :
    ∃ W : Matrix ι (Fin r) ℂ, Wᴴ * W = 1 ∧
      ∀ b, Wᴴ * blockProj blk b * W = (p.prob b : ℂ) • (1 : Matrix (Fin r) (Fin r) ℂ) := by
  classical
  have hcard (b : β) (hb : p.prob b ≠ 0) :
      Fintype.card (Fin r) ≤ Fintype.card { i // blk i = b } := by
    rw [Fintype.card_fin, Fintype.card_subtype]
    exact h b hb
  let f (b : β) (hb : p.prob b ≠ 0) :=
    (Function.Embedding.nonempty_of_card_le (hcard b hb)).some
  let W : Matrix ι (Fin r) ℂ := fun i j =>
    if hi : p.prob (blk i) ≠ 0 then
      if i = (f (blk i) hi j).val then (Real.sqrt (p.prob (blk i)) : ℂ) else 0
    else 0
  have entry (b : β) (i : ι) (j : Fin r) (hi : blk i = b) :
      W i j = if hb : p.prob b ≠ 0 then
        if i = (f b hb j).val then (Real.sqrt (p.prob b) : ℂ) else 0
      else 0 := by subst b; rfl
  have slice (b : β) :
      Wᴴ * blockProj blk b * W = (p.prob b : ℂ) • (1 : Matrix (Fin r) (Fin r) ℂ) := by
    ext j k
    rw [Matrix.mul_assoc, Matrix.mul_apply]
    by_cases hb : p.prob b ≠ 0
    · let i := (f b hb j).val
      rw [Finset.sum_eq_single i]
      · have hi : blk i = b := (f b hb j).property
        rw [conjTranspose_apply, blockProj, diagonal_mul, entry b i j hi, entry b i k hi]
        have he : i = (f b hb k).val ↔ j = k :=
          ⟨fun e => (f b hb).injective (Subtype.ext e), fun e => by subst k; rfl⟩
        by_cases hjk : j = k
        · subst k
          simp [hi, hb, i, ← Complex.ofReal_mul, Real.mul_self_sqrt (p.nonneg b)]
        · simp [hi, hb, he, hjk]
      · intro x _ hx
        by_cases hxb : blk x = b
        · rw [conjTranspose_apply, entry b x j hxb]
          simp [hb, show x ≠ (f b hb j).val from hx]
        · simp [blockProj, diagonal_mul, hxb]
      · simp
    · push Not at hb
      rw [hb, Complex.ofReal_zero, zero_smul, Matrix.zero_apply]
      refine Finset.sum_eq_zero fun i _ => ?_
      by_cases hi : blk i = b
      · rw [blockProj, diagonal_mul, entry b i k hi]
        simp [hb]
      · simp [blockProj, diagonal_mul, hi]
  refine ⟨W, ?_, slice⟩
  have total := congrArg (fun B : Matrix ι ι ℂ => Wᴴ * B * W) (sum_blockProj blk)
  rw [Matrix.mul_sum, Matrix.sum_mul, Matrix.mul_one] at total
  rw [← total]
  simp_rw [slice]
  rw [← Finset.sum_smul, ← Complex.ofReal_sum, p.sum_eq_one, Complex.ofReal_one, one_smul]

/-- Exact feasibility for prescribed probabilities and positive input rank.
Zero-probability labels impose no dimension requirement. -/
theorem exists_pinch_eq_iff (p : ProbDist β) (r : ℕ) (hr : 0 < r) :
    (∃ σ : DensityMatrix ι, σ.mat.rank = r ∧ blockDist blk σ = p ∧
      vonNeumannEntropy (pinchDensity blk σ) - vonNeumannEntropy σ =
        shannonEntropy p) ↔
    ∀ b, p.prob b ≠ 0 → r ≤ (Finset.univ.filter fun i => blk i = b).card := by
  constructor
  · rintro ⟨σ, rfl, rfl, he⟩ b hb
    exact rank_le_block_card_of_pinch_eq blk σ he b hb
  · intro h
    obtain ⟨W, hw, hs⟩ := exists_block_isometry blk p r h
    let c : ℂ := (r : ℂ)⁻¹
    have hc : (r : ℂ) ≠ 0 := by exact_mod_cast hr.ne'
    have hc0 : 0 ≤ c := by
      change 0 ≤ (r : ℂ)⁻¹
      rw [← Complex.ofReal_natCast, ← Complex.ofReal_inv]
      exact_mod_cast (by positivity : 0 ≤ (r : ℝ)⁻¹)
    let σ : DensityMatrix ι := {
      mat := c • (W * Wᴴ)
      posSemidef := (posSemidef_self_mul_conjTranspose W).smul hc0
      trace_eq_one := by
        rw [trace_smul, trace_mul_comm, hw, trace_one, Fintype.card_fin, smul_eq_mul]
        exact inv_mul_cancel₀ hc }
    have hp : blockDist blk σ = p := by
      ext b
      apply Complex.ofReal_injective
      rw [blockDist_prob_ofReal]
      change (blockProj blk b * (c • (W * Wᴴ))).trace = _
      rw [Matrix.mul_smul, trace_smul, trace_mul_cycle', ← Matrix.mul_assoc, hs,
        trace_smul, trace_one, Fintype.card_fin, smul_eq_mul, smul_eq_mul]
      unfold c
      field_simp
    refine ⟨σ, ?_, hp, ?_⟩
    · change (c • (W * Wᴴ)).rank = r
      rw [rank_smul_of_mem_nonZeroDivisors _ (mem_nonZeroDivisors_of_ne_zero (inv_ne_zero hc)),
        rank_self_mul_conjTranspose, ← rank_conjTranspose_mul_self W, hw, rank_one, Fintype.card_fin]
    · rw [← hp, pinch_gain_eq_label_iff_compression, hp]
      intro b
      change (c • (W * Wᴴ)) * blockProj blk b * (c • (W * Wᴴ)) =
        _ • ((c • (W * Wᴴ)) * (c • (W * Wᴴ)))
      have e : (W * Wᴴ) * blockProj blk b * (W * Wᴴ) =
          (p.prob b : ℂ) • ((W * Wᴴ) * (W * Wᴴ)) := by
        have he := congrArg (fun B : Matrix (Fin r) (Fin r) ℂ => W * B * Wᴴ) (hs b)
        simp only [Matrix.mul_assoc, Matrix.mul_smul, Matrix.smul_mul, Matrix.one_mul] at he
        rw [Matrix.mul_assoc W Wᴴ (W * Wᴴ), ← Matrix.mul_assoc Wᴴ W Wᴴ, hw, Matrix.one_mul]
        simpa only [Matrix.mul_assoc] using he
      rw [Matrix.smul_mul, Matrix.smul_mul, Matrix.mul_smul, e, Matrix.smul_mul, Matrix.mul_smul]
      rw [smul_comm c (p.prob b : ℂ), smul_comm c (p.prob b : ℂ)]

end
end Unification.RegistrationCore

#print axioms Unification.RegistrationCore.branchGram_entropy
#print axioms Unification.RegistrationCore.pinch_deficit_eq
#print axioms Unification.RegistrationCore.pinch_gain_eq_label_iff
#print axioms Unification.RegistrationCore.pinch_gain_eq_label_iff_slices
#print axioms Unification.RegistrationCore.sandwich_factor_iff
#print axioms Unification.RegistrationCore.pinch_gain_eq_label_iff_compression
#print axioms Unification.RegistrationCore.rank_le_block_card_of_pinch_eq
#print axioms Unification.RegistrationCore.pinch_gain_lt_label_of_small_block
#print axioms Unification.RegistrationCore.exists_block_isometry
#print axioms Unification.RegistrationCore.exists_pinch_eq_iff
