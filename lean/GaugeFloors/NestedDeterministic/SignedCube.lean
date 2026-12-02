module

public import GaugeFloors.NestedDeterministic.EnergyBound
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Sign the outer axes so the first pair of singular vectors is nonnegative.
If any signed entry were nonpositive, the positive part would lose a full entry
from the squared Frobenius budget and could not support the leading bilinear form. -/

@[expose] public section

namespace GaugeFloors.NestedDeterministic

open Matrix Real Finset
open scoped BigOperators InnerProductSpace

variable {n N : ℕ}

private noncomputable def flipSign (a : ℝ) : ℝ := if 0 ≤ a then 1 else -1

private theorem abs_flip (a : ℝ) : |flipSign a| = 1 := by unfold flipSign; split <;> norm_num

private theorem abs_times_flip (a : ℝ) : |a| * flipSign a = a := by
  unfold flipSign
  split_ifs with h
  · simp [abs_of_nonneg h]
  · simp [abs_of_neg (lt_of_not_ge h)]

private theorem signed_sum_bound [NeZero N] (K : Matrix (Fin N) (Fin N) ℝ)
    (s t : Fin N → ℝ) (hs : ∀ i, |s i| = 1) (ht : ∀ j, |t j| = 1) :
    ∑ i, ∑ j, s i * K i j * t j ≤ (N : ℝ) * matrixSingularValue K 0 := by
  let L := Matrix.toEuclideanCLM (n := Fin N) (𝕜 := ℝ) K
  let x := WithLp.toLp 2 t
  let y := WithLp.toLp 2 s
  have hn (v : Fin N → ℝ) (hv : ∀ i, |v i| = 1) : ‖WithLp.toLp 2 v‖ = √(N : ℝ) := by
    apply (sq_eq_sq₀ (norm_nonneg _) (Real.sqrt_nonneg _)).mp
    rw [EuclideanSpace.real_norm_sq_eq, Real.sq_sqrt (by positivity)]
    change (∑ i, v i ^ 2) = _
    simp_rw [← sq_abs (v _), hv, one_pow]
    simp
  have hb : ∑ i, ∑ j, s i * K i j * t j = ⟪y,L x⟫_ℝ := by
    change _ = ⟪WithLp.toLp 2 s, (Matrix.toEuclideanCLM (n := Fin N) (𝕜 := ℝ)) K (WithLp.toLp 2 t)⟫_ℝ
    rw [Matrix.toEuclideanCLM_toLp, EuclideanSpace.inner_toLp_toLp]
    change _ = ∑ i, (∑ j, K i j * t j) * s i
    simp only [Finset.sum_mul, mul_comm (s _) (K _ _), mul_right_comm (K _ _)]
  calc
    _ = _ := hb
    _ ≤ ‖y‖ * ‖L x‖ := real_inner_le_norm _ _
    _ ≤ ‖y‖ * (‖L‖ * ‖x‖) := mul_le_mul_of_nonneg_left (L.le_opNorm x) (norm_nonneg _)
    _ = _ := by
      change ‖WithLp.toLp 2 s‖ * (‖(Matrix.toEuclideanCLM (n := Fin N) (𝕜 := ℝ)) K‖ * ‖WithLp.toLp 2 t‖) = _
      rw [hn s hs, hn t ht, ← matrixLeadingSingularValue_eq_operatorNorm]
      nlinarith only [congrArg (fun z ↦ z * matrixSingularValue K 0) (Real.sq_sqrt (Nat.cast_nonneg N))]

/-- The signed representative used to bound total deficit. -/
structure SignedCube (K : Matrix (Fin N) (Fin N) ℝ) where
  S : Matrix (Fin N) (Fin N) ℝ
  pos : ∀ i j, 0 < S i j
  cap : ∀ i j, S i j ≤ N
  energy_eq : frobeniusSquare S = frobeniusSquare K
  det_eq : |S.det| = |K.det|
  sum_le : ∑ i, ∑ j, S i j ≤ (N : ℝ) * matrixSingularValue K 0

theorem signed_cube [NeZero n] (K : Matrix (Fin (n+1)) (Fin (n+1)) ℝ)
    (hc : ∀ i j, |K i j| ≤ n+1) (hn : NearestMaximum K) : Nonempty (SignedCube K) := by
  let σ (i : Fin (n+1)) := matrixSingularValue K i
  obtain ⟨U,V,hK⟩ := orthogonal_decomposition_all K
  change K = U.val * diagonal σ * V.valᵀ at hK
  have hu := (mem_orthogonalGroup_iff' _ ℝ).mp U.property
  have hv := (mem_orthogonalGroup_iff' _ ℝ).mp V.property
  let u i := U.val i 0
  let v i := V.val i 0
  let s i := flipSign (u i)
  let t i := flipSign (v i)
  let S := diagonal s * K * diagonal t
  have hS i j : S i j = s i * K i j * t j := by simp [S, Matrix.diagonal_mul, Matrix.mul_diagonal]
  have habs i j : |S i j| = |K i j| := by rw [hS, abs_mul, abs_mul, abs_flip, abs_flip]; ring
  have hcap i j : S i j ≤ n+1 := (le_abs_self _).trans ((habs i j).trans_le (hc i j))
  have hE : frobeniusSquare S = frobeniusSquare K := by
    unfold frobeniusSquare
    simp_rw [← sq_abs (S _ _), habs, sq_abs]
  have hd (w : Fin (n+1) → ℝ) (hw : ∀ i, |w i| = 1) : |(diagonal w).det| = 1 := by
    simp [det_diagonal, Finset.abs_prod, hw]
  refine ⟨⟨S, ?_, fun i j ↦ by exact_mod_cast hcap i j, hE, ?_, ?_⟩⟩
  · have hσ : U.valᵀ * K * V.val = diagonal σ := by
      rw [hK]
      simp only [Matrix.mul_assoc, ← Matrix.mul_assoc U.valᵀ U.val, hu,
        hv, Matrix.one_mul, Matrix.mul_one]
    have hbil : (∑ i, ∑ j, u i * K i j * v j) = σ 0 := by
      have h := congrArg (fun M : Matrix (Fin (n+1)) (Fin (n+1)) ℝ ↦ M 0 0) hσ
      change _ = (diagonal σ) 0 0
      simp only [Matrix.mul_apply, transpose_apply, Finset.sum_mul] at h
      rw [Finset.sum_comm] at h
      exact h
    have hnorm (W : orthogonalGroup (Fin (n+1)) ℝ) : ∑ i, W.val i 0 ^ 2 = 1 := by
      simpa [Matrix.mul_apply, sq] using congrArg (fun M : Matrix (Fin (n+1)) (Fin (n+1)) ℝ ↦ M 0 0)
        ((mem_orthogonalGroup_iff' _ ℝ).mp W.property)
    let w (p : Fin (n+1) × Fin (n+1)) := |u p.1| * |v p.2|
    let A (p : Fin (n+1) × Fin (n+1)) := max (S p.1 p.2) 0
    have hw : ∑ p, w p ^2 = 1 := by
      simp only [w, Fintype.sum_prod_type, mul_pow, sq_abs, ← Finset.mul_sum, hnorm V, mul_one, hnorm U, u, v]
    have hb : σ 0 ≤ ∑ p, w p * A p := by
      rw [← hbil, Fintype.sum_prod_type]
      refine Finset.sum_le_sum fun i _ ↦ Finset.sum_le_sum fun j _ ↦ ?_
      have he : u i * K i j * v j = w (i,j) * S i j := by
        rw [hS]
        change _ = (|u i| * |v j|) * (flipSign (u i) * K i j * flipSign (v j))
        linear_combination (norm := ring) K i j * v j * (abs_times_flip (u i)).symm +
          (|u i| * flipSign (u i)) * K i j * (abs_times_flip (v j)).symm
      rw [he]
      exact mul_le_mul_of_nonneg_left (le_max_left _ _) (mul_nonneg (abs_nonneg _) (abs_nonneg _))
    have hsq := Finset.sum_mul_sq_le_sq_mul_sq univ w A
    rw [hw, one_mul] at hsq
    have hσpos := matrixSingularValue_nonneg K 0
    have hA : σ 0 ^ 2 ≤ ∑ p, A p ^ 2 := ((sq_le_sq₀ hσpos (hσpos.trans hb)).mpr hb).trans hsq
    intro i j
    by_contra! hbad
    have hf (p : Fin (n+1) × Fin (n+1)) : A p ^2 ≤ (n+1 : ℝ)^2 :=
      (sq_le_sq₀ (le_max_right _ _) (by positivity)).mpr (max_le (hcap _ _) (by positivity))
    have hmissing := Finset.single_le_sum
      (f := fun p ↦ (n+1 : ℝ)^2 - A p ^2) (fun p _ ↦ sub_nonneg.mpr (hf p)) (mem_univ (i,j))
    simp only [A, max_eq_right hbad, zero_pow (by decide : 2 ≠ 0), sub_zero] at hmissing
    rw [Finset.sum_sub_distrib] at hmissing
    have htotal : (∑ _ : Fin (n+1) × Fin (n+1), (n+1 : ℝ)^2) = (n+1 : ℝ)^4 := by simp; ring
    rw [htotal] at hmissing
    have hm := nearest_major_lower K hn
    have hdim : 1 ≤ (n : ℝ) := by exact_mod_cast Nat.one_le_iff_ne_zero.mpr (NeZero.ne n)
    have hstrict := (sq_lt_sq₀ (by nlinarith : 0 ≤ (n+1 : ℝ)^2-1/2) hσpos).mpr hm
    change _ < σ 0 ^ 2 at hstrict
    linarith only [hA, hstrict, hmissing]
  · rw [show S = diagonal s * K * diagonal t from rfl, det_mul, det_mul, abs_mul, abs_mul,
      hd _ (fun _ ↦ abs_flip _), hd _ (fun _ ↦ abs_flip _), one_mul, mul_one]
  · simpa only [hS] using signed_sum_bound K s t (fun _ ↦ abs_flip _) (fun _ ↦ abs_flip _)

end GaugeFloors.NestedDeterministic
