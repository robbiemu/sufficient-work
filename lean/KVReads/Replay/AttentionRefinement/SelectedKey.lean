module

public import KVReads.AttentionRefinement.Spectral
public import Mathlib.Data.Rat.Sqrt
import Mathlib.LinearAlgebra.Matrix.Notation
import Mathlib.Tactic

/-! Two orthogonal dyadic displacements make the exact spectral key cap strictly smaller
than the triangle cap. A second estimate fails the same checker. -/

@[expose] public section

namespace KVReads.Replay.AttentionRefinement.SelectedKey

open KVReads.AttentionRefinement
open scoped BigOperators

def radius : Fin 2 → ℚ := ![1, 9 / 16]

def displacement : Fin 2 → Fin 2 → ℚ := ![![3 / 4, 0], ![0, 1]]

def gram : Matrix (Fin 2) (Fin 2) ℚ := weightedGram radius displacement

def shift : ℚ := 9 / 16

def estimate : Matrix (Fin 2) (Fin 2) ℚ := shift • 1

def rowNorm (i : Fin 2) : ℚ := Rat.sqrt (∑ j, (displacement i j) ^ 2)

def triangleCap : ℚ := ∑ i, radius i * rowNorm i

def selected (e : Matrix (Fin 2) (Fin 2) ℚ) : ℚ :=
  if checkSpectralWitness gram e 0 shift 0 0 then
    min triangleCap (Rat.sqrt ((∑ i, radius i) * shift))
  else triangleCap

theorem exactCaps : checkSpectralWitness gram estimate 0 shift 0 0 = true ∧
    checkSpectralWitness gram 0 0 shift 0 0 = false ∧ triangleCap = 21 / 16 ∧
    selected estimate = 15 / 16 ∧ selected 0 = 21 / 16 := by
  decide +kernel

noncomputable def points (_ : Unit) (i : Fin 2) : EuclideanSpace ℝ (Fin 2) :=
  WithLp.toLp 2 fun j => (displacement i j : ℝ)

def radii (_ : Unit) (i : Fin 2) : ℝ := radius i

noncomputable def weights (c : Unit) (i : Fin 2) : ℝ := 1 + radii c i

theorem error_le (c : Unit) (i : Fin 2) : |weights c i - 1| ≤ radii c i := by
  fin_cases i <;> norm_num [weights, radii, radius]

private theorem point_norm (i : Fin 2) : ‖points () i‖ = (rowNorm i : ℝ) := by
  have h : rowNorm 0 = 3 / 4 ∧ rowNorm 1 = 1 := by decide +kernel
  have hr : 0 ≤ (rowNorm i : ℝ) := by exact_mod_cast (Rat.sqrt_nonneg _ : 0 ≤ rowNorm i)
  apply (sq_eq_sq₀ (norm_nonneg _) hr).1
  rw [EuclideanSpace.real_norm_sq_eq]
  fin_cases i <;> norm_num [Fin.sum_univ_two, points, displacement, h.1, h.2]

/-- The baseline key cap is obtained from the production triangle inequality on these rows. -/
noncomputable def baseline : HeadCertificate weights (fun _ _ => 1) points points 0 where
  representedCap := ‖representedNumerator (fun _ _ => 1) points 0‖
  represented_le := le_rfl
  keyCap := (triangleCap : ℝ)
  key_le := by
    apply (keyNumerator_le_triangle weights (fun _ _ => 1) radii points 0 error_le).trans_eq
    simp [triangleCap, radii, point_norm]
  pageCap _ := 0
  page_le := by simp [residualNumerator]

theorem gram_eq : gram.map ((↑) : ℚ → ℝ) = keyGram radii points 0 := by
  rw [gram, ratCast_weightedGram]
  ext j k
  simp only [keyGram, weightedGram_apply, sub_zero, radii, points]
  simpa only [Finset.univ_unique, Finset.sum_singleton] using
    (Fintype.sum_sigma' (fun (_ : Unit) (i : Fin 2) =>
      (radius i : ℝ) * ((displacement i j : ℝ) * (displacement i k : ℝ)))).symm

noncomputable def updated (e : Matrix (Fin 2) (Fin 2) ℚ) :
    HeadCertificate weights (fun _ _ => 1) points points 0 :=
  baseline.withCheckedSpectralKey radii error_le gram e 0 shift 0 0 gram_eq

/-- The rational branch and the exact-real guard choose the same key cap for either estimate. -/
theorem selected_eq (e : Matrix (Fin 2) (Fin 2) ℚ) : (updated e).keyCap = (selected e : ℝ) := by
  have hmass : mass radii = 25 / 16 := by norm_num [mass, radii, radius, Fin.sum_univ_two]
  have hroot : Rat.sqrt ((∑ i, radius i) * shift) = 15 / 16 := by decide +kernel
  rw [updated, HeadCertificate.withCheckedSpectralKey_keyCap]
  by_cases h : checkSpectralWitness gram e 0 shift 0 0 = true
  · simp only [selected, h, ite_true, hroot, baseline]
    rw [hmass, exactCaps.2.2.1]
    norm_num [shift]
  · simp [selected, h, baseline]

/-- A valid exact enclosure improves the guard; the rejected zero estimate restores the
entire baseline certificate. -/
theorem improvement_and_fallback : (updated estimate).keyCap = 15 / 16 ∧
    (updated estimate).keyCap < baseline.keyCap ∧ (updated 0).keyCap = 21 / 16 ∧
    updated 0 = baseline := by
  have ha : (updated estimate).keyCap = 15 / 16 := by
    rw [selected_eq, exactCaps.2.2.2.1]
    norm_num
  have hb : baseline.keyCap = 21 / 16 := by
    change (triangleCap : ℝ) = _
    rw [exactCaps.2.2.1]
    norm_num
  have hf : updated 0 = baseline := by simp [updated, HeadCertificate.withCheckedSpectralKey, exactCaps.2.1]
  exact ⟨ha, by rw [ha, hb]; norm_num, hf ▸ hb, hf⟩

end KVReads.Replay.AttentionRefinement.SelectedKey
