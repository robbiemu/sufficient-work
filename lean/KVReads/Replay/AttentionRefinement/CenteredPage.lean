module

public import KVReads.AttentionRefinement.Guard
public import Mathlib.Data.Rat.Sqrt
import Mathlib.LinearAlgebra.Matrix.Notation
import Mathlib.Tactic

/-! Four alternating scalar residuals yield a strict improvement over the rowwise cap. -/

@[expose] public section

namespace KVReads.Replay.AttentionRefinement.CenteredPage

open KVReads.AttentionRefinement
open scoped BigOperators Matrix.Norms.L2Operator

def residual : Fin 4 → ℚ := ![1, -1, 1, -1]

def weight : Fin 4 → ℚ := ![2, 1, 2, 1]

def center : ℚ := 3 / 2

def mean : ℚ := (∑ i, residual i) / 4

/-- A one-column centered matrix has one singular value, its column length. -/
def spectralCap : ℚ := Rat.sqrt (∑ i, (residual i - mean) ^ 2)

def endpointNorm : ℚ := Rat.sqrt (∑ i, (max (center - 1) (weight i - center)) ^ 2)

def rowwiseCap : ℚ := ∑ i, weight i * |residual i|

def intervalCap : ℚ := |mean| * (∑ i, weight i) + spectralCap * endpointNorm

def guardPass : Bool := decide (min intervalCap rowwiseCap ≤ (1 / 3 : ℚ) * ∑ i, weight i)

def dense : ℚ := (∑ i, weight i * residual i) / ∑ i, weight i

theorem exactCaps : spectralCap = 2 ∧ endpointNorm = 1 ∧ intervalCap = 2 ∧
    rowwiseCap = 6 ∧ guardPass = true := by
  decide +kernel

noncomputable def original (_ : Unit) (i : Fin 4) : EuclideanSpace ℝ Unit :=
  WithLp.toLp 2 fun _ => (residual i : ℝ)

def weights (_ : Unit) (i : Fin 4) : ℝ := weight i

private theorem mean_zero : pageMean (original ()) = 0 := by
  ext j
  norm_num [pageMean, Fin.sum_univ_four, original, residual]

private theorem column_norm : ‖centeredRows (original ())‖ = 2 := by
  let A := centeredRows (original ())
  have hGram : A.conjTranspose * A = (4 : ℝ) • (1 : Matrix Unit Unit ℝ) := by
    ext j k
    cases j
    cases k
    norm_num [A, Matrix.mul_apply, Matrix.conjTranspose_apply, centeredRows, mean_zero,
      Fin.sum_univ_four, original, residual]
  have hs := Matrix.l2_opNorm_conjTranspose_mul_self A
  rw [hGram, norm_smul] at hs
  norm_num at hs
  change ‖A‖ = 2
  nlinarith [norm_nonneg A]

private theorem endpoint_norm :
    ‖endpointDistances (fun _ => 1) (weights ()) (center : ℝ)‖ = 1 := by
  rw [EuclideanSpace.norm_eq]
  norm_num [endpointDistances, Fin.sum_univ_four, weights, weight, center, Real.norm_eq_abs]

private theorem row_norm (i : Fin 4) : ‖original () i‖ = 1 := by
  fin_cases i <;> norm_num [EuclideanSpace.norm_eq, original, residual, Real.norm_eq_abs]

noncomputable def witness : PageWitness (fun i => original () i - 0) where
  meanCap := 0
  spectralCap := 2
  mean_le := by simpa only [sub_zero, mean_zero, norm_zero] using (le_refl (0 : ℝ))
  spectral_le := by simpa only [sub_zero] using column_norm.le

/-- The page uses lower endpoints one, upper endpoints equal to the true weights, and
a zero representative at the returned zero vector. -/
noncomputable def certificate : HeadCertificate weights weights original (fun _ _ => 0) 0 :=
  HeadCertificate.ofPageWitnesses weights weights (fun _ _ => 1) weights (fun _ _ => 1)
    original (fun _ _ => 0) 0 (fun _ => (center : ℝ)) (fun _ => witness)
    (by intro _ i; fin_cases i <;> norm_num [weights, weight])
    (by intro _ i; fin_cases i <;> norm_num [weights, weight]) (fun _ _ => le_rfl)
    (fun _ i => by simpa only [sub_zero] using (row_norm i).le)
    0 0 (by simp [representedNumerator, numerator]) (by simp [keyNumerator, representedNumerator, numerator])

theorem selected_page_cap : certificate.pageCap () = (intervalCap : ℝ) ∧ intervalCap < rowwiseCap := by
  rw [exactCaps.2.2.1, exactCaps.2.2.2.1]
  norm_num [certificate, HeadCertificate.ofPageWitnesses, witness, endpoint_norm,
    Fin.sum_univ_four, weights, weight]

/-- The fixture knows its exact total mass independently of the wider page intervals. -/
theorem guard_certified :
    ‖denseOutput weights original‖ ≤ (1 / 3 : ℝ) * valueScale original := by
  have hm : mass weights = 6 := by norm_num [mass, Fin.sum_univ_four, weights, weight]
  let den := DenominatorLower.ofParts (zlo := 6) (vlo := 1) (by norm_num) (by norm_num)
    hm.ge ((row_norm 0).ge.trans (norm_le_valueScale original () 0))
  have hcap : certificate.total = 2 := by
    simpa only [HeadCertificate.total, Finset.univ_unique, Finset.sum_singleton,
      show certificate.representedCap = 0 from rfl, show certificate.keyCap = 0 from rfl,
      zero_add, exactCaps.2.2.1, Rat.cast_ofNat] using selected_page_cap.1
  have hpass : certificate.total ≤ (1 / 3 : ℝ) * den.lower := by
    rw [hcap]
    norm_num [den, DenominatorLower.ofParts]
  simpa only [sub_zero] using guard_sound certificate (by rw [hm]; norm_num) den hpass

end KVReads.Replay.AttentionRefinement.CenteredPage
