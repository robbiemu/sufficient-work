module

public import CalibrationInformation.Normal.Lower.Center

/-! The first eleven rows stay near their public midpoints. The physical
weight at address zero and the tile-private weights are included. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset

def earlyTerm (l : Lane) (x : Fin 18 → ℤ) : ℤ := ∑ k, wCommonAt (lowRow l) (10+k.val) * x k
def localTerm (l : Lane) (x : Field → ℤ) : ℤ := ∑ k, wPrivate (lowRow l) k * x k

private theorem zero_weights : ∀ l, biasWeight (lowRow l) = 0 ∧
    (∀ k, driveWeight (lowRow l) k = 0) ∧ ∀ k, extraWeight (lowRow l) k = 0 := by decide +kernel

theorem target_low (v : Col → Column) (i : Tile) (l : Lane) (c : Col) :
    target (pack v) i (lowRow l) c =
      wPeak (lowRow l)*(v c).origin + earlyTerm l (v c).low + localTerm l ((v c).localField i) := by
  simp [target_pack,earlyTerm,localTerm,(zero_weights l).1,(zero_weights l).2.1,(zero_weights l).2.2]

private theorem bounds_origin (t : Bool) (d : LowDigits) (f : HighFields) (u : HighCol → Shared)
    (e : EarlyAdjust) (hu : ∀ j, (u j).Valid j) (c : Col) :
    |(join (earlyColumn t d e) (highColumn t f u) c).origin| ≤ 262144 := by
  apply col_cases _ _ c
  · intro j; simp [earlyColumn]
  · intro j; simp [highColumn,abs_mul]
    linarith [(hu j).2.1]

private theorem bounds_local (t : Bool) (d : LowDigits) (f : HighFields) (u : HighCol → Shared)
    (e : EarlyAdjust) (hf : ∀ i j k, |f i j k| ≤ 256) (c : Col) (i : Tile) (k : Field) :
    |(join (earlyColumn t d e) (highColumn t f u) c).localField i k| ≤ 262144 := by
  apply col_cases _ _ c
  · intro j
    have hl : ∀ t j d, |lowInput t j d| ≤ 262144 := by decide +kernel
    simp only [join_early,earlyColumn]
    split <;> first | exact hl _ _ _ | norm_num
  · intro j
    simp [highColumn,abs_mul]
    linarith [hf i j k]

private theorem localTerm_bound (l : Lane) (x : Field → ℤ) (h : ∀ k, |x k| ≤ 262144) :
    |localTerm l x| ≤ 2^40 := by
  have hm : ∀ l, (∑ k, |wPrivate (lowRow l) k| * 262144) ≤ 2^40 := by decide +kernel
  apply (abs_sum_le_sum_abs _ _).trans
  apply le_trans _ (hm l)
  apply sum_le_sum
  intro k _
  rw [abs_mul]
  exact mul_le_mul_of_nonneg_left (h k) (abs_nonneg _)

private theorem original_residual (t : Bool) (d : LowDigits) (f : HighFields) (u : HighCol → Shared)
    (e : EarlyAdjust) (l : Lane) (c : Col) :
    |(earlyTerm l ((join (earlyColumn t d e) (highColumn t f u) c).low) : ℚ) -
      ((q true t (lowRow l) c : ℚ) + q false t (lowRow l) c)/2| ≤ 2^39 := by
  apply col_cases _ _ c
  · intro j
    rw [join_early]
    have h : ∀ t l j, |(earlyTerm l (earlyDrive j) : ℚ) -
      ((q true t (lowRow l) (earlyCol j) : ℚ) + q false t (lowRow l) (earlyCol j))/2| ≤ 2^39 :=
      by decide +kernel
    exact h t l j
  · intro j
    rw [join_high]
    have h : ∀ t l j, |(earlyTerm l (fun _ ↦ 0) : ℚ) -
      ((q true t (lowRow l) (highCol j) : ℚ) + q false t (lowRow l) (highCol j))/2| ≤ 2^39 :=
      by decide +kernel
    exact h t l j

theorem low_center_bound (t : Bool) (d : LowDigits) (f : HighFields) (u : HighCol → Shared)
    (e : EarlyAdjust) (hu : ∀ j, (u j).Valid j) (hf : ∀ i j k, |f i j k| ≤ 256)
    (i : Tile) (l : Lane) (c : Col) : |center t (source t d f u e) i (lowRow l) c| ≤ 1/4 := by
  let v := join (earlyColumn t d e) (highColumn t f u)
  have o := bounds_origin t d f u e hu c
  have r := original_residual t d f u e l c
  have a := localTerm_bound l ((v c).localField i) (bounds_local t d f u e hf c i)
  have mw : ∀ l, |wPeak (lowRow l)| ≤ 7*2^20 := by decide +kernel
  have ob : |wPeak (lowRow l)*(v c).origin| ≤ 7*2^38 := by
    rw [abs_mul]
    calc
      _ ≤ (7*2^20)*262144 := mul_le_mul (mw l) o (abs_nonneg _) (by decide)
      _ = _ := by norm_num
  have ao : |((wPeak (lowRow l)*(v c).origin : ℤ) : ℚ)| ≤ 7*2^38 := by exact_mod_cast ob
  have ab : |(localTerm l ((v c).localField i) : ℚ)| ≤ 2^40 := by exact_mod_cast a
  change |(earlyTerm l (v c).low : ℚ) - _| ≤ (2:ℚ)^39 at r
  change |center t (pack v) i (lowRow l) c| ≤ _
  rw [center,target_low]
  simp only [Int.cast_add]
  rw [abs_le] at ao ab r ⊢
  constructor <;> linarith [ao.1,ao.2,ab.1,ab.2,r.1,r.2]

end CalibrationInformation.Normal.Lower
