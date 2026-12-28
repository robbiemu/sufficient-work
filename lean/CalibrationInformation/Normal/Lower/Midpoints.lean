module

public import CalibrationInformation.Normal.Lower.Score
import Mathlib.Tactic.LinearCombination

/-! Exact sums of the clipped midpoint ramp over consecutive integer requests.
Extending the same rule by saturation controls the mean on the trimmed
ordinary-word interval even when its starting request is shifted. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset

def segment (b n : ℕ) (f : ℕ → ℚ) : ℚ := ∑ i ∈ range n, f (b+i)
def average (b n : ℕ) (f : ℕ → ℚ) : ℚ := segment b n f / n

theorem segment_add (b p q : ℕ) (f : ℕ → ℚ) :
    segment b (p+q) f = segment b p f + segment (b+p) q f := by
  simp [segment,sum_range_add,Nat.add_assoc]

theorem segment_abs (b n : ℕ) {f : ℕ → ℚ} {m : ℚ} (h : ∀ i, |f i| ≤ m) :
    |segment b n f| ≤ n*m := by
  calc
    _ ≤ ∑ i ∈ range n, |f (b+i)| := abs_sum_le_sum_abs _ _
    _ ≤ ∑ _ ∈ range n, m := sum_le_sum (fun i _ ↦ h _)
    _ = _ := by simp

private theorem mid_first_sum (n : ℕ) :
    (∑ i ∈ range n, ((i:ℚ)+1/2)) = n^2/2 := by
  induction n with
  | zero => simp
  | succ n ih => rw [sum_range_succ,ih]; push_cast; ring

theorem sum_midGrant (o : Order) (p : InputField) :
    segment 0 freeSites (fun x ↦ midGrant o x p) =
      (capacity p : ℚ)*((freeSites : ℚ) - begins o p - (capacity p : ℚ)/2) := by
  let b := begins o p
  let l := capacity p
  have hb : b+l ≤ freeSites := before_end o p
  have total : freeSites = b+l+(freeSites-(b+l)) := by omega
  let f := fun n ↦ midGrant o n p
  have first : segment 0 b f = 0 := by
    apply sum_eq_zero
    intro i hi
    have hi' : i < begins o p := mem_range.mp hi
    simp [f,midGrant,hi']
  have middle : segment b l f = (l : ℚ)^2/2 := by
    rw [← mid_first_sum]
    apply sum_congr rfl
    intro i hi
    have e : b+i < begins o p + capacity p := by
      have h := mem_range.mp hi
      dsimp [b,l] at *
      omega
    have e' : ¬ b+i < begins o p := by dsimp [b]; omega
    simp [f,midGrant,e,e',b]
  have last : segment (b+l) (freeSites-(b+l)) f = ((freeSites-(b+l) : ℕ) : ℚ)*l := by
    unfold segment
    calc
      _ = ∑ _ ∈ range (freeSites-(b+l)), (l : ℚ) := by
        apply sum_congr rfl
        intro i _
        have e : ¬ b+l+i < begins o p := by dsimp [b,l]; omega
        have e' : ¬ b+l+i < begins o p + capacity p := by dsimp [b,l]; omega
        simp [f,midGrant,e,e',l]
      _ = _ := by simp
  change segment 0 freeSites f = _
  conv_lhs => rw [total, segment_add, segment_add]
  simp only [zero_add, first, middle, last]
  rw [Nat.cast_sub hb]
  push_cast
  dsimp [b,l]
  ring

theorem sum_modelScore (c : Vector) (o : Order) :
    segment 0 freeSites (modelScore c o) = ∑ p, ratio c p * ((capacity p : ℚ)/2) *
      ((freeSites : ℚ) - capacity p - 2*begins o p) := by
  unfold segment modelScore
  rw [sum_comm]
  apply sum_congr rfl
  intro p _
  simp only [zero_add, ←mul_sum,sum_sub_distrib,sum_const,card_range,nsmul_eq_mul]
  have h := sum_midGrant o p
  simp only [segment,zero_add] at h
  rw [h]
  ring

private theorem overlap {f : ℕ → ℚ} (hf : ∀ x, |f x| ≤ 1300) {s C L : ℕ}
    (hl : C ≤ L) (hc : 0 < C) (rate : (2600:ℚ)*((L:ℚ)-C+s) ≤ L) :
    |average s L f - average 0 C f| ≤ 1 := by
  have cpos : (0:ℚ) < C := by exact_mod_cast hc
  have lpos : (0:ℚ) < L := by exact_mod_cast hc.trans_le hl
  have ht : C ≤ s+L := by omega
  let k := s+L-C
  have union : segment 0 s f + segment s L f = segment 0 C f + segment C k f := by
    have e₁ := segment_add 0 s L f
    have e₂ := segment_add 0 C k f
    simp only [zero_add] at e₁ e₂
    rw [←e₁,←e₂]
    rw [show C+k = s+L by dsimp only [k]; omega]
  have bnd : |average 0 C f| ≤ 1300 := by
    rw [average,abs_div,abs_of_pos cpos]
    exact (div_le_iff₀ cpos).mpr (by simpa [mul_comm] using segment_abs 0 C hf)
  have same : (average s L f - average 0 C f)*(L:ℚ) =
      segment C k f-segment 0 s f-average 0 C f*((L:ℚ)-C) := by
    unfold average
    field_simp [lpos.ne',cpos.ne']
    linear_combination (C:ℚ)*union
  have kk : (k:ℚ) = (s:ℚ)+L-C := by simp [k,Nat.cast_sub ht]
  have hd : (0:ℚ) ≤ L-C := sub_nonneg.mpr (by exact_mod_cast hl)
  change |average s L f-average 0 C f| ≤ 1
  apply (mul_le_mul_iff_left₀ lpos).mp
  rw [one_mul]
  calc
    _ = |(average s L f-average 0 C f)*(L:ℚ)| := by rw [abs_mul, abs_of_pos lpos]
    _ = _ := congrArg abs same
    _ ≤ |segment C k f| + |segment 0 s f| + |average 0 C f*((L:ℚ)-C)| := by
      grw [abs_sub,abs_sub]
    _ ≤ k*1300 + s*1300 + 1300*((L:ℚ)-C) := by
      rw [abs_mul,abs_of_nonneg hd]
      exact add_le_add (add_le_add (segment_abs C k hf) (segment_abs 0 s hf))
        (mul_le_mul_of_nonneg_right bnd hd)
    _ ≤ _ := by rw [kk]; linarith

theorem ordinary_mean_near {f : ℕ → ℚ} (hf : ∀ x, |f x| ≤ 1300) {s : ℕ}
    (hs : s ≤ 2*NormalBankCount.trim) :
    |average s NormalBankCount.ordinary f - average 0 freeSites f| ≤ 1 := by
  apply overlap hf free_overlap.2.1.le (by decide +kernel)
  have h : (2600:ℚ)*((NormalBankCount.ordinary:ℚ)-freeSites+(2*NormalBankCount.trim:ℕ)) ≤
      NormalBankCount.ordinary := by decide +kernel
  have hs' : (s:ℚ) ≤ (2*NormalBankCount.trim:ℕ) := by exact_mod_cast hs
  linarith

end CalibrationInformation.Normal.Lower
