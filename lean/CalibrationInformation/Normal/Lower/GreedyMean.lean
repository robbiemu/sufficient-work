module

public import CalibrationInformation.Normal.Lower.Midpoints
public import CalibrationInformation.Normal.Lower.GreedyPairs

/-! The free-field mean over its full interval is the pairwise expression
`greedyMean`. The factor 52 from the repeated rows is included in every
field amplitude. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset

private theorem whole_mean (c : Vector) (o : Order) (h : Antitone (ratio c ∘ o)) :
    4*segment 0 freeSites (modelScore c o) =
      ∑ p, ∑ q, (capacity p : ℚ)*capacity q*|ratio c p-ratio c q| := by
  let w (k : Fin 76) : ℚ := capacity (o k)
  have total : (freeSites : ℚ) = ∑ k, w k := by
    unfold freeSites w
    push_cast
    rw [← o.sum_comp (fun p ↦ (capacity p : ℚ))]
  have before (k : Fin 76) : (begins o (o k) : ℚ) = ∑ l, if l < k then w l else 0 := by
    simp only [begins,start,Equiv.symm_apply_apply,Fin.val_fin_lt,Nat.cast_sum,Nat.cast_ite,
      Nat.cast_zero,Function.comp_apply,w]
  have both (F : InputField → InputField → ℚ) :
      (∑ k, ∑ l, F (o k) (o l)) = ∑ p, ∑ q, F p q := by
    simp_rw [o.sum_comp]
    exact o.sum_comp (fun p ↦ ∑ q, F p q)
  rw [sum_modelScore, ← o.sum_comp (fun p ↦ ratio c p * ((capacity p : ℚ)/2) * _)]
  simp_rw [total,before]
  exact (sorted_pair_sum (ratio c ∘ o) w h).trans (both (fun p q ↦ (capacity p : ℚ)*capacity q*|ratio c p-ratio c q|))

private theorem pair_scale (c : Vector) (p q : InputField) :
    (capacity p : ℚ)*capacity q*|ratio c p-ratio c q| =
      (4*NormalBankCount.scale)*(fieldAmp p*fieldAmp q*
        |c p.1*a q.1 - c q.1*a p.1|) := by
  have z₁ := (a_pos p.1).ne'
  have z₂ := (a_pos q.1).ne'
  have diff : ratio c p - ratio c q =
      (c p.1*a q.1 - c q.1*a p.1)/(NormalBankCount.scale*a p.1*a q.1) := by
    unfold ratio
    field_simp [scale_pos.ne',z₁,z₂]
  rw [diff,abs_div,abs_of_pos (mul_pos (mul_pos scale_pos (a_pos _)) (a_pos _)),
    capacity_eq,capacity_eq]
  field_simp [scale_pos.ne',z₁,z₂]
  ring

private theorem sum_fields (f : HighCol → ℚ) :
    (∑ p : InputField, fieldAmp p*f p.1) = ∑ j, freeAmp j*f j := by
  rw [Fintype.sum_prod_type]
  simp only [← sum_mul, fieldAmp_sum]

private theorem two_fields (F : HighCol → HighCol → ℚ) :
    (∑ p : InputField, ∑ q : InputField, fieldAmp p*fieldAmp q*F p.1 q.1) =
    ∑ j, ∑ k, freeAmp j*freeAmp k*F j k := by
  simp_rw [mul_assoc, ←mul_sum, sum_fields]
  exact sum_fields (fun j ↦ ∑ k, freeAmp k*F j k)

theorem descending_mean (c : Vector) :
    average 0 freeSites (modelScore c (descending c)) = greedyMean c := by
  let F (j k : HighCol) := |c j*a k - c k*a j|
  let vals (j k : HighCol) := freeAmp j*freeAmp k*F j k
  have sym (j k : HighCol) : vals j k = vals k j := by
    unfold vals F
    rw [abs_sub_comm (c j*a k) (c k*a j)]
    ring
  have diag (j : HighCol) : vals j j = 0 := by simp [vals,F]
  have hs := whole_mean c (descending c) (descending_order c)
  simp_rw [pair_scale, ← mul_sum] at hs
  change 4*segment 0 freeSites (modelScore c (descending c)) = 4*NormalBankCount.scale*
    (∑ p : InputField, ∑ q : InputField, fieldAmp p*fieldAmp q*F p.1 q.1) at hs
  rw [two_fields] at hs
  change 4*segment 0 freeSites (modelScore c (descending c)) = 4*NormalBankCount.scale*
    (∑ j, ∑ k, vals j k) at hs
  rw [double_triangle vals sym diag] at hs
  let total := ∑ j, ∑ k, if k < j then vals j k else 0
  have exactSum : segment 0 freeSites (modelScore c (descending c)) = 2*NormalBankCount.scale*total :=
    by dsimp [total]; linarith
  change segment 0 freeSites (modelScore c (descending c))/(freeSites:ℚ) = total/dot a freeAmp
  rw [freeSites_eq,exactSum]
  field_simp [scale_pos.ne']

def negative (c : Vector) : Vector := fun j ↦ -c j

theorem model_negative (c : Vector) (o : Order) (x : ℕ) :
    modelScore (negative c) o x = -modelScore c o x := by
  unfold modelScore
  rw [←sum_neg_distrib]
  apply sum_congr rfl
  intro p _
  unfold ratio negative
  ring

theorem mean_negative (c : Vector) : greedyMean (negative c) = greedyMean c := by
  have e (j k : HighCol) :
      (negative c) j*a k - (negative c) k*a j = -(c j*a k - c k*a j) := by dsimp [negative]; ring
  simp only [greedyMean,e,abs_neg]

end CalibrationInformation.Normal.Lower
