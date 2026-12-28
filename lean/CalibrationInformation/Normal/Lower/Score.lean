module

public import CalibrationInformation.Normal.Lower.Allocation
public import CalibrationInformation.Normal.Lower.SharedGrid
import Mathlib.Tactic.FieldSimp

/-! Compare the realized linear contribution with the continuous greedy
allocation at the midpoint of each integer request cell. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset

def ratio (c : Vector) (p : InputField) : ℚ := c p.1 / (NormalBankCount.scale * a p.1)

def freeScore (c : Vector) (v : Selection) : ℚ :=
  ∑ p, c p.1 * freeFactor p * (v.signed p : ℚ)

def modelScore (c : Vector) (o : Order) (x : ℕ) : ℚ :=
  ∑ p, ratio c p * (midGrant o x p - (capacity p : ℚ)/2)

theorem scale_pos : (0:ℚ) < NormalBankCount.scale := by decide +kernel

theorem amp_nonneg : ∀ p, 0 ≤ fieldAmp p := by decide +kernel

theorem ratio_half (c : Vector) (p : InputField) :
    ratio c p * ((capacity p : ℚ)/2) = c p.1 * fieldAmp p := by
  rw [capacity_eq]
  unfold ratio
  field_simp [scale_pos.ne', (a_pos p.1).ne']

theorem ratio_step (c : Vector) (p : InputField) :
    ratio c p * (step p : ℚ) = c p.1 * ((fieldWeight p.2 : ℚ)/(52*4096)) := by
  have h : ∀ p : InputField, (step p : ℚ) =
      (NormalBankCount.scale : ℚ)*a p.1*((fieldWeight p.2 : ℚ)/(52*4096)) := by decide +kernel
  rw [h p]
  unfold ratio
  field_simp [scale_pos.ne', (a_pos p.1).ne']

theorem abs_ratio (c : Vector) (p : InputField) : |ratio c p| = ratio (fun j ↦ |c j|) p := by
  simp [ratio,abs_div,abs_of_pos (mul_pos scale_pos (a_pos _))]

theorem ratio_step_small {c : Vector} (hc : ∀ j, |c j| ≤ 150) (p : InputField) :
    |ratio c p| * (step p : ℚ) ≤ 1 := by
  rw [abs_ratio,ratio_step]
  calc
    _ ≤ 150*((fieldWeight p.2 : ℚ)/(52*4096)) := by gcongr; exact hc _
    _ ≤ 1 := by have he : ∀ k : Field, 150*((fieldWeight k : ℚ)/(52*4096)) ≤ 1 := by decide +kernel
                exact he _

theorem abs_modelScore {c : Vector} (hc : ∀ j, |c j| ≤ 150) (o : Order) (x : ℕ) :
    |modelScore c o x| ≤ 1300 := by
  apply (abs_sum_le_sum_abs _ _).trans
  have maxScore : (∑ p : InputField, 150*fieldAmp p) ≤ 1300 := by decide +kernel
  apply le_trans _ maxScore
  apply sum_le_sum
  intro p _
  obtain ⟨lo,hi⟩ := mid_bounds o x p
  have hh : |midGrant o x p - (capacity p : ℚ)/2| ≤ capacity p/2 :=
    abs_le.mpr ⟨by linarith,by linarith⟩
  rw [abs_mul]
  calc
    _ ≤ |ratio c p| * ((capacity p : ℚ)/2) := mul_le_mul_of_nonneg_left hh (abs_nonneg _)
    _ = |c p.1| * fieldAmp p := by rw [abs_ratio,ratio_half]
    _ ≤ _ := mul_le_mul_of_nonneg_right (hc _) (amp_nonneg _)

theorem model_full (c : Vector) (o : Order) {x : ℕ} (hx : freeSites ≤ x) :
    modelScore c o x = dot c freeAmp := by
  unfold modelScore
  simp_rw [mid_full o x hx, sub_half, ratio_half]
  rw [Fintype.sum_prod_type]
  simp [← mul_sum,fieldAmp_sum,dot]

theorem freeScore_eq (c : Vector) (o : Order) (x : ℕ) {v : Selection} (h : Assigned o x v) :
    freeScore c v = ∑ p, ratio c p*((sent o x p : ℕ) - (capacity p : ℚ)/2) := by
  apply sum_congr rfl
  intro p _
  by_cases hr : reserved p = true
  · simp [freeFactor,fieldAmp,hr,capacity,sent_reserved o x hr]
  · have hf := h.free p (by simpa using hr)
    simp only [Selection.signed,hf,Int.cast_sub,Int.cast_natCast,Int.cast_ofNat,
      sent,Nat.cast_mul, mul_sub,ratio_half]
    rw [show fieldAmp p = (fieldWeight p.2 : ℚ)/832 by simp [fieldAmp,hr]]
    unfold freeFactor
    simp [fieldAmp,hr,← mul_assoc, ratio_step]
    ring

private theorem rounding_gap (o : Order) (x : ℕ) (p : InputField) :
    |(sent o x p : ℚ) - midGrant o x p| ≤ step p := by
  by_cases hh : begins o p ≤ x ∧ x < begins o p+capacity p
  · have hg : grant o x p = x-begins o p := by unfold grant; omega
    have re : (sent o x p : ℚ) + (rest o x p : ℚ) = (x-begins o p : ℕ) := by
      exact_mod_cast (sent_add_rest o x p).trans hg
    have rb : (rest o x p : ℚ)+1 ≤ step p := by exact_mod_cast Nat.succ_le_of_lt (rest_lt o x p)
    simp only [midGrant, not_lt.mpr hh.1, hh.2, ↓reduceIte]
    rw [abs_le]
    constructor <;> linarith [Nat.cast_nonneg (α := ℚ) (rest o x p)]
  · rw [(outside_exact _ _ _ hh).2, sub_self,abs_zero]
    positivity

theorem freeScore_near {c : Vector} (hc : ∀ j, |c j| ≤ 150) (o : Order) (x : ℕ)
    {v : Selection} (h : Assigned o x v) : |freeScore c v - modelScore c o x| ≤ 1 := by
  rw [freeScore_eq c o x h]
  unfold modelScore
  rw [←sum_sub_distrib]
  let delta (p : InputField) := ratio c p * ((sent o x p : ℚ) - midGrant o x p)
  have he : (∑ p, (ratio c p*((sent o x p : ℚ)-(capacity p : ℚ)/2) -
      ratio c p*(midGrant o x p-(capacity p : ℚ)/2))) = ∑ p, delta p := by
    apply sum_congr rfl
    intro p _
    unfold delta
    ring
  rw [he]
  have exactOutside (p : InputField) (hp : ¬(begins o p ≤ x ∧ x < begins o p+capacity p)) :
      delta p = 0 := by simp [delta, (outside_exact _ _ _ hp).2]
  by_cases hi : ∃ p, begins o p ≤ x ∧ x < begins o p+capacity p
  · obtain ⟨p,hp⟩ := hi
    rw [sum_eq_single_of_mem p (mem_univ _)]
    · unfold delta
      rw [abs_mul]
      exact (mul_le_mul_of_nonneg_left (rounding_gap o x p) (abs_nonneg _)).trans
        (ratio_step_small hc p)
    · intro q _ hq
      exact exactOutside q (fun e ↦ hq (inside_unique o e hp))
  · have h0 (p : InputField) := exactOutside p (fun e ↦ hi ⟨p,e⟩)
    simp [h0]

end CalibrationInformation.Normal.Lower
