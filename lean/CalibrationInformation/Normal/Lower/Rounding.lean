module

public import CalibrationInformation.Normal.Lower.SharedGrid
public import CalibrationInformation.Normal.Lower.Rates
import Mathlib.Tactic.LinearCombination

/-! Round column 15 last. Its 1/128 slack absorbs the errors of the other 18
coordinates. Every weighted displacement is an integer number of gain ticks. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset

def coordError (j : HighCol) : ℚ := if j = 2 then 1/128 else 1/4096

def signedShift (s : Shift) : ℤ := (s.val : ℤ) - (NormalBankCount.shifts/2 : ℕ)

theorem shift_ticks (s : Shift) :
    (NormalBankCount.scale : ℚ)*shiftValue s = signedShift s := by
  have hs : (NormalBankCount.scale : ℚ) ≠ 0 := by decide +kernel
  have hH : (NormalBankCount.scale : ℚ)*H = (NormalBankCount.shifts/2 : ℕ) := by decide +kernel
  unfold shiftValue signedShift
  push_cast
  rw [mul_sub, mul_div_cancel₀ _ hs, hH]
  congr 1

private theorem dot_split (v : Vector) :
    dot a v = (∑ j ∈ univ.erase (2 : HighCol), a j*v j) + v 2 := by
  unfold dot
  rw [← sum_erase_add (a := (2:HighCol)) (h := mem_univ _) (f := fun j ↦ a j*v j)]
  rw [show a 2 = 1 by decide, one_mul]

structure Rounded (s : Shift) (v : Vector) (u : HighCol → Shared) where
  valid : ∀ j, (u j).Valid j
  coord : ∀ j, |displacement (u j) j - v j| ≤ coordError j
  ticks : |commonTicks u - signedShift s| < (NormalBankCount.trim : ℤ)

theorem round_common (s : Shift) (v : Vector) (hv : Fits (shiftValue s) v) :
    ∃ u, Rounded s v u := by
  classical
  choose p hp he using fun j ↦ shared_round j (v j) ((hv.2 j).trans (limit_le_actual j))
  let w (j : HighCol) := displacement (p j) j
  let err := ∑ j ∈ univ.erase (2 : HighCol), a j * (v j - w j)
  let budget := ∑ j ∈ univ.erase (2 : HighCol), a j * (1/4096)
  have hb : budget + resolution 2 < 1/128 := by unfold budget; decide +kernel
  have he' : |err| ≤ budget := by
    apply (abs_sum_le_sum_abs _ _).trans
    apply sum_le_sum
    intro j _
    rw [abs_mul, abs_of_pos (a_pos j), abs_sub_comm]
    exact mul_le_mul_of_nonneg_left ((he j).trans (resolution_small j).le) (a_pos j).le
  let y := v 2 + err
  have hy : |y| ≤ actualLimit 2 := by
    have h0 := hv.2 2
    have hh := abs_add_le (v 2) err
    norm_num [actualLimit, limit, peak, resolution] at h0 hb ⊢
    dsimp [y]
    linarith
  obtain ⟨p₂,hp₂,he₂⟩ := shared_round 2 y hy
  let u := Function.update p (2:HighCol) p₂
  have hm (j : HighCol) (hj : j ≠ 2) : u j = p j := by simp [u, hj]
  have h2 : u (2:HighCol) = p₂ := by simp [u]
  refine ⟨u, ⟨?_, ?_, ?_⟩⟩
  · intro j
    by_cases hj : j = 2
    · simpa [hj,h2] using hp₂
    · rw [hm j hj]; exact hp j
  · intro j
    by_cases hj : j = 2
    · subst j
      rw [h2]
      calc
        _ = |(displacement p₂ 2 - y) + err| := by dsimp [y]; ring_nf
        _ ≤ |displacement p₂ 2-y| + |err| := abs_add_le _ _
        _ ≤ resolution 2 + budget := add_le_add he₂ he'
        _ ≤ _ := by simp [coordError]; linarith
    · rw [hm j hj]
      simpa [coordError,hj] using (he j).trans (resolution_small j).le
  · have saved : (∑ j ∈ univ.erase (2 : HighCol), a j * displacement (u j) j) =
        ∑ j ∈ univ.erase (2 : HighCol), a j*w j := by
      apply sum_congr rfl
      intro j hj
      rw [hm j (mem_erase.mp hj).1]
    have del : dot a (fun j ↦ displacement (u j) j) - shiftValue s = displacement p₂ 2 - y := by
      rw [← hv.1, dot_split, dot_split v, saved, h2]
      simp only [y,err,mul_sub,sum_sub_distrib]
      ring
    have sig : ((commonTicks u - signedShift s : ℤ) : ℚ) =
        (NormalBankCount.scale : ℚ)*(displacement p₂ 2-y) := by
      push_cast
      rw [commonTicks_eq, ← shift_ticks, ← mul_sub, del]
    have pos : (0:ℚ) < NormalBankCount.scale := by decide +kernel
    have margin : (NormalBankCount.scale : ℚ)*resolution 2 < NormalBankCount.trim := by decide +kernel
    have final : |((commonTicks u - signedShift s : ℤ) : ℚ)| < NormalBankCount.trim := by
      rw [sig, abs_mul, abs_of_pos pos]
      exact (mul_le_mul_of_nonneg_left he₂ pos.le).trans_lt margin
    exact_mod_cast final

end CalibrationInformation.Normal.Lower
