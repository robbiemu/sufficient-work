module

public import CalibrationInformation.Normal.Lower.Grid

/-! The three public displacement grids and their endpoint slack. The fine
bias grid is available in the first three high columns, including column 15. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset

def actualLimit (j : HighCol) : ℚ :=
  if j.val < 3 then peak else if j.val < 7 then 967/64 else 7/64

def resolution (j : HighCol) : ℚ := if j.val < 3 then 13/1048576 else 7/32768

theorem limit_le_actual : ∀ j, limit j ≤ actualLimit j := by decide +kernel
theorem resolution_small : ∀ j, resolution j < 1/4096 := by decide +kernel
theorem a_pos : ∀ j, 0 < a j := by decide +kernel

theorem shared_round (j : HighCol) (y : ℚ) (hy : |y| ≤ actualLimit j) :
    ∃ v : Shared, v.Valid j ∧ |displacement v j - y| ≤ resolution j := by
  by_cases h : j.val < 3
  · have hy' : |y| ≤ 512*(15/256) + (256*(7/16384) + 9216*(13/524288)) := by
      convert hy using 1; norm_num [actualLimit, h, peak]
    obtain ⟨p,hp,hr⟩ := centered_grid 512 (15/256) _ y (by norm_num) hy'
    obtain ⟨k,hk,ht⟩ := centered_grid 256 (7/16384) (9216*(13/524288)) _ (by norm_num) hr
    obtain ⟨b,hb,he⟩ := centered_grid 9216 (13/524288) (13/1048576) _ (by norm_num)
      (by linarith : |y-p*(15/256)-k*(7/16384)| ≤ _)
    obtain ⟨w,hw,hm⟩ := split_level 36 256 b hb
    have hw' : (∑ k, (w k : ℚ)) = b := by exact_mod_cast hw
    refine ⟨⟨p,k,w⟩, ⟨hp, hk, hm, fun hn ↦ by omega, fun hn ↦ by omega⟩, ?_⟩
    simp only [displacement, resolution, h, ↓reduceIte, hw']
    rw [abs_le] at he ⊢
    constructor <;> linarith [he.1, he.2]
  · by_cases h' : j.val < 7
    · have hy' : |y| ≤ 512*(15/512) + 256*(7/16384) := by
        convert hy using 1; norm_num [actualLimit,h,h']
      obtain ⟨p,hp,hr⟩ := centered_grid 512 (15/512) (256*(7/16384)) y (by norm_num) hy'
      obtain ⟨k,hk,he⟩ := centered_grid 256 (7/16384) (7/32768) _ (by norm_num)
        (by linarith : |y-p*(15/512)| ≤ _)
      refine ⟨⟨p,k,fun _ ↦ 0⟩, ⟨hp,hk,by simp,fun hn ↦ by omega,by simp⟩, ?_⟩
      simp [displacement,resolution,h]
      rw [abs_le] at he ⊢
      constructor <;> linarith [he.1,he.2]
    · have hy' : |y| ≤ 256*(7/16384) + 7/32768 := by
        simp [actualLimit,h,h'] at hy
        linarith
      obtain ⟨k,hk,he⟩ := centered_grid 256 (7/16384) (7/32768) _ (by norm_num) hy'
      refine ⟨⟨0,k,fun _ ↦ 0⟩, ⟨by simp,hk,by simp,by simp,by simp⟩, ?_⟩
      simp [displacement,resolution,h, abs_sub_comm] at he ⊢
      exact he

private theorem sum_extras_bound (u : Shared) (j : HighCol) (h : u.Valid j) :
    |∑ k, (u.extras k : ℚ)| ≤ 9216 := by
  calc
    _ ≤ ∑ k, |(u.extras k : ℚ)| := abs_sum_le_sum_abs _ _
    _ ≤ ∑ _ : Fin 36, (256 : ℚ) := by
      apply sum_le_sum
      intro k _
      exact_mod_cast h.2.2.1 k
    _ = _ := by norm_num

theorem displacement_bound (u : Shared) (j : HighCol) (h : u.Valid j) :
    |displacement u j| ≤ actualLimit j := by
  have hp : |(u.length : ℚ)| ≤ 512 := by exact_mod_cast h.1
  have ha : |(u.anchor : ℚ)| ≤ 256 := by exact_mod_cast h.2.1
  have he := sum_extras_bound _ _ h
  rw [abs_le] at hp ha he ⊢
  by_cases h1 : j.val < 3
  · simp [displacement, actualLimit,h1,peak]
    constructor <;> linarith [hp.1,hp.2,ha.1,ha.2,he.1,he.2]
  · have ex := h.2.2.2.2 (by omega)
    by_cases h2 : j.val < 7
    · simp [displacement,actualLimit,h1,h2,ex]
      constructor <;> linarith [hp.1,hp.2,ha.1,ha.2]
    · simp [displacement,actualLimit,h1,h2,ex,h.2.2.2.1 (by omega)]
      constructor <;> linarith [ha.1,ha.2]

end CalibrationInformation.Normal.Lower
