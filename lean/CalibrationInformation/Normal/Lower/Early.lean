module

public import CalibrationInformation.Normal.Lower.Early.Cover
public import CalibrationInformation.Normal.Lower.Early.Seed

/-! The independent early baseline interval. Choose four exact squares, then
fill the nine later columns in order. Each column preserves the previous
interval of loss ticks under every admissible translation. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset

namespace Early

private def Represents (t : Bool) (d : LowDigits) (n : ℕ) (z : ℤ) : Prop :=
  ∃ x : EarlyCol → Inputs, (∀ j, (x j).Valid j) ∧
    (∀ j, 4+n ≤ j.val → x j = zero) ∧ (∑ j, ticks t d j (x j)) = z

private theorem seed_represents (t : Bool) (d : LowDigits) (z : ℤ)
    (hz : 0 ≤ z) (hl : z < sites 0) : Represents t d 0 z := by
  rw [sites_zero] at hl
  let v : Fin (2^72) := ⟨z.toNat, by omega⟩
  obtain ⟨roots, hv, hs⟩ := four_square_seed t d v
  let x (j : EarlyCol) := if h : j.val < 4 then roots ⟨j.val,h⟩ else zero
  have seed (j : Fin 4) : x (j.castAdd 9) = roots j := by simp [x,j.isLt]
  have rest (j : Fin 9) : x (j.natAdd 4) = zero := by simp [x]
  refine ⟨x, ?_, ?_, ?_⟩
  · intro j
    by_cases h : j.val < 4
    · have hj : (⟨j.val,h⟩ : Fin 4).castAdd 9 = j := Fin.ext rfl
      simpa only [x, h, ↓reduceDIte, hj] using hv ⟨j.val,h⟩
    · simpa only [x, h, ↓reduceDIte] using zero_valid j
  · intro j hj
    simp [x, show ¬j.val < 4 by omega]
  · rw [Fin.sum_univ_add (a := 4) (b := 9)]
    simp only [seed, rest, ticks_zero, sum_const_zero, add_zero, hs]
    exact Int.toNat_of_nonneg hz

private theorem represents (t : Bool) (d : LowDigits) (n : ℕ) (hn : n ≤ 9)
    (z : ℤ) (h₀ : 0 ≤ z) (h₁ : z < sites n) : Represents t d n z := by
  induction n generalizing z with
  | zero => exact seed_represents t d z h₀ h₁
  | succ n ih =>
    let s : Stage := ⟨n,by omega⟩
    have bound : z < (sites s.val : ℤ)+growth s := by
      rw [← Nat.cast_add, ← sites_succ]
      exact h₁
    obtain ⟨v, hv, lo, hi⟩ := column_cover t d s z h₀ bound
    obtain ⟨x, hx, hu, he⟩ := ih (by omega) _ lo hi
    let j := stageCol s
    have unused : x j = zero := hu j (by simp [j,stageCol,s])
    refine ⟨Function.update x j v, ?_, ?_, ?_⟩
    · intro k
      by_cases h : k = j
      · subst k; simpa using hv
      · simpa [Function.update_of_ne h] using hx k
    · intro k hk
      have hn' : k ≠ j := by
        intro h
        subst k
        simp [j,stageCol,s] at hk
      rw [Function.update_of_ne hn']
      exact hu k (by omega)
    · have entry (k : EarlyCol) : ticks t d k (Function.update x j v k) =
          ticks t d k (x k) + if k = j then ticks t d j v else 0 := by
        by_cases h : k = j
        · subst k; simp [unused]
        · simp [h]
      simp only [entry, sum_add_distrib, sum_ite_eq', mem_univ, ↓reduceIte, he, j, sub_add_cancel]

theorem all_columns (t : Bool) (d : LowDigits) (z : Fin (1199*(52*76)*2^80+1)) :
    ∃ x : EarlyCol → Inputs, (∀ j, (x j).Valid j) ∧ (∑ j, ticks t d j (x j)) = z.val := by
  have h : z.val < sites 9 := lt_of_lt_of_le z.isLt final_capacity
  obtain ⟨x,hv,_,he⟩ := represents t d 9 le_rfl z.val (Int.natCast_nonneg _) (by exact_mod_cast h)
  exact ⟨x,hv,he⟩

end Early

/-- Both tasks attain every specified baseline adjustment, with all physical
BF16 zero-code constraints and the original low digits and high fields. -/
theorem earlyInterval : EarlyInterval := by
  intro t d f u _ _ n
  obtain ⟨x, hv, hs⟩ := Early.all_columns t d n
  exact ⟨Early.assemble x, Early.assemble_valid hv, by rw [Early.baseline_assemble, hs]⟩

end CalibrationInformation.Normal.Lower
