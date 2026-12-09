module

public import KVReads.SharedMarks.ChargedBitsPacked
public import KVReads.SharedMarks.ChargedLevelArithmetic

/-! # Width of the actual survival-ratio input to the integer gap search -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedBits

open ChargedLevelArithmetic ChargedGrid

private theorem den_le_nat_ratio {q : ℚ} (a d : ℕ) (hd : 0 < d)
    (h : q = (a:ℚ)/d) : q.den ≤ d := by
  have he : q = Rat.divInt (a:ℤ) (d:ℤ) := by simpa [Rat.divInt_eq_div] using h
  have hv : (q.den:ℤ) ∣ (d:ℤ) := he ▸ Rat.den_dvd (a:ℤ) (d:ℤ)
  exact Nat.le_of_dvd hd (Int.ofNat_dvd.mp hv)

private theorem num_le_den {q : ℚ} (hn : 0 ≤ q) (hu : q ≤ 1) : q.num.natAbs ≤ q.den := by
  have hd : (0:ℚ) < q.den := by exact_mod_cast q.den_pos
  rw [← Rat.num_div_den q] at hn hu
  have hle := (div_le_one hd).mp hu
  have hnum : 0 ≤ (q.num : ℚ) := by
    simpa only [div_mul_cancel₀ _ hd.ne'] using mul_nonneg hn hd.le
  have hi : 0 ≤ q.num := by exact_mod_cast hnum
  have he : (q.num.natAbs : ℤ) ≤ (q.den : ℤ) :=
    (Int.natAbs_of_nonneg hi).trans_le (by exact_mod_cast hle)
  exact_mod_cast he

/-- Including both endpoints of the schedule, the numerator and reduced
denominator fit in `addressBits n + number of levels + 1` bits. -/
theorem survival_operands (n K k : ℕ) (j : Fin (k+1)) :
    let q := survival n K k j
    q.num.natAbs ≤ 2^(addressBits n+k+1) ∧ q.den ≤ 2^(addressBits n+k+1) := by
  let D : ℕ := 2^(gridExponent n K + (k-j.val))
  have hD : 1 ≤ D := Nat.one_le_pow _ _ (by decide)
  have hDr : (0:ℚ) < D := by exact_mod_cast (show 0 < D by omega)
  have hupper : upperCut n K k j = 1/(D:ℚ) := by simp [D, upperCut, cutoff]
  have hL : gridExponent n K ≤ addressBits n :=
    (Nat.log_le_clog 2 _).trans (Nat.clog_mono_right 2 ((Nat.div_le_self n K).trans (Nat.le_succ n)))
  have hDb : 2*D ≤ 2^(addressBits n+k+1) := by
    rw [pow_succ, Nat.mul_comm 2]
    exact Nat.mul_le_mul_right 2 (Nat.pow_le_pow_right (by decide : 0<2) (by omega))
  have hd : (survival n K k j).den ≤ 2*D := by
    by_cases hj : j.val = 0
    · have he : survival n K k j = ((D-1:ℕ):ℚ)/D := by
        simp only [survival, lowerCut, hj, ↓reduceIte, hupper, sub_zero, div_one]
        rw [Nat.cast_sub hD]
        push_cast
        field_simp
      exact (den_le_nat_ratio (D-1) D (by omega) he).trans (by omega)
    · have he : survival n K k j = ((2*(D-1):ℕ):ℚ)/(2*D-1:ℕ) := by
        have htwo : 1 ≤ 2*D := by omega
        simp only [survival, lowerCut, hj, ↓reduceIte, hupper]
        push_cast [Nat.cast_sub hD, Nat.cast_sub htwo]
        field_simp
      exact (den_le_nat_ratio (2*(D-1)) (2*D-1) (by omega) he).trans (by omega)
  have hv := survival_valid n K k j
  exact ⟨(num_le_den hv.1 hv.2).trans (hd.trans hDb), hd.trans hDb⟩

/-- A half-open binary prefix of the uniform is a valid cached word. -/
theorem prefixWord_width {w : ℝ} (hw : w ∈ Set.Ioc (0:ℝ) 1) (b : ℕ) :
    (prefixWord b w).natAbs ≤ 2^b := by
  have h := prefix_mem b w
  have hlo := (div_lt_iff₀ (by positivity : (0:ℝ) < 2^b)).mp h.1
  have hup := (le_div_iff₀ (by positivity : (0:ℝ) < 2^b)).mp h.2
  have hn : 0 ≤ prefixWord b w := by
    have hh : (0:ℝ) < (prefixWord b w : ℝ)+1 := lt_of_lt_of_le (mul_pos hw.1 (by positivity)) hup
    exact_mod_cast (show (-1:ℝ) < (prefixWord b w : ℝ) by linarith)
  have hlt : (prefixWord b w : ℝ) < (2:ℝ)^b := hlo.trans_le
    (by simpa using mul_le_mul_of_nonneg_right hw.2 (show (0:ℝ) ≤ 2^b by positivity))
  have hz : prefixWord b w < (2:ℤ)^b := by exact_mod_cast hlt
  exact_mod_cast (Int.natAbs_of_nonneg hn).trans_le hz.le

theorem grid_stage_bitWork (n K k m b : ℕ) (j : Fin (k+1)) {w : ℝ} (hw : w ∈ Set.Ioc (0:ℝ) 1) :
    let q := survival n K k j
    (packedStage q m b (prefixWord b w)).1 = gapStage q m b (prefixWord b w) ∧
    (packedStage q m b (prefixWord b w)).2 ≤ 40*(addressBits n+k+1 + 2*b + 2*addressBits m + 8)^4 := by
  exact packedStage_spec (survival_valid n K k j).1 (survival_valid n K k j).2 _ _ _
    (survival_operands n K k j).1 (survival_operands n K k j).2 (prefixWord_width hw b)

end KVReads.SharedMarks.ChargedBits
