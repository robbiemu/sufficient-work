module

public import CalibrationInformation.Normal.Bank.Domain

/-! Inside the BF16 envelope, testing the two tabulated endpoints is an
equivalent per-coordinate test. The three integer rounding branches preserve
order, including at the ties sent to even. -/

@[expose] public section

namespace CalibrationInformation.Normal

private theorem nearest_mono (d : ℕ) : Monotone (fun n ↦ nearest n d) := by
  intro a b h
  change nearest a d ≤ nearest b d
  have hq : a/d ≤ b/d := Nat.div_le_div_right h
  by_cases he : a/d = b/d
  · have ha := Nat.mod_add_div a d
    have hb := Nat.mod_add_div b d
    rw [he] at ha
    have hr : a%d ≤ b%d := by omega
    dsimp only [nearest]
    rw [he]
    split_ifs <;> omega
  · dsimp only [nearest]
    split_ifs <;> omega

private theorem code_mono (cap : ℕ) (s : ℤ) : Monotone (codeUnits cap s) := by
  intro x y h
  by_cases hx : x < 0
  · by_cases hy : y < 0
    · have hold : y.natAbs ≤ x.natAbs := by omega
      have hn := min_le_min_left cap (nearest_mono s.toNat hold)
      simp only [codeUnits,hx,hy,↓reduceIte,neg_one_mul]
      exact neg_le_neg (by exact_mod_cast hn)
    · simp only [codeUnits,hx,hy,↓reduceIte,neg_one_mul,one_mul]
      omega
  · have hy : ¬y < 0 := by omega
    have hold : x.natAbs ≤ y.natAbs := by omega
    have hn := min_le_min_left cap (nearest_mono s.toNat hold)
    simp only [codeUnits,hx,hy,↓reduceIte,one_mul]
    exact_mod_cast hn

theorem cell_iff_interval (s : ScaleClass) {q z : ℤ} (hq : q.natAbs < 128) :
    InCell s q z ↔ Allowed z ∧ cellLo s q ≤ z ∧ z ≤ cellHi s q := by
  constructor
  · intro h
    exact ⟨h.1, cell_bounds h⟩
  · rintro ⟨ha,lo,hi⟩
    obtain ⟨left,right⟩ := cell_endpoints s hq
    have lower := (code_mono 127 s.scale) lo
    have upper := (code_mono 127 s.scale) hi
    rw [left.2.2] at lower
    rw [right.2.2] at upper
    have hl := left.2.1
    have hr := right.2.1
    refine ⟨ha, ?_, le_antisymm upper lower⟩
    omega

theorem consistent_iff_intervals (t : Bool) (x : Batch) : Consistent t x ↔
    (∀ c p, Allowed (x c p) ∧ cellLo (scaleClass c) (aCode t c p) ≤ x c p ∧
      x c p ≤ cellHi (scaleClass c) (aCode t c p)) ∧ ∀ c, HasPeak c (x c) := by
  rw [consistent_iff]
  simp only [cell_iff_interval _ (aCode_bounded _ _ _)]

end CalibrationInformation.Normal
