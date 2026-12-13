module

public import KVReads.Li.Cost.Limit

/-! # One width bound for all full blocks

For m² blocks of size m the total and block addresses both cost a
constant multiple of the bit length of m. Include the retry sampler's
larger base and the fixed head count in that comparison.
-/

@[expose] public section

namespace KVReads.Li.Cost

open SharedMarks.ChargedBits (addressBits)

private theorem size_mul (x y : ℕ) : (x*y).size ≤ x.size + y.size := by
  rw [Nat.size_le, pow_add]
  exact (Nat.mul_le_mul_right y (Nat.lt_size_self x).le).trans_lt
    (Nat.mul_lt_mul_of_pos_left (Nat.lt_size_self y) (by positivity))

def widthFactor (H : ℕ) : ℕ := 8192 * (H+1024)

theorem paid_widths (H m b : ℕ) :
    let w := tariffBits (m^2) m H b 0
    let u := widthFactor H * (b + m.size + 1)
    w ≤ u ∧ Marks.base m H w ≤ u := by
  have hm : (m^2).size ≤ m.size + m.size := by rw [sq]; exact size_mul m m
  have hn := size_mul (m^2) m
  have ha : addressBits m ≤ m.size := Nat.clog_le_of_le_pow (Nat.lt_size_self m)
  have hh : H ≤ H * (b + m.size + 1) := Nat.le_mul_of_pos_right _ (Nat.succ_pos _)
  dsimp only [Marks.base, tariffBits, operandBits, widthFactor]
  rw [Nat.mul_assoc 8192, Nat.add_mul H]
  constructor <;> omega

noncomputable def inputWidth (m b : ℕ) : ℝ := ((b + m.size + 1 : ℕ):ℝ)

theorem one_le_inputWidth (m b : ℕ) : 1 ≤ inputWidth m b := by
  unfold inputWidth
  exact_mod_cast Nat.succ_pos (b + m.size)

theorem paid_powers (H m b : ℕ) :
    let w := tariffBits (m^2) m H b 0
    let u := (widthFactor H:ℝ)^degree * (inputWidth m b)^degree
    (w:ℝ)^degree ≤ u ∧ (Marks.base m H w:ℝ)^degree ≤ u := by
  have h {x : ℕ} (hx : x ≤ widthFactor H * (b + m.size + 1)) :
      (x:ℝ)^degree ≤ (widthFactor H:ℝ)^degree * (inputWidth m b)^degree := by
    rw [← mul_pow, inputWidth]
    exact pow_le_pow_left₀ (by positivity) (by exact_mod_cast hx) degree
  exact ⟨h (paid_widths H m b).1, h (paid_widths H m b).2⟩

end KVReads.Li.Cost
