module

public import KVReads.Li.Grid.Mass

/-! # Supplied grids and the paid starting rule

A threshold is stored as two positive integer operands. The shared factor
in the denominator is the dyadic scale used by the directed computation.
The caller can supply any positive rational, or request the one-level rule. -/

@[expose] public section

namespace KVReads.Li

open Halfspace (precision)

structure Level where
  s : ℕ
  k : ℕ
  deriving Repr, DecidableEq

def Level.Valid (l : Level) := 0 < l.s ∧ 0 < l.k

def Level.threshold (l : Level) (p : ℕ) : ℚ := l.s / ((2:ℚ)^p * l.k)

def Level.encode (p : ℕ) (t : ℚ) : Level := ⟨t.num.natAbs * 2^p, t.den⟩

theorem Level.encode_spec {t : ℚ} (ht : 0 < t) (p : ℕ) :
    (encode p t).Valid ∧ (encode p t).threshold p = t := by
  have hnum := Rat.num_pos.mpr ht
  have hd := t.den_pos
  have hn : (t.num.natAbs:ℚ) = t.num := by
    rw [← Int.cast_natCast, Int.natAbs_of_nonneg hnum.le]
  constructor
  · exact ⟨Nat.mul_pos (Int.natAbs_pos.mpr hnum.ne') (by positivity), hd⟩
  · dsimp only [encode, threshold]
    push_cast
    rw [hn, mul_comm ((2:ℚ)^p), mul_div_mul_right _ _ (by positivity), Rat.num_div_den]

theorem Level.positive {l : Level} (hl : l.Valid) (p : ℕ) : 0 < l.threshold p := by
  obtain ⟨hs,hk⟩ := hl
  unfold threshold
  positivity

def sampleBudget (H : ℕ) := H * 2^18

variable {B m H : ℕ}

def paidLevel (v : Summary B H) (h : Fin H) : Level := ⟨v.total h, sampleBudget H⟩

theorem sampleBudget_pos (h : Fin H) : 0 < sampleBudget H :=
  Nat.mul_pos (Fin.pos h) (by positivity)

variable [NeZero B] [NeZero m] {s : Scores B m H} {v : Summary B H}

theorem Sound.paid_valid (hv : Sound s v) (h : Fin H) : (paidLevel v h).Valid :=
  ⟨hv.total_pos h, sampleBudget_pos h⟩

omit [NeZero B] [NeZero m] in
theorem paid_value (v : Summary B H) (m : ℕ) (h : Fin H) :
    ((paidLevel v h).threshold (precision (B*m)):ℝ) = v.bound m h / sampleBudget H := by
  dsimp only [Level.threshold, paidLevel, Summary.bound]
  push_cast
  rw [div_mul_eq_div_div]

/-- Equation (3). The upper end is used by the probability proof.
The lower end explains the possible factor of m in the number of hits. -/
theorem Sound.paid_range (hv : Sound s v) (h : Fin H) :
    let τ : ℝ := (paidLevel v h).threshold (precision (B*m))
    mass s h / (m * (sampleBudget H:ℝ)) ≤ τ ∧ τ ≤ 2 * mass s h / sampleBudget H := by
  have hm := NeZero.pos m
  dsimp only
  rw [paid_value, div_mul_eq_div_div]
  exact ⟨div_le_div_of_nonneg_right
    ((div_le_iff₀ (by positivity)).mpr (by rw [mul_comm]; exact hv.mass_lower h))
      (by positivity), div_le_div_of_nonneg_right (hv.mass_upper h) (by positivity)⟩

end KVReads.Li
