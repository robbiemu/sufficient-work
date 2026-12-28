module

public import CalibrationInformation.Normal.Bank.Products
public import CalibrationInformation.Normal.Bank.Domain
public import CalibrationInformation.Normal.Bank.Blocks
public import CalibrationInformation.Normal.Service

/-! Public linear bounds for the common and private dot products. The gain
bounds combine the coefficients of every output row on each input coordinate
before selecting the BF16 endpoints. -/

@[expose] public section

namespace CalibrationInformation.Normal.Upper

open Finset

/-- One endpoint of the range of a weighted scalar in a public cell. -/
def extreme (upper : Bool) (s : ScaleClass) (q w : ℤ) : ℤ :=
  if w = 0 then 0 else if 0 ≤ w then w * (if upper then cellHi s q else cellLo s q)
  else w * (if upper then cellLo s q else cellHi s q)

theorem extreme_bounds {s : ScaleClass} {q z : ℤ} (hz : InCell s q z) (w : ℤ) :
    extreme false s q w ≤ w*z ∧ w*z ≤ extreme true s q w := by
  obtain ⟨lo,hi⟩ := cell_bounds hz
  by_cases zero : w = 0
  · simp [extreme, zero]
  by_cases pos : 0 ≤ w
  · simpa [extreme, zero, pos] using
      And.intro (mul_le_mul_of_nonneg_left lo pos) (mul_le_mul_of_nonneg_left hi pos)
  · have hn : w ≤ 0 := by omega
    simpa [extreme, zero, pos] using
      And.intro (mul_le_mul_of_nonpos_left hi hn) (mul_le_mul_of_nonpos_left lo hn)

def commonBound (upper t : Bool) (c : Col) (w : Common → ℤ) : ℤ :=
  ∑ b, (blockCount b : ℤ) *
    extreme upper (scaleClass c) (aCode t c (commonAddr (representative b))) (w (representative b))

def privateBound (upper : Bool) (c : Col) (w : Field → ℤ) : ℤ :=
  ∑ f, extreme upper (scaleClass c) 0 (w f)

theorem common_bounds {t : Bool} {x : Batch} (hx : Consistent t x)
    (c : Col) (w : Common → ℤ) (hw : ∀ p, w p = w (representative (blockOf p))) :
    commonBound false t c w ≤ ∑ p, w p * x c (commonAddr p) ∧
    (∑ p, w p * x c (commonAddr p)) ≤ commonBound true t c w := by
  have eqn (side : Bool) :
      (∑ p, extreme side (scaleClass c) (aCode t c (commonAddr p)) (w p)) =
        commonBound side t c w := by
    apply sum_common_blocks
    intro p
    rw [hw p, aCode_block t c p]
  have term (p : Common) := extreme_bounds ((consistent_iff t x).mp hx |>.1 c (commonAddr p)) (w p)
  rw [← eqn false, ← eqn true]
  exact ⟨sum_le_sum (fun p _ ↦ (term p).1), sum_le_sum (fun p _ ↦ (term p).2)⟩

theorem private_bounds {t : Bool} {x : Batch} (hx : Consistent t x)
    (i : Tile) (c : Col) (w : Field → ℤ) :
    privateBound false c w ≤ ∑ f, w f * x c (fieldAddr i f) ∧
    (∑ f, w f * x c (fieldAddr i f)) ≤ privateBound true c w := by
  have term (f : Field) := extreme_bounds
    (aCode_private t c i f ▸ ((consistent_iff t x).mp hx).1 c (fieldAddr i f)) (w f)
  exact ⟨sum_le_sum (fun f _ ↦ (term f).1), sum_le_sum (fun f _ ↦ (term f).2)⟩

def sharedEnd (upper t : Bool) : ℤ := ∑ c, commonBound upper t c (commonCoeff t c)

def privateEnd (upper t : Bool) : ℤ := ∑ c, privateBound upper c (privateCoeff t c)

theorem common_gain_bounds {t : Bool} {x : Batch} (hx : Consistent t x) :
    sharedEnd false t ≤ commonGain t x ∧ commonGain t x ≤ sharedEnd true t := by
  have block (c : Col) (p : Common) : commonCoeff t c p = commonCoeff t c (representative (blockOf p)) := by
    unfold commonCoeff
    apply sum_congr rfl
    intro r _
    rw [wCommon_block r p]
  have h (c : Col) := common_bounds hx c (commonCoeff t c) (block c)
  exact ⟨sum_le_sum (fun c _ ↦ (h c).1), sum_le_sum (fun c _ ↦ (h c).2)⟩

theorem private_gain_bounds {t : Bool} {x : Batch} (hx : Consistent t x) (i : Tile) :
    privateEnd false t ≤ privateGain t x i ∧ privateGain t x i ≤ privateEnd true t := by
  have h (c : Col) := private_bounds hx i c (privateCoeff t c)
  exact ⟨sum_le_sum (fun c _ ↦ (h c).1), sum_le_sum (fun c _ ↦ (h c).2)⟩

def topDigit : ℕ := 12353460929649064460021830041020

def lastShift : ℕ := 95457234448929085294630646160896

def origin (t : Bool) : ℤ := knownGain t + sharedEnd false t + privateEnd false t

end CalibrationInformation.Normal.Upper

namespace CalibrationInformation.Normal.Upper

abbrev Profile := ℤ × ℤ × ℤ × ℤ × ℤ

def profile (t : Bool) : Profile :=
  (knownGain t, sharedEnd false t, sharedEnd true t, privateEnd false t, privateEnd true t)

end CalibrationInformation.Normal.Upper
