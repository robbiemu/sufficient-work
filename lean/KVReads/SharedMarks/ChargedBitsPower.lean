module

public import KVReads.SharedMarks.ChargedBitsInverse
public import Mathlib.Data.Rat.Floor

/-! # Directed survival powers with bounded dyadic endpoints

A grid point is stored as a rational for evaluation. Each result is rounded
to the specified binary grid. The multiplication counter counts distinct
calls, so each square reuses its computed operand.
-/

@[expose] public section

namespace KVReads.SharedMarks.ChargedBits

def scale (b : ℕ) : ℚ := 2 ^ b

def ulp (b : ℕ) : ℚ := 1 / scale b

theorem scale_pos (b : ℕ) : 0 < scale b := by unfold scale; positivity

theorem ulp_pos (b : ℕ) : 0 < ulp b := one_div_pos.mpr (scale_pos b)

structure Box where
  lo : ℚ
  hi : ℚ
  deriving Repr, DecidableEq

def Box.width (a : Box) : ℚ := a.hi - a.lo

def Box.Covers (a : Box) (x : ℚ) : Prop := 0 ≤ a.lo ∧ a.lo ≤ x ∧ x ≤ a.hi ∧ a.hi ≤ 1

def floorGrid (b : ℕ) (x : ℚ) : ℚ := ⌊x * scale b⌋ / scale b

def ceilGrid (b : ℕ) (x : ℚ) : ℚ := ⌈x * scale b⌉ / scale b

private theorem floorGrid_le (b : ℕ) (x : ℚ) : floorGrid b x ≤ x :=
  (div_le_iff₀ (scale_pos _)).mpr (Int.floor_le _)

private theorem le_ceilGrid (b : ℕ) (x : ℚ) : x ≤ ceilGrid b x :=
  (le_div_iff₀ (scale_pos _)).mpr (Int.le_ceil _)

private theorem floorGrid_error (b : ℕ) (x : ℚ) : x - floorGrid b x ≤ ulp b := by
  rw [sub_le_iff_le_add, floorGrid, ulp, ← add_div, le_div_iff₀ (scale_pos b), add_comm]
  exact (Int.lt_floor_add_one _).le

private theorem ceilGrid_error (b : ℕ) (x : ℚ) : ceilGrid b x - x ≤ ulp b := by
  rw [sub_le_iff_le_add, ceilGrid, ulp, div_le_iff₀ (scale_pos b), add_mul,
    one_div_mul_cancel (scale_pos b).ne', add_comm]
  exact (Int.ceil_lt_add_one _).le

/-- Clip outward rounding to the unit interval. -/
def roundBox (b : ℕ) (x y : ℚ) : Box :=
  ⟨max 0 (floorGrid b x), min 1 (ceilGrid b y)⟩

private theorem round_covers {x y z : ℚ} (b : ℕ)
    (hx : 0 ≤ x) (hxy : x ≤ z) (hyz : z ≤ y) (hy : y ≤ 1) :
    (roundBox b x y).Covers z :=
  ⟨le_max_left _ _, max_le (hx.trans hxy) ((floorGrid_le _ _).trans hxy),
    le_min (hyz.trans hy) (hyz.trans (le_ceilGrid _ _)), min_le_left _ _⟩

private theorem round_width (b : ℕ) (x y : ℚ) :
    (roundBox b x y).width ≤ y - x + 2 * ulp b := by
  have hlo := le_max_right 0 (floorGrid b x)
  have hhi := min_le_right 1 (ceilGrid b y)
  change min _ _ - max _ _ ≤ _
  linarith [floorGrid_error b x, ceilGrid_error b y]

/-- A single input rational has enclosure width at most one grid unit. -/
theorem point_width (b : ℕ) (q : ℚ) : (roundBox b q q).width ≤ ulp b := by
  have h : (⌈q * scale b⌉ : ℚ) ≤ (⌊q * scale b⌋ : ℚ) + 1 := by
    exact_mod_cast Int.ceil_le_floor_add_one (q * scale b)
  have hd : ceilGrid b q - floorGrid b q ≤ ulp b := by
    rw [ceilGrid, floorGrid, ulp, ← sub_div, div_le_div_iff_of_pos_right (scale_pos b)]
    linarith
  exact (sub_le_sub (min_le_right 1 _) (le_max_right 0 _)).trans hd

def boxMul (b : ℕ) (a c : Box) : Box := roundBox b (a.lo*c.lo) (a.hi*c.hi)

theorem mul_covers {a c : Box} {x y : ℚ} (b : ℕ)
    (ha : a.Covers x) (hc : c.Covers y) : (boxMul b a c).Covers (x*y) := by
  obtain ⟨a₀, a₁, a₂, a₃⟩ := ha
  obtain ⟨c₀, c₁, c₂, c₃⟩ := hc
  refine round_covers b (mul_nonneg a₀ c₀) (mul_le_mul a₁ c₁ c₀ (a₀.trans a₁))
    (mul_le_mul a₂ c₂ (c₀.trans c₁) ((a₀.trans a₁).trans a₂)) ?_
  simpa using mul_le_mul a₃ c₃ ((c₀.trans c₁).trans c₂) zero_le_one

private theorem mul_width {a c : Box} {x y : ℚ} (b : ℕ)
    (ha : a.Covers x) (hc : c.Covers y) :
    (boxMul b a c).width ≤ a.width + c.width + 2 * ulp b := by
  obtain ⟨a₀, a₁, a₂, a₃⟩ := ha
  obtain ⟨c₀, c₁, c₂, c₃⟩ := hc
  apply (round_width b _ _).trans
  dsimp [Box.width]
  nlinarith [mul_nonneg (sub_nonneg.mpr (a₁.trans a₂)) (sub_nonneg.mpr c₃),
    mul_nonneg (sub_nonneg.mpr (c₁.trans c₂)) (sub_nonneg.mpr (a₁.trans (a₂.trans a₃)))]

/-- Repeated squaring with a binary depth bound. A zero exponent is exact
and a unit exponent directly returns the starting enclosure. -/
def powerBox (b : ℕ) (point : Box) : ℕ → ℕ → Box × ℕ
  | 0, _ => (⟨1, 1⟩, 0)
  | d + 1, r =>
    if r = 0 then (⟨1, 1⟩, 0) else if r = 1 then (point, 0) else
    let (half, count) := powerBox b point d (r / 2)
    let square := boxMul b half half
    if r % 2 = 0 then (square, count + 1) else (boxMul b square point, count + 2)

theorem powerBox_count (b : ℕ) (point : Box) (d r : ℕ) :
    (powerBox b point d r).2 ≤ 2 * d := by
  induction d generalizing r with
  | zero => simp [powerBox]
  | succ d ih =>
    have h := ih (r/2)
    by_cases hz : r = 0 <;> by_cases ho : r = 1 <;> by_cases he : r % 2 = 0 <;>
      simp [powerBox, hz, ho, he] <;> omega

/-- Containment and the linear width bound are proved for the same
repeated-squaring computation that the comparison calls. -/
theorem powerBox_spec {b : ℕ} {point : Box} {q : ℚ} (hq : point.Covers q)
    (hwidth : point.width ≤ ulp b) (d r : ℕ) (hr : r < 2 ^ d) :
    ((powerBox b point d r).1).Covers (q^r) ∧
      (powerBox b point d r).1.width ≤ (if r = 0 then 0 else 3 * (r : ℚ) - 2) * ulp b := by
  induction d generalizing r with
  | zero =>
    have : r = 0 := by simpa using hr
    subst r
    simp [powerBox, Box.Covers, Box.width]
  | succ d ih =>
    by_cases hz : r = 0
    · subst r; simp [powerBox, Box.Covers, Box.width]
    by_cases ho : r = 1
    · subst r; norm_num [powerBox]; exact ⟨hq, hwidth⟩
    let k := r / 2
    have hk : k < 2^d := by dsimp [k]; rw [pow_succ] at hr; omega
    have hkpos : k ≠ 0 := by dsimp [k]; omega
    obtain ⟨hc, hw⟩ := ih k hk
    simp only [hkpos, ↓reduceIte] at hw
    have hc₂ := mul_covers b hc hc
    have hw₂ := mul_width b hc hc
    have hc₃ := mul_covers b hc₂ hq
    have hw₃ := mul_width b hc₂ hq
    by_cases he : r % 2 = 0
    · have hr' : r = k + k := by dsimp [k]; omega
      have hcast : (r : ℚ) = (k : ℚ) + k := by exact_mod_cast hr'
      simp only [powerBox, hz, ho, he, ↓reduceIte]
      constructor
      · rw [show q ^ r = q ^ k * q ^ k by rw [← pow_add, ← hr']]
        exact hc₂
      · rw [hcast]
        linarith only [hw, hw₂]
    · have hr' : r = (k + k) + 1 := by dsimp [k]; omega
      have hcast : (r : ℚ) = (k : ℚ) + k + 1 := by exact_mod_cast hr'
      simp only [powerBox, hz, ho, he, ↓reduceIte]
      constructor
      · rw [show q ^ r = q ^ k * q ^ k * q by rw [← pow_add, ← pow_succ, ← hr']]
        exact hc₃
      · rw [hcast]
        linarith only [hw, hw₂, hw₃, hwidth]

def survivalBox (b : ℕ) (q : ℚ) (r : ℕ) : Box :=
  (powerBox b (roundBox b q q) (addressBits r) r).1

theorem survivalBox_spec {q : ℚ} (h₀ : 0 ≤ q) (h₁ : q ≤ 1) (b r : ℕ) :
    (survivalBox b q r).Covers (q ^ r) ∧
      (survivalBox b q r).width ≤ (if r = 0 then 0 else 3 * (r : ℚ) - 2) * ulp b :=
  powerBox_spec (round_covers b h₀ le_rfl le_rfl h₁) (point_width b q)
    (addressBits r) r (lt_addressWidth r)

end KVReads.SharedMarks.ChargedBits
