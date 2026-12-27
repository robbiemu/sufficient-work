module

public import Mathlib.Data.Int.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Extremize one quadratic on a rectangle. On each edge the quadratic is
a public constant plus a square. At fixed common-plus-private product it
is affine in the private part, so the two ends of that line suffice. -/

@[expose] public section

namespace CalibrationInformation.Normal.Upper

abbrev Interval := ℤ × ℤ

def Inside (z : ℤ) (b : Interval) : Prop := b.1 ≤ z ∧ z ≤ b.2

def hull (a b : Interval) : Interval := (min a.1 b.1, max a.2 b.2)

private theorem in_left {z : ℤ} {a : Interval} (h : Inside z a) (b : Interval) :
    Inside z (hull a b) := ⟨(min_le_left ..).trans h.1, h.2.trans (le_max_left ..)⟩

private theorem in_right {z : ℤ} (a : Interval) {b : Interval} (h : Inside z b) :
    Inside z (hull a b) := ⟨(min_le_right ..).trans h.1, h.2.trans (le_max_right ..)⟩

def squareRange (lo hi shift : ℤ) : Interval :=
  (shift + (max 0 (max lo (-hi)))^2, shift + max (lo^2) (hi^2))

private theorem square_range {lo z hi : ℤ} (low : lo ≤ z) (high : z ≤ hi) (s : ℤ) :
    Inside (s+z^2) (squareRange lo hi s) := by
  constructor
  · change s + (max 0 (max lo (-hi)))^2 ≤ s+z^2
    simp only [max_def]
    split_ifs <;> nlinarith [sq_nonneg z]
  · change s+z^2 ≤ s+max (lo^2) (hi^2)
    by_cases neg : z ≤ 0
    · have hz : z^2 ≤ lo^2 := by nlinarith [mul_nonneg (sub_nonneg.mpr low) (by omega : 0 ≤ -lo-z)]
      exact add_le_add_right (hz.trans (le_max_left ..)) _
    · have hz : z^2 ≤ hi^2 := by nlinarith [mul_nonneg (sub_nonneg.mpr high) (by omega : 0 ≤ hi+z)]
      exact add_le_add_right (hz.trans (le_max_right ..)) _

structure Rectangle where
  cl : ℤ
  ch : ℤ
  pl : ℤ
  ph : ℤ
  seven : ℤ
  eight : ℤ
  deriving DecidableEq, Repr

def Rectangle.delta (b : Rectangle) : ℤ := b.seven - b.eight

def Rectangle.known (b : Rectangle) : ℤ := b.eight^2 - b.seven^2

/-- The row contribution to 32² times the baseline plus the two linear
corrections. The first coefficient multiplies total gain, and the second
correction distinguishes the private contribution. -/
def rowForm (b : Rectangle) (i j c p : ℤ) : ℤ :=
  1024*(c+p-b.seven)^2 + 32*(i*(2*b.delta*(c+p)+b.known) + (j-i)*(2*b.delta*p))

def fixedPrivate (b : Rectangle) (i j p : ℤ) : Interval :=
  squareRange (32*(b.cl+p-b.seven)+i*b.delta) (32*(b.ch+p-b.seven)+i*b.delta)
    (i*(32-i)*b.delta^2 + 64*(j-i)*b.delta*p)

def fixedCommon (b : Rectangle) (i j c : ℤ) : Interval :=
  squareRange (32*(c+b.pl-b.seven)+j*b.delta) (32*(c+b.ph-b.seven)+j*b.delta)
    (j*(32-j)*b.delta^2 + 32*(i-j)*(2*b.delta*c+b.known))

def rowRange (b : Rectangle) (i j : ℤ) : Interval :=
  hull (hull (fixedPrivate b i j b.pl) (fixedPrivate b i j b.ph))
    (hull (fixedCommon b i j b.cl) (fixedCommon b i j b.ch))

private theorem fixed_private (b : Rectangle) (i j p c : ℤ) (hc : b.cl ≤ c ∧ c ≤ b.ch) :
    Inside (rowForm b i j c p) (fixedPrivate b i j p) := by
  have eqn : rowForm b i j c p =
      (i*(32-i)*b.delta^2 + 64*(j-i)*b.delta*p) + (32*(c+p-b.seven)+i*b.delta)^2 := by
    unfold rowForm Rectangle.known Rectangle.delta
    ring
  rw [eqn]
  exact square_range (by omega) (by omega) _

private theorem fixed_common (b : Rectangle) (i j p c : ℤ) (hp : b.pl ≤ p ∧ p ≤ b.ph) :
    Inside (rowForm b i j c p) (fixedCommon b i j c) := by
  have eqn : rowForm b i j c p =
      (j*(32-j)*b.delta^2 + 32*(i-j)*(2*b.delta*c+b.known)) + (32*(c+p-b.seven)+j*b.delta)^2 := by
    unfold rowForm Rectangle.known Rectangle.delta
    ring
  rw [eqn]
  exact square_range (by omega) (by omega) _

private theorem edge (b : Rectangle) (i j c p : ℤ) (hc : b.cl ≤ c ∧ c ≤ b.ch)
    (hp : b.pl ≤ p ∧ p ≤ b.ph) (h : p = b.pl ∨ p = b.ph ∨ c = b.cl ∨ c = b.ch) :
    Inside (rowForm b i j c p) (rowRange b i j) := by
  rcases h with rfl | rfl | rfl | rfl
  · exact in_left (in_left (fixed_private _ _ _ _ _ hc) _) _
  · exact in_left (in_right _ (fixed_private _ _ _ _ _ hc)) _
  · exact in_right _ (in_left (fixed_common _ _ _ _ _ hp) _)
  · exact in_right _ (in_right _ (fixed_common _ _ _ _ _ hp))

theorem rectangle_bound (b : Rectangle) (i j c p : ℤ) (hc : b.cl ≤ c ∧ c ≤ b.ch)
    (hp : b.pl ≤ p ∧ p ≤ b.ph) : Inside (rowForm b i j c p) (rowRange b i j) := by
  let lo := max b.pl (c+p-b.ch)
  let hi := min b.ph (c+p-b.cl)
  have bounds : lo ≤ p ∧ p ≤ hi := by dsimp [lo,hi]; omega
  have h₀ : Inside (rowForm b i j (c+p-lo) lo) (rowRange b i j) := by
    apply edge <;> dsimp [lo] <;> omega
  have h₁ : Inside (rowForm b i j (c+p-hi) hi) (rowRange b i j) := by
    apply edge <;> dsimp [hi] <;> omega
  let slope := 64*(j-i)*b.delta
  have along (k : ℤ) :
      rowForm b i j (c+p-k) k = rowForm b i j c p + slope*(k-p) := by
    unfold rowForm
    dsimp [slope]
    ring
  rw [along] at h₀ h₁
  unfold Inside at *
  by_cases h : 0 ≤ slope
  · have a := mul_nonpos_of_nonneg_of_nonpos h (sub_nonpos.mpr bounds.1)
    have d := mul_nonneg h (sub_nonneg.mpr bounds.2)
    omega
  · have hs : slope ≤ 0 := by omega
    have a := mul_nonneg_of_nonpos_of_nonpos hs (sub_nonpos.mpr bounds.1)
    have d := mul_nonpos_of_nonpos_of_nonneg hs (sub_nonneg.mpr bounds.2)
    omega

end CalibrationInformation.Normal.Upper
