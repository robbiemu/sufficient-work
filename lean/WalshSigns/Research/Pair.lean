module

public import WalshSigns.Research.Cap
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! A single pair of sibling block sums. Excess bounds the argument of the polynomial
before it is used on the next level. -/

@[expose] public section
noncomputable section

namespace WalshSigns.CappedEnergy

def IsSign (s : ℝ) : Prop := s = 1 ∨ s = -1

theorem IsSign.neg {s : ℝ} (hs : IsSign s) : IsSign (-s) := by
  rcases hs with rfl | rfl <;> simp [IsSign]

theorem IsSign.mul {s t : ℝ} (hs : IsSign s) (ht : IsSign t) : IsSign (s * t) := by
  rcases hs with rfl | rfl <;> rcases ht with rfl | rfl <;> simp [IsSign]

theorem IsSign.abs_mul {s : ℝ} (hs : IsSign s) (x : ℝ) : |s * x| = |x| := by
  rcases hs with rfl | rfl <;> simp

theorem IsSign.pair_square {s : ℝ} (hs : IsSign s) (x y : ℝ) :
    (x + s * y) ^ 2 + (x + -s * y) ^ 2 = 2 * (x ^ 2 + y ^ 2) := by
  rcases hs with rfl | rfl <;> ring

def excess (x : ℝ) : ℝ := max 0 (|x| - 1)

theorem excess_nonneg (x : ℝ) : 0 ≤ excess x := le_max_left _ _

theorem abs_le_excess (x : ℝ) : |x| ≤ 1 + excess x := by
  linarith only [show |x| - 1 ≤ excess x from le_max_right _ _]

namespace Cap

variable (p : Cap)

def coeff (x y : ℝ) : ℝ := (p.f (x + y) - p.f (x - y)) / 2

theorem coeff_abs (x y : ℝ) (hp : (x + y) ^ 2 ≤ p.limit) (hm : (x - y) ^ 2 ≤ p.limit) :
    |p.coeff x y| ≤ p.f x + p.f y ∧ |p.coeff x y| ≤ p.η / 2 := by
  obtain ⟨h₁, h₂, _⟩ := p.bounds (sq_nonneg _) hp
  obtain ⟨h₃, h₄, _⟩ := p.bounds (sq_nonneg _) hm
  have h := p.pair_mean x y hp hm
  unfold coeff f at *
  constructor <;> apply abs_le.mpr <;> constructor <;> linarith

theorem coeff_sq (x y : ℝ) (hp : (x + y) ^ 2 ≤ p.limit) (hm : (x - y) ^ 2 ≤ p.limit) :
    p.coeff x y ^ 2 ≤ p.η / 2 * (p.f x + p.f y) := by
  have h := p.coeff_abs x y hp hm
  rw [← sq_abs, sq]
  exact mul_le_mul h.2 h.1 (abs_nonneg _) (half_pos p.pos).le

theorem signed_charge (x y : ℝ) {t : ℝ} (ht : IsSign t) (hp : (x + y) ^ 2 ≤ p.limit)
    (hm : (x - y) ^ 2 ≤ p.limit) :
    p.f (x + t * y) ≤ p.f x + p.f y + p.coeff x y * t := by
  have h := p.pair_mean x y hp hm
  unfold coeff
  rcases ht with rfl | rfl
  · rw [one_mul]; linarith
  · rw [neg_one_mul, ← sub_eq_add_neg]; linarith

private theorem large {x : ℝ} (hη : p.η ≤ 1 / 4) (hx : 1 / 2 < |x|)
    (hx' : x ^ 2 ≤ p.limit) : p.η / 2 ≤ p.f x := by
  apply p.half_le _ hx'
  nlinarith [sq_abs x]

/-- No range assumption on the proposed parent is needed here. -/
theorem excess_merge (hη : p.η ≤ 1 / 4) {x y t : ℝ} (ht : IsSign t)
    (hx : x ^ 2 ≤ p.limit) (hy : y ^ 2 ≤ p.limit) :
    excess (x + t * y) ≤ excess x + excess y + (2 / p.η) * (p.f x + p.f y) := by
  have hx₀ : 0 ≤ p.f x := (p.bounds (sq_nonneg _) hx).1
  have hy₀ : 0 ≤ p.f y := (p.bounds (sq_nonneg _) hy).1
  have hfactor := div_pos (by norm_num : (0 : ℝ) < 2) p.pos
  have hn := add_nonneg (add_nonneg (excess_nonneg x) (excess_nonneg y))
    (mul_nonneg hfactor.le (add_nonneg hx₀ hy₀))
  have habs : |x + t * y| ≤ |x| + |y| := by
    simpa only [ht.abs_mul] using abs_add_le x (t * y)
  refine max_le hn ?_
  by_cases h : |x| ≤ 1 / 2 ∧ |y| ≤ 1 / 2
  · linarith [h.1, h.2]
  have hcharge : p.η / 2 ≤ p.f x + p.f y := by
    by_cases h' : |x| ≤ 1 / 2
    · have hy' : 1 / 2 < |y| := lt_of_not_ge fun e => h ⟨h', e⟩
      linarith [p.large hη hy' hy]
    · linarith [p.large hη (lt_of_not_ge h') hx]
  have h₁ : 1 ≤ 2 / p.η * (p.f x + p.f y) := by
    rw [div_mul_eq_mul_div, one_le_div p.pos]
    linarith
  linarith only [habs, abs_le_excess x, abs_le_excess y, h₁]

end Cap
end WalshSigns.CappedEnergy
