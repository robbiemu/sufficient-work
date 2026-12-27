module

public import ProbeLimits.Rank.Bound.Odds.Values
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Outward rounding for natural numerators. Denominators are required to be
positive only on the comparison fractions. A conditional event can have zero mass. -/

@[expose] public section

namespace ProbeLimits.Rank.Bound.Odds

theorem cross_trans {x y a b c d : ℕ} (hb : 0 < b) (hx : x*b ≤ a*y) (ha : a*d ≤ c*b) :
    x*d ≤ c*y := by
  apply Nat.le_of_mul_le_mul_left (c := b) _ hb
  calc
    b*(x*d) = (x*b)*d := by ring
    _ ≤ (a*y)*d := Nat.mul_le_mul_right d hx
    _ = (a*d)*y := by ring
    _ ≤ (c*b)*y := Nat.mul_le_mul_right y ha
    _ = b*(c*y) := by ring

theorem ceiling_mul (n : ℕ) {d : ℕ} (hd : 0 < d) : n ≤ ceiling n d * d := by
  have hsum := Nat.div_add_mod (n+d-1) d
  have hmod := Nat.mod_lt (n+d-1) hd
  rw [mul_comm d] at hsum
  unfold ceiling
  omega

private theorem positive_unit : 0 < (unit : ℚ) := by
  exact_mod_cast (show 0 < unit by decide)

theorem round_upper {x y a b : ℕ} (hb : 0 < b) (h : x*b ≤ a*y) :
    (x : ℚ) ≤ rate (ceiling (unit*a) b) * y := by
  have hi : unit*x ≤ ceiling (unit*a) b * y := by
    apply Nat.le_of_mul_le_mul_left (c := b) _ hb
    calc
      b*(unit*x) = unit*(x*b) := by ring
      _ ≤ unit*(a*y) := Nat.mul_le_mul_left unit h
      _ = (unit*a)*y := by ring
      _ ≤ (ceiling (unit*a) b * b)*y := Nat.mul_le_mul_right y (ceiling_mul _ hb)
      _ = b*(ceiling (unit*a) b * y) := by ring
  rw [rate,div_mul_eq_mul_div,le_div_iff₀ positive_unit,mul_comm (x : ℚ)]
  exact_mod_cast hi

theorem round_lower {x y a b : ℕ} (hb : 0 < b) (h : a*y ≤ x*b) :
    rate (unit*a/b) * y ≤ (x : ℚ) := by
  have hi : (unit*a/b)*y ≤ unit*x := by
    apply Nat.le_of_mul_le_mul_left (c := b) _ hb
    calc
      b*((unit*a/b)*y) = (unit*a/b*b)*y := by ring
      _ ≤ (unit*a)*y := Nat.mul_le_mul_right y (Nat.div_mul_le_self _ _)
      _ = unit*(a*y) := by ring
      _ ≤ unit*(x*b) := Nat.mul_le_mul_left unit h
      _ = b*(unit*x) := by ring
  rw [rate,div_mul_eq_mul_div,div_le_iff₀ positive_unit,mul_comm (x : ℚ)]
  exact_mod_cast hi

theorem round_product (a b : ℕ) : rate a * rate b ≤ rate (ceiling (a*b) unit) := by
  have hi : (a : ℚ)*b ≤ (ceiling (a*b) unit : ℚ)*unit := by
    exact_mod_cast (ceiling_mul (a*b) (by decide : 0 < unit))
  unfold rate
  rw [div_mul_div_comm,div_le_div_iff₀ (mul_pos positive_unit positive_unit) positive_unit]
  simpa only [mul_assoc] using mul_le_mul_of_nonneg_right hi positive_unit.le

theorem rate_order {a b : ℕ} (h : a ≤ b) : rate a ≤ rate b :=
  div_le_div_of_nonneg_right (by exact_mod_cast h) positive_unit.le

end ProbeLimits.Rank.Bound.Odds
