module

public import ProbeLimits.Rank.Bound.Contract
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Sufficient inequalities for upper tables. These describe supersolutions, so a sound
calculation never has to rely on a particular order of taking maxima. -/

@[expose] public section

namespace ProbeLimits.Rank.Bound

open Finset

abbrev Three := ℕ → ℕ → ℕ → ℕ
abbrev Four := ℕ → ℕ → ℕ → ℕ → ℕ

/-- The local graph recursion in Appendix A. The arguments of F are s,m,D. -/
structure LocalCheck (light : ℕ → ℕ) (avoid : ℕ → ℕ → ℕ) (F : Three) : Prop where
  initial : ∀ s m D, s ≤ 7 → m ≤ 505 → D ≤ 63 → s = 0 ∨ m = 0 → 1 ≤ rate (F s m D)
  mono : ∀ s m d D, s ≤ 7 → m ≤ 505 → d ≤ D → D ≤ 63 → rate (F s m d) ≤ rate (F s m D)
  step : ∀ s m d, 1 ≤ s → s ≤ 7 → m ≤ 505 → 1 ≤ d → d ≤ m → d ≤ 63 → 2*m ≤ 64*d →
    let J := rate (avoid s d) * rate (F (s-1) (m-d^2) d)
    let L := rate (F s (m-d) d)
    J ≤ rate (F s m d) ∧
    (1 - rate (light s)) * L + rate (light s) * J ≤ rate (F s m d)

/-- The positional recursion. M bounds the probability of omitting i,j marked rows
when m inversions remain. R accounts for that probability and for any further
deletions, at degree cap D. -/
structure GlobalCheck (hit M F : Three) (R : Four) : Prop where
  symm : ∀ i j m D, R i j m D = R j i m D
  initial : ∀ i j D, i+j ≤ 16 → D ≤ 63 → (i+j)*D ≤ 505 → rate (M i j 0) ≤ rate (R i j 0 D)
  mono : ∀ i j m d D, i+j ≤ 16 → m+(i+j)*D ≤ 505 → d ≤ D → D ≤ 63 →
    2*m ≤ (64-i-j)*d →
    rate (R i j m d) ≤ rate (R i j m D)
  step : ∀ i j m d, i+j ≤ 16 → m+(i+j)*d ≤ 505 → 1 ≤ d → d ≤ m → d + i + j ≤ 63 →
    2*m ≤ (64-i-j)*d →
    rate (M i j m) * rate (F 7 m d) ≤ rate (R i j m d) ∨
      (i+j ≤ 15 ∧ rate (R (i+1) j (m-d) d) +
        rate (M i j m) * rate (hit i j d) ≤ rate (R i j m d))
  root : rate (R 0 0 505 63) ≤ 496927925 / 10000000000

end ProbeLimits.Rank.Bound
