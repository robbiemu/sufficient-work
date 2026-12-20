module

public import WalshSigns.Scan.Parameters.Bounds
public import WalshSigns.Scan.Outer.Search
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/-! # Computing the walk constants without a ceiling primitive

The first search uses the input dimensions themselves for fuel. Only after
that search has finished do we know the scale used in the second search.
The search terminates once its stride exceeds the target in either case.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Parameters

def ceilL (m d : ℕ) : Outer.Search.Result ℕ :=
  Outer.Search.ceil (128 * m * d) (Real.log (64 * (2 * (m : ℝ) * d)))

def ceilC (l : ℕ) (a : ℝ) : Outer.Search.Result ℕ :=
  Outer.Search.ceil (82 * l) (a * Real.exp 4)

/-- The additional 32 operations cover scalar products and powers, the
two logarithms, square root and exponential, and writing the parameters. -/
def compute (m d : ℕ) : Outer.Search.Result Outer.Params :=
  let l := ceilL m d
  let a := lam m d
  let c := ceilC l.value a
  let cap := 160000 * l.value ^ 5
  let b := 2 * c.value * cap
  let k := 1000000 * l.value * b ^ 3
  ⟨⟨l.value, c.value, k, a, cap⟩, l.work + c.work + 32⟩

variable {m d : ℕ} (hm : 0 < m) (hd : 0 < d)

include hm hd

theorem ceilL_spec :
    (ceilL m d).value = L m d ∧ (ceilL m d).work ≤ 32 * (L m d + 1) := by
  have hlo : 0 ≤ Real.log (64 * (2 * (m : ℝ) * d)) := by linarith only [log_size hm hd]
  have hu : Real.log (64 * (2 * (m : ℝ) * d)) ≤ ((128 * m * d : ℕ) : ℝ) := by
    push_cast
    linarith only [Real.log_le_sub_one_of_pos
      (by positivity : 0 < 64 * (2 * (m : ℝ) * d))]
  have hL : Real.log (64 * (2 * (m : ℝ) * d)) ≤ (L m d : ℝ) := Nat.le_ceil _
  exact ⟨(Outer.Search.ceil_spec hlo (Outer.Search.fuel hu)).1,
    Outer.Search.ceil_work _ (Outer.Search.fuel hL)⟩

theorem ceilC_spec : (ceilC (L m d) (lam m d)).value = C m d ∧
    (ceilC (L m d) (lam m d)).work ≤ 32 * (82 * L m d + 1) := by
  have he : lam m d * Real.exp 4 ≤ ((82 * L m d : ℕ) : ℝ) :=
    Nat.ceil_le.mp (C_le hm hd)
  exact Outer.Search.ceil_spec (mul_pos (lam_pos hm hd) (Real.exp_pos _)).le
    (Outer.Search.fuel he)

theorem compute_eq : (compute m d).value = params m d := by
  simp only [compute, (ceilL_spec hm hd).1, (ceilC_spec hm hd).1, params, K, Bn, Dn]

theorem compute_work_le : (compute m d).work ≤ 3000 * L m d := by
  simp only [compute, (ceilL_spec hm hd).1]
  have hl := (ceilL_spec hm hd).2
  have hc := (ceilC_spec hm hd).2
  have hs := L_ge hm hd
  omega

end WalshSigns.Scan.Parameters
