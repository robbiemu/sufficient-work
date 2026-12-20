module

public import WalshSigns.Scan.Accounting.Total
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! # A uniform power of the logarithm

A polynomial bound on the operation schedule supplies a single coefficient
and exponent for all dimensions, entries and representations, even at the
smallest dimensions. No limiting convention for two variables is needed.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Accounting

def PolynomialBound (f : ℕ → ℕ) : Prop := ∃ c k : ℕ, ∀ l : ℕ, 1 ≤ l → f l ≤ c * l^k

namespace PolynomialBound

theorem constant (a : ℕ) : PolynomialBound (fun _ => a) :=
  ⟨a, 0, fun _ _ => by simp⟩

theorem variable_bound : PolynomialBound (fun l => l) :=
  ⟨1, 1, fun _ _ => by simp⟩

variable {f g : ℕ → ℕ}

theorem add (hf : PolynomialBound f) (hg : PolynomialBound g) :
    PolynomialBound (fun l => f l + g l) := by
  obtain ⟨a,i,hi⟩ := hf
  obtain ⟨b,j,hj⟩ := hg
  refine ⟨a+b, max i j, fun l hl => ?_⟩
  rw [add_mul]
  exact Nat.add_le_add
    ((hi l hl).trans (Nat.mul_le_mul_left _ (Nat.pow_le_pow_right hl (le_max_left ..))))
    ((hj l hl).trans (Nat.mul_le_mul_left _ (Nat.pow_le_pow_right hl (le_max_right ..))))

theorem mul (hf : PolynomialBound f) (hg : PolynomialBound g) :
    PolynomialBound (fun l => f l * g l) := by
  obtain ⟨a,i,hi⟩ := hf
  obtain ⟨b,j,hj⟩ := hg
  refine ⟨a*b, i+j, fun l hl => (Nat.mul_le_mul (hi l hl) (hj l hl)).trans_eq ?_⟩
  rw [pow_add]
  ring

theorem pow (hf : PolynomialBound f) (n : ℕ) :
    PolynomialBound (fun l => f l ^ n) := by
  obtain ⟨a,i,hi⟩ := hf
  refine ⟨a^n, i*n, fun l hl => (Nat.pow_le_pow_left (hi l hl) n).trans_eq ?_⟩
  rw [mul_pow, pow_mul]

end PolynomialBound

open PolynomialBound

/-- Reuse polynomial bounds for repeated factors of the schedule. -/
private theorem bins_bound : PolynomialBound bins :=
  (constant 40000).mul (variable_bound.pow 5)

private theorem bits_bound : PolynomialBound bits :=
  (constant 2).mul (((constant 256).mul variable_bound).add (constant 4))

private theorem degree_bound : PolynomialBound degree :=
  ((constant 4).mul (((constant 160000).mul (variable_bound.pow 5)).pow 2)).mul
    ((constant 10000).mul (variable_bound.pow 4))

private theorem initial_bound : PolynomialBound initial := by
  have t := ((constant 2).mul variable_bound).add (constant 1)
  have b := ((constant 2).mul bins_bound).add (constant 1)
  have hf : PolynomialBound field :=
    ((constant 52).mul (b.pow 2)).add ((constant 8).mul b)
  have u := bits_bound.add (constant 1)
  have hp : PolynomialBound prefixWork :=
    ((constant 40).mul u).add ((constant 12).mul (u.mul bits_bound))
  have basic := ((constant 128).add (constant 64)).add ((constant 3000).mul variable_bound)
  have tables := (constant 3).mul ((constant 256).mul (t.pow 2))
  exact ((((basic.add tables).add ((constant 8).mul t)).add hf).add (constant 256)).add hp

private theorem query_bound {k : ℕ → ℕ} (hk : PolynomialBound k) :
    PolynomialBound (fun l => query l (k l)) :=
  (((constant 500000).mul ((bits_bound.add (constant 1)).pow 2)).mul
    ((hk.add (constant 1)).pow 3)).mul (constant 512)

private theorem call_bound : PolynomialBound perCall := by
  have n := (constant 2).mul variable_bound
  have rounds := (constant 12).mul variable_bound
  have u := bins_bound.add (constant 1)
  have hh : PolynomialBound hashWork :=
    n.mul ((u.mul (constant 3)).mul
      (((constant 8).add (n.mul ((constant 16).mul u))).add (constant 16)))
  have level := (constant 2).mul ((rounds.mul (bins_bound.pow 3)).add (constant 1))
  have rough := (constant 64).mul ((constant 1).add (((rounds.mul
    (bins_bound.pow 2)).mul u).mul ((constant 2).add ((constant 5).mul bins_bound))))
  have block := (n.mul (rough.add ((level.add (constant 1)).mul (constant 64)))).add
    ((constant 3).mul (constant 64))
  have passes : PolynomialBound localPasses :=
    ((constant 192).add hh).add ((constant 5).mul block)
  have hc : PolynomialBound count := (n.mul level).add (constant 2)
  exact passes.add (hc.mul (query_bound ((constant 2).mul degree_bound)))

theorem overhead_bound : PolynomialBound overhead := by
  have t : PolynomialBound steps := (constant (2^199)).mul (variable_bound.pow 39)
  have search := (constant 32).mul (((constant 256).mul variable_bound).add (constant 1))
  have w : PolynomialBound walk :=
    (t.mul ((constant 300).add ((constant 4).mul search))).add (t.mul call_bound)
  have v : PolynomialBound verification :=
    ((constant 4096).mul ((variable_bound.add (constant 1)).pow 2)).add
      (query_bound (constant 1))
  exact (initial_bound.add w).add v

end WalshSigns.Scan.Accounting
