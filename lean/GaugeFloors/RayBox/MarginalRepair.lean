module

public import GaugeFloors.CorrelatedRay
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-! Take mass from either of the two permutation atoms and put it on a copy
with one right-hand bit flipped. At every entry its mass is exactly the absolute
change of the prescribed marginal. -/

@[expose] public section

namespace GaugeFloors.Stochastic.RayBoxRepair

open FixedGridQuantization Matrix
open scoped BigOperators

abbrev Cell := Fin 2 × Fin 2
abbrev Atom := Bool ⊕ Cell

noncomputable def modeMass (b : Bool) : ℝ := if b then 3/4 else 1/4

def modeCode (b : Bool) : Plane ℤ := if b then 1 else permutationSwapCode

/-- Positive marginal changes draw from a mode with a zero in the selected
cell. Negative changes draw from the mode with a one. -/
noncomputable def donor (D : Plane ℝ) (c : Cell) : Bool :=
  if 0 ≤ D c.1 c.2 then decide (c.1 ≠ c.2) else decide (c.1 = c.2)

noncomputable def amount (D : Plane ℝ) (c : Cell) : ℝ := |D c.1 c.2|

noncomputable def mass (D : Plane ℝ) : Atom → ℝ := Sum.elim
  (fun b ↦ modeMass b - ∑ c, if donor D c = b then amount D c else 0) (amount D)

private theorem transferred_expectation (D : Plane ℝ) (f : Atom → ℝ) :
    ∑ a, mass D a * f a = (3/4)*f (.inl true) + (1/4)*f (.inl false) +
      ∑ c, amount D c * (f (.inr c) - f (.inl (donor D c))) := by
  rw [Fintype.sum_sum_type]
  simp only [Fintype.sum_bool, mass, Sum.elim_inl, Sum.elim_inr, modeMass, Bool.false_eq_true,
    ↓reduceIte, sub_mul, Finset.sum_mul]
  have split (c : Cell) :
      (if donor D c = true then amount D c else 0) * f (.inl true) +
      (if donor D c = false then amount D c else 0) * f (.inl false) =
        amount D c * f (.inl (donor D c)) := by
    cases donor D c <;> simp
  have hs := Finset.sum_congr (s₁ := Finset.univ) rfl (fun c _ ↦ split c)
  simp only [mul_sub, Finset.sum_add_distrib, Finset.sum_sub_distrib] at hs ⊢
  linarith only [hs]

/-- A six-atom law, with the two residual permutation modes and one repaired
atom per matrix entry. -/
noncomputable def law (D : Plane ℝ) (hD : ∑ c, amount D c ≤ 1/4) : Law Atom where
  mass := mass D
  nonneg a := by
    rcases a with b | c
    · change 0 ≤ modeMass b - ∑ c, if donor D c = b then amount D c else 0
      have h : (∑ c, if donor D c = b then amount D c else 0) ≤ ∑ c, amount D c :=
        Finset.sum_le_sum fun c _ ↦ by split <;> simp [amount, abs_nonneg]
      cases b <;> simp [modeMass] <;> linarith
    · exact abs_nonneg _
  total := by
    have h := transferred_expectation D (fun _ ↦ 1)
    norm_num at h ⊢
    exact h

theorem law_expect (D : Plane ℝ) (hD : ∑ c, amount D c ≤ 1/4) (f : Atom → ℝ) :
    (law D hD).expect f = (3/4)*f (.inl true) + (1/4)*f (.inl false) +
      ∑ c, amount D c * (f (.inr c) - f (.inl (donor D c))) :=
  transferred_expectation D f

/-- The two coefficient matrices agree on each unrepaired atom. A repaired
atom still draws the left code from its donor permutation. -/
noncomputable def leftCode (D : Plane ℝ) : Atom → Plane ℤ :=
  Sum.elim modeCode (fun c ↦ modeCode (donor D c))

def flip (A : Plane ℤ) (c : Cell) : Plane ℤ :=
  .of fun i j ↦ if c = (i,j) then 1-A i j else A i j

noncomputable def rightCode (D : Plane ℝ) : Atom → Plane ℤ :=
  Sum.elim modeCode (fun c ↦ flip (modeCode (donor D c)) c)

theorem mode_binary (b : Bool) (i j : Fin 2) :
    modeCode b i j = 0 ∨ modeCode b i j = 1 := by
  cases b <;> fin_cases i <;> fin_cases j <;> decide

theorem repaired_binary (D : Plane ℝ) (a : Atom) (i j : Fin 2) :
    rightCode D a i j = 0 ∨ rightCode D a i j = 1 := by
  rcases a with b | c
  · exact mode_binary b i j
  · change (if c = (i,j) then 1-_ else _) = 0 ∨ (if c = (i,j) then 1-_ else _) = 1
    rcases mode_binary (donor D c) i j with h | h <;> rw [h] <;> split <;> decide

private theorem mode_mean (i j : Fin 2) :
    (3/4 : ℝ)*(modeCode true i j : ℝ)+(1/4)*(modeCode false i j : ℝ) = ray (1/4) i j := by
  fin_cases i <;> fin_cases j <;> norm_num [modeCode, permutationSwapCode, ray]

theorem left_marginal (D : Plane ℝ) (hD : ∑ c, amount D c ≤ 1/4) (i j : Fin 2) :
    (law D hD).expect (fun a ↦ (leftCode D a i j : ℝ)) = ray (1/4) i j := by
  rw [law_expect]
  simpa [leftCode] using mode_mean i j

private theorem change_at_cell (D : Plane ℝ) (i j : Fin 2) (c : Cell) :
    amount D c * ((rightCode D (.inr c) i j : ℝ) - (rightCode D (.inl (donor D c)) i j : ℝ)) =
      if c = (i,j) then D i j else 0 := by
  by_cases h : c = (i,j)
  · subst c
    by_cases hd : 0 ≤ D i j
    · simp only [rightCode, Sum.elim_inr, Sum.elim_inl, flip, Matrix.of_apply,
        amount, donor, ite_eq_left hd, abs_of_nonneg hd]
      fin_cases i <;> fin_cases j <;> norm_num [modeCode, permutationSwapCode]
    · simp only [rightCode, Sum.elim_inr, Sum.elim_inl, flip, Matrix.of_apply,
        amount, donor, ite_eq_right hd, abs_of_neg (lt_of_not_ge hd)]
      fin_cases i <;> fin_cases j <;> norm_num [modeCode, permutationSwapCode]
  · simp [rightCode, flip, h]

theorem right_marginal (D : Plane ℝ) (hD : ∑ c, amount D c ≤ 1/4) (i j : Fin 2) :
    (law D hD).expect (fun a ↦ (rightCode D a i j : ℝ)) = ray (1/4) i j + D i j := by
  rw [law_expect]
  simp_rw [change_at_cell]
  simpa [rightCode] using congrArg (· + D i j) (mode_mean i j)

end GaugeFloors.Stochastic.RayBoxRepair
