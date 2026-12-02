module

public import FixedGridQuantization.Depressed.RunnerProducts
import Mathlib.Data.Fintype.Lattice
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

@[expose] public section

open scoped BigOperators Matrix

namespace FixedGridQuantization.Depressed

variable {n : Type*} [Fintype n] [DecidableEq n] [Nonempty n]

open AlphabetInequality

/-- Every other product in the complete alphabet costs at least the price
of lowering one column. Multiple changed channels have nonnegative cross terms. -/
theorem localTarget_runner_lower (hsize : 3 ≤ Fintype.card n) (Z : Matrix n n ℝ)
    (hZ : ProductAlphabet (k := n) Z) (hne : Z ≠ allMaximum n) :
    let k : ℝ := Fintype.card n
    let δ := k/4+1/6
    let ε := 1/(100*k^2)
    matrixLoss localTarget (allMaximum n) + k - 2*δ-2*k*ε ≤ matrixLoss localTarget Z :=
  (localTarget_runner_comparison hsize Z hZ hne).1

/-- The positive runner-up gap makes the all-maximum matrix the unique
alphabet minimizer at the target Kε. -/
theorem localTarget_unique_nearest (hsize : 3 ≤ Fintype.card n) (Z : Matrix n n ℝ)
    (hZ : ProductAlphabet (k := n) Z) (hne : Z ≠ allMaximum n) :
    matrixLoss localTarget (allMaximum n) < matrixLoss localTarget Z := by
  let k : ℝ := Fintype.card n
  have hk : 3 ≤ k := by dsimp [k]; exact_mod_cast hsize
  have hgap := (local_penalty_parameters hk).2.2.2.1
  have hbound := localTarget_runner_lower hsize Z hZ hne
  change _ + k - 2*(k/4+1/6) - 2*k*(1/(100*k^2)) ≤ _ at hbound
  linarith only [hbound, hgap]

/-- The alphabet runners-up at Kε are exactly all one-row and one-column drops.
All of them are attainable by the strict-cell witnesses. -/
theorem localTarget_runner_iff (hsize : 3 ≤ Fintype.card n) (Z : Matrix n n ℝ)
    (hZ : ProductAlphabet (k := n) Z) :
    let k : ℝ := Fintype.card n
    let δ := k/4+1/6
    let ε := 1/(100*k^2)
    matrixLoss localTarget Z = matrixLoss localTarget (allMaximum n) + k - 2*δ - 2*k*ε ↔
      ∃ p : n, Z = columnDrop p ∨ Z = (columnDrop p)ᵀ := by
  let k : ℝ := Fintype.card n
  dsimp only
  constructor
  · intro he
    have hne : Z ≠ allMaximum n := by
      rintro rfl
      have hk : 3 ≤ k := by dsimp [k]; exact_mod_cast hsize
      have hr := (local_penalty_parameters hk).2.2.2.1
      change _ = _ + k - 2*(k/4+1/6) - 2*k*(1/(100*k^2)) at he
      linarith only [he, hr]
    exact (localTarget_runner_comparison hsize Z hZ hne).2 he.le
  · rintro ⟨p, rfl | rfl⟩
    · exact localTarget_columnDrop_loss p
    · have h := matrixLoss_transpose (localTarget (n := n)) (columnDrop p)
      rw [localTarget_transpose] at h
      exact h.trans (localTarget_columnDrop_loss p)

theorem localTarget_alphabet_isLeast (hsize : 3 ≤ Fintype.card n) :
    let k : ℝ := Fintype.card n
    let δ := k/4+1/6
    let ε := 1/(100*k^2)
    IsLeast {x : ℝ | ∃ Z : Matrix n n ℝ, ProductAlphabet (k := n) Z ∧ matrixLoss localTarget Z=x}
      (k*δ^2+2*k*δ*ε+k^2*ε^2) := by
  dsimp only
  rw [← localTarget_maximum_loss (n := n)]
  refine ⟨⟨_,allMaximum_inAlphabet,rfl⟩,?_⟩
  rintro _ ⟨Z,hZ,rfl⟩
  by_cases h : Z=allMaximum n
  · rw [h]
  · exact (localTarget_unique_nearest hsize Z hZ h).le

/-- The exact optimized ternary loss at the specified Kε in every n≥3.
The least value is attained by an exact factorization in strict cells. -/
theorem localTarget_attainable_isLeast (hsize : 3 ≤ Fintype.card n) :
    let k : ℝ := Fintype.card n
    let δ := k/4+1/6
    let ε := 1/(100*k^2)
    IsLeast {z : ℝ | ∃ Z : Matrix n n ℝ, Attainable localTarget Z ∧ matrixLoss localTarget Z=z}
      (k*δ^2+2*k*δ*ε+k^2*ε^2 + k -2*δ-2*k*ε) := by
  dsimp only
  rw [← localTarget_maximum_loss (n := n)]
  let p : n := Classical.choice inferInstance
  refine ⟨⟨columnDrop p,localTarget_columnDrop hsize p,localTarget_columnDrop_loss p⟩,?_⟩
  rintro _ ⟨Z,hZ,rfl⟩
  exact localTarget_runner_lower hsize Z (attainable_mem_alphabet hZ)
    (fun he ↦ localTarget_unreachable hsize (he ▸ hZ))

end FixedGridQuantization.Depressed
