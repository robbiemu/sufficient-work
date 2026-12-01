module

public import KVReads.AttentionRefinement.SpectralWitness
import Mathlib.Tactic.Ring

/-! A dense exact-rational reference for the arithmetic counts in Appendix A.2.
Each scalar addition, subtraction, multiplication and absolute value costs one.
The reductions start at zero. Coordinates, radii, the shift, and the candidate
factor are inputs. Indices, storage, Boolean tests, comparisons, operand widths,
selection work and factor generation are outside this arithmetic count. -/

@[expose] public section

open scoped BigOperators

namespace KVReads.AttentionRefinement.DenseSpectral

/-- Tabulate each value once and retain the sum of the individual operation counts. -/
def collect {A : Type*} : {n : ℕ} → (Fin n → A × ℕ) → (Fin n → A) × ℕ
  | 0, _ => (Fin.elim0, 0)
  | n + 1, f =>
    let head := f 0
    let tail := collect (n := n) fun i ↦ f i.succ
    (Fin.cases head.1 tail.1, head.2 + tail.2)

private theorem collect_value {A : Type*} {n : ℕ} (f : Fin n → A × ℕ) (i : Fin n) :
    (collect f).1 i = (f i).1 := by
  induction n with
  | zero => exact i.elim0
  | succ n ih => exact Fin.cases rfl (fun j ↦ ih (fun k ↦ f k.succ) j) i

private theorem collect_cost {A : Type*} {n : ℕ} (f : Fin n → A × ℕ) :
    (collect f).2 = ∑ i, (f i).2 := by
  induction n with
  | zero => simp [collect]
  | succ n ih => simp [collect, ih, Fin.sum_univ_succ]

/-- Sum from zero, charging exactly one addition for each term. -/
def total : {n : ℕ} → (Fin n → ℚ × ℕ) → ℚ × ℕ
  | 0, _ => (0, 0)
  | n + 1, f =>
    let head := f 0
    let tail := total (n := n) fun i ↦ f i.succ
    (head.1 + tail.1, head.2 + tail.2 + 1)

private theorem total_eq {n : ℕ} (f : Fin n → ℚ × ℕ) :
    total f = (∑ i, (f i).1, (∑ i, (f i).2) + n) := by
  induction n with
  | zero => simp [total]
  | succ n ih => simp [total, ih, Fin.sum_univ_succ, Nat.add_assoc]

variable {n d : ℕ}

/-- Form every entry of the full square Gram matrix. Each row contributes
two scalar multiplications to the sum for each entry. -/
def gram (ρ : Fin n → ℚ) (v : Fin n → Fin d → ℚ) : Matrix (Fin d) (Fin d) ℚ × ℕ :=
  collect fun j ↦ collect fun k ↦ total fun i ↦ (ρ i * (v i j * v i k), 2)

theorem gram_value (ρ : Fin n → ℚ) (v : Fin n → Fin d → ℚ) :
    (gram ρ v).1 = weightedGram ρ v := by
  ext j k
  simp only [gram, collect_value, total_eq, weightedGram_apply]

theorem gram_arithmetic (ρ : Fin n → ℚ) (v : Fin n → Fin d → ℚ) :
    (gram ρ v).2 = 3 * n * d ^ 2 := by
  simp [gram, collect_cost, total_eq]
  ring

/-- Verify the factor by evaluating every absolute residual and accumulating
its row sum. The identity contribution is chosen by the two indices. -/
def defectRows (estimate L : Matrix (Fin d) (Fin d) ℚ) (α : ℚ) : (Fin d → ℚ) × ℕ :=
  collect fun j ↦ total fun k : Fin d ↦
    let product := total fun i : Fin d ↦ (L j i * L k i, 1)
    let shiftEntry := if j = k then α else 0
    (|shiftEntry - estimate j k - product.1|, product.2 + 3)

theorem defectRows_value (estimate L : Matrix (Fin d) (Fin d) ℚ) (α : ℚ) (j : Fin d) :
    (defectRows estimate L α).1 j = ∑ k, |gramDefect estimate L α j k| := by
  simp only [defectRows, collect_value, total_eq, gramDefect, Matrix.sub_apply, Matrix.smul_apply,
    Matrix.one_apply, Matrix.mul_apply, Matrix.transpose_apply, smul_eq_mul]
  exact Finset.sum_congr rfl fun k _ ↦ by split <;> simp_all

theorem defectRows_arithmetic (estimate L : Matrix (Fin d) (Fin d) ℚ) (α : ℚ) :
    (defectRows estimate L α).2 = 2 * d ^ 3 + 4 * d ^ 2 := by
  simp [defectRows, collect_cost, total_eq]
  ring

/-- The dense verifier also explicitly computes every absolute entry error.
The two order tests and the symmetry test then use the computed entries. -/
def witness (G estimate L : Matrix (Fin d) (Fin d) ℚ) (α η rowCap : ℚ) : Bool × ℕ :=
  let errors := collect fun j : Fin d ↦ collect fun k : Fin d ↦ (|G j k - estimate j k|, 2)
  let rows := defectRows estimate L α
  (decide (estimate.IsSymm ∧ (∀ j k, errors.1 j k ≤ η) ∧ (∀ j, rows.1 j ≤ rowCap)),
    errors.2 + rows.2)

theorem witness_value (G estimate L : Matrix (Fin d) (Fin d) ℚ) (α η rowCap : ℚ) :
    (witness G estimate L α η rowCap).1 = checkSpectralWitness G estimate L α η rowCap := by
  apply Bool.eq_iff_iff.mpr
  simp only [witness, checkSpectralWitness, decide_eq_true_eq, collect_value, defectRows_value]

theorem witness_arithmetic (G estimate L : Matrix (Fin d) (Fin d) ℚ) (α η rowCap : ℚ) :
    (witness G estimate L α η rowCap).2 = 2 * d ^ 3 + 6 * d ^ 2 := by
  simp [witness, collect_cost, defectRows_arithmetic]
  ring

theorem witness_arithmetic_le (G estimate L : Matrix (Fin d) (Fin d) ℚ) (α η rowCap : ℚ) :
    (witness G estimate L α η rowCap).2 ≤ 8 * d ^ 3 := by
  rw [witness_arithmetic]
  have h : d ^ 2 ≤ d ^ 3 := by
    cases d with
    | zero => decide
    | succ k => exact Nat.le_mul_of_pos_right _ (Nat.succ_pos k)
  omega

end KVReads.AttentionRefinement.DenseSpectral
