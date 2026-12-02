module

public import FixedGridQuantization.Ternary
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.NormNum

/-! Finite ternary factor matrices, with a common exact interpretation in
integer, rational, and real arithmetic. -/

@[expose] public section

namespace FixedGridQuantization

abbrev TernaryDigits (m n : Type*) := Matrix m n (Fin 3)

variable {R S m n : Type*} [Ring R]

def decodeTernary (A : TernaryDigits m n) : Matrix m n R :=
  A.map (fun d ↦ (d.val : R) - 1)

theorem decodeTernary_entry (A : TernaryDigits m n) (i : m) (j : n) :
    (decodeTernary (R := R) A) i j = -1 ∨
      (decodeTernary (R := R) A) i j = 0 ∨ (decodeTernary (R := R) A) i j = 1 := by
  simp only [decodeTernary, Matrix.map_apply]
  generalize A i j = digit
  fin_cases digit <;> norm_num

theorem exists_decodeTernary (A : Matrix m n R)
    (hA : ∀ i j, A i j = -1 ∨ A i j = 0 ∨ A i j = 1) :
    ∃ D : TernaryDigits m n, decodeTernary D = A := by
  have h (i : m) (j : n) : ∃ d : Fin 3, (d.val : R) - 1 = A i j := by
    rcases hA i j with h | h | h
    · exact ⟨0, by norm_num [h]⟩
    · exact ⟨1, by norm_num [h]⟩
    · exact ⟨2, by norm_num [h]⟩
  choose d hd using h
  exact ⟨Matrix.of d, Matrix.ext hd⟩

theorem decodeTernary_map [Ring S] (f : R →+* S) (A : TernaryDigits m n) :
    (decodeTernary A).map f = decodeTernary A := by
  ext i j
  simp [decodeTernary]

end FixedGridQuantization
