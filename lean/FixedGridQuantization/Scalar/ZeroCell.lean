module

public import FixedGridQuantization.Scalar.Orbit
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/-! The open rounding cell at zero and uniform scaling of a finite row. -/

@[expose] public section

namespace FixedGridQuantization.Scalar

open Matrix

/-- Every finite codebook admits an open interval around zero whose unique
nearest code is zero, independently of the choice at ties. -/
theorem Nearest.zero_cell {C : Codebook} (Q : Nearest C) :
    ∃ r : ℝ, 0 < r ∧ ∀ x : ℝ, |x| < r → Q.round x = 0 := by
  classical
  obtain ⟨v, hv, hv'⟩ := C.exists_ne_zero
  have hne : (C.codes.erase 0).Nonempty := ⟨v, Finset.mem_erase.mpr ⟨hv', hv⟩⟩
  obtain ⟨m, hm, hmin⟩ := (C.codes.erase 0).exists_min_image abs hne
  have hpos := abs_pos.mpr (Finset.mem_erase.mp hm).1
  refine ⟨|m| / 2, half_pos hpos, ?_⟩
  intro x hx
  by_contra h
  have hl := hmin _ (Finset.mem_erase.mpr ⟨h, Q.mem x⟩)
  have hq := Q.nearest x 0 C.zero_mem
  have hu := abs_add_le (Q.round x - x) x
  simp only [zero_sub, abs_neg] at hq
  rw [sub_add_cancel] at hu
  linarith

private theorem shrink_row {k : ℕ} (a : Vec k) {r : ℝ} (hr : 0 < r) :
    ∃ t : ℝ, 0 < t ∧ ∀ i, |t * a i| < r := by
  let M := 1 + ∑ i, |a i|
  have hM : 0 < M := by dsimp [M]; positivity
  refine ⟨r / M, div_pos hr hM, ?_⟩
  intro i
  have hle : |a i| ≤ ∑ j, |a j| := Finset.single_le_sum (fun j _ => abs_nonneg (a j))
    (Finset.mem_univ i)
  have hlt : |a i| < M := by dsimp [M]; linarith
  rw [abs_mul, abs_of_pos (div_pos hr hM)]
  calc
    r / M * |a i| < r / M * M := mul_lt_mul_of_pos_left hlt (div_pos hr hM)
    _ = r := div_mul_cancel₀ _ hM.ne'

/-- A positive scalar gauge puts the entire left row in the open zero cell.
This supplies the exact zero optimum whenever the original contraction is zero. -/
theorem exists_zero_decoded {k : ℕ} {A B : Codebook} (QA : Nearest A) (QB : Nearest B)
    (a b : Vec k) : ∃ G : Gauge k, decoded QA QB a b G = 0 := by
  obtain ⟨r, hr, hzero⟩ := QA.zero_cell
  obtain ⟨t, ht, hsmall⟩ := shrink_row a hr
  let e := LinearEquiv.smulOfNeZero ℝ (Vec k) t ht.ne'
  refine ⟨matrixGauge e, ?_⟩
  have hrow : a ᵥ* (matrixGauge e).val = t • a := by
    rw [matrixGauge_row]
    apply (dotProductEquiv ℝ (Fin k)).symm_apply_eq.mpr
    apply LinearMap.ext
    intro w
    change dotProduct a (t • w) = dotProduct (t • a) w
    rw [dotProduct_smul, smul_dotProduct]
  have hQ : QA.round ∘ (t • a) = 0 := funext fun i => hzero _ (hsmall i)
  simp [decoded, hrow, hQ]

end FixedGridQuantization.Scalar
