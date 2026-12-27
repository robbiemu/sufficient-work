module

public import SharedAxes.Gap.Price
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! A single unit column has operator and nuclear norm one. With two output
coordinates the zero direction contributes to the spectral width. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Gap

open Matrix Finset

variable {m n k : ℕ}

theorem unit_line (C : Matrix (Fin m) (Fin 1) ℝ) (h : energy (C.col 0) = 1) :
    Contraction C ∧ op C = 1 ∧ pairing C C = 1 ∧ nuclearFloor C = 0 := by
  have hc : Contraction C := by
    intro x
    have he (i) : (C *ᵥ x) i = C i 0 * x 0 := by simp [mulVec,dotProduct]
    rw [dot_energy,dot_energy]
    simp only [energy, he, mul_pow, ← Finset.sum_mul,Fintype.sum_unique,Fin.default_eq_zero]
    have e : ∑ i, C i 0 ^ 2 = 1 := h
    rw [e,one_mul]
  have hlen : len (C.col 0) = 1 := by rw [len,h,Real.sqrt_one]
  have hpair : pairing C C = 1 := by simpa [pairing,energy,sq] using h
  have hn : nuclearNorm C = 1 := by
    apply le_antisymm
    · simpa [hlen] using nuclear_columns C
    · exact hpair.symm.trans_le (pairing_le_nuclearNorm _ hc)
  refine ⟨hc, ((contraction_iff_opNorm _).mp hc).antisymm (hlen.symm.trans_le (op_column _ _)),
    hpair,?_⟩
  rw [nuclearFloor,hn,hpair,sub_self]

theorem unit_width (C : Matrix (Fin 2) (Fin 1) ℝ) (h : energy (C.col 0) = 1) :
    width C = 1 := by
  have hz : (gram C).det = 0 := by
    simp [gram,Matrix.det_fin_two,Matrix.mul_apply]
    ring
  rw [(gram_hermitian C).det_eq_prod_eigenvalues,Fin.prod_univ_two] at hz
  have hle : least C ≤ 0 := by
    rcases mul_eq_zero.mp hz with h₁|h₂
    · simpa using (least_le C 0).trans_eq h₁
    · simpa using (least_le C 1).trans_eq h₂
  rw [width,(unit_line C h).2.1,hle.antisymm (least_nn _)]
  norm_num

end SharedAxes.Gap
