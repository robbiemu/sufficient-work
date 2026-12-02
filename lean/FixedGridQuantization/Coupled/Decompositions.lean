module

public import FixedGridQuantization.Coupled.Floor
public import Mathlib.LinearAlgebra.Matrix.Rank
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-! Correspondence between positive factors and sums of two rank-one matrices. -/

@[expose] public section

namespace FixedGridQuantization.Coupled

/-- A positive rank-one matrix has positive outer factors: its first column and
its first row normalized by the top left entry. -/
theorem positive_rankOne_iff_outer {P : Mat₂} (hP : Above P 0) :
    P.rank = 1 ↔ ∃ u v : Fin 2 → ℝ, (∀ i, 0 < u i) ∧ (∀ l, 0 < v l) ∧
      Matrix.vecMulVec u v = P := by
  constructor
  · intro hr
    have hd : P.det = 0 := by
      by_contra hne
      have hf := Matrix.rank_of_det_ne_zero hne
      norm_num [hr] at hf
    rw [Matrix.det_fin_two] at hd
    refine ⟨fun i ↦ P i 0, fun l ↦ P 0 l / P 0 0, fun i ↦ hP i 0,
      fun l ↦ div_pos (hP 0 l) (hP 0 0), ?_⟩
    ext i l
    change P i 0 * (P 0 l / P 0 0) = P i l
    rw [← mul_div_assoc, div_eq_iff (hP 0 0).ne']
    fin_cases i <;> fin_cases l <;> dsimp <;> nlinarith only [hd]
  · rintro ⟨u,v,hu,hv,he⟩
    have hle := Matrix.rank_vecMulVec_le u v
    rw [he] at hle
    let A := P.submatrix (fun _ : Fin 1 ↦ 0) (fun _ : Fin 1 ↦ 0)
    have hdet : A.det ≠ 0 := by simpa [A, Matrix.det_fin_one] using (hP 0 0).ne'
    have hlo := P.rank_submatrix_le (fun _ : Fin 1 ↦ 0) (fun _ : Fin 1 ↦ 0)
    change A.rank ≤ P.rank at hlo
    rw [Matrix.rank_of_det_ne_zero hdet, Fintype.card_fin] at hlo
    exact hle.antisymm hlo

/-- The stated rank-one summands with a common entrywise lower bound. -/
def DecompositionFloor (K : Mat₂) (t : ℝ) : Prop :=
  ∃ P R : Mat₂, P+R=K ∧ Above P 0 ∧ Above R 0 ∧ P.rank=1 ∧ R.rank=1 ∧
    (∀ i l, t ≤ P i l) ∧ (∀ i l, t ≤ R i l)

theorem decompositionFloor_iff (K : Mat₂) (t : ℝ) :
    DecompositionFloor K t ↔ ∃ X Y : Mat₂, X*Y=K ∧ Above X 0 ∧ Above Y 0 ∧
      ∀ i j l, t ≤ X i j * Y j l := by
  constructor
  · rintro ⟨P,R,hK,hP,hR,rP,rR,mP,mR⟩
    obtain ⟨u,v,hu,hv,rfl⟩ := (positive_rankOne_iff_outer hP).1 rP
    obtain ⟨w,s,hw,hs,rfl⟩ := (positive_rankOne_iff_outer hR).1 rR
    let X : Mat₂ := Matrix.of fun i j ↦ ![u i, w i] j
    let Y : Mat₂ := Matrix.of fun j l ↦ ![v l, s l] j
    refine ⟨X,Y,?_,?_,?_,?_⟩
    · rw [← hK]
      ext i l
      simp [X, Y, Matrix.mul_apply, Fin.sum_univ_two, Matrix.vecMulVec_apply]
    · intro i j; fin_cases j
      exacts [hu i, hw i]
    · intro j l; fin_cases j
      exacts [hv l, hs l]
    · intro i j l; fin_cases j
      exacts [mP i l, mR i l]
  · rintro ⟨X,Y,hK,hX,hY,ht⟩
    let C (j : Fin 2) := Matrix.vecMulVec (fun i ↦ X i j) (fun l ↦ Y j l)
    have hpos (j : Fin 2) : Above (C j) 0 := fun i l ↦ mul_pos (hX i j) (hY j l)
    have hrank (j : Fin 2) : (C j).rank = 1 := (positive_rankOne_iff_outer (hpos j)).2
      ⟨_, _, fun i ↦ hX i j, fun l ↦ hY j l, rfl⟩
    refine ⟨C 0, C 1, ?_, hpos 0, hpos 1, hrank 0, hrank 1,
      fun i l ↦ ht i 0 l, fun i l ↦ ht i 1 l⟩
    rw [← hK]
    ext i l
    simp [C, Matrix.vecMulVec_apply, Matrix.mul_apply, Fin.sum_univ_two]

/-- Literal rank-one decomposition formulation of the sharp channel floor. -/
theorem positive_rankOne_decompositions {a b c d : ℝ} (h : Sector a b c d) :
    IsGreatest {t | DecompositionFloor (!![a, b; c, d] : Mat₂) t} (gamma a b c d) := by
  simpa only [decompositionFloor_iff] using positive_rankOne_floor h

end FixedGridQuantization.Coupled
