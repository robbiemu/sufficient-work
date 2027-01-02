module

public import WalshEdit.Signs
import Mathlib.Tactic.NormNum

/-! # A different leading Walsh table under at most two watches per column -/

@[expose] public section

namespace WalshEdit

open WalshCover

variable {n : ℕ}

/-- Exchange columns x and z and multiply both by s. With x = z this scales just x. -/
noncomputable def exchange (A : Matrix (Fin n) (Fin n) ℝ) (x z : Fin n) (s : ℝ) :
    Matrix (Fin n) (Fin n) ℝ :=
  Matrix.of fun y c => if c = x then A y z * s else if c = z then A y x * s else A y c

/-- Flip one column, swap two distinct columns, or swap and negate both. -/
def Allowed (A B : Matrix (Fin n) (Fin n) ℝ) : Prop :=
  (∃ x, B = exchange A x x (-1)) ∨
  ∃ x z, x ≠ z ∧ (B = exchange A x z 1 ∨ B = exchange A x z (-1))

/-- Nonsingularity rules out equality of the old column and its replacement. -/
private theorem different (x z : Fin n) (s : ℝ) (h : x ≠ z ∨ s = -1) :
    exchange (minor n) x z s ≠ minor n := by
  intro heq
  have hvec : (minor n).mulVec (Pi.single z s) = (minor n).mulVec (Pi.single x 1) := by
    rw [Matrix.mulVec_single, Matrix.mulVec_single_one]
    funext y
    change minor n y z * s = minor n y x
    simpa [exchange] using congrArg (fun A : Matrix (Fin n) (Fin n) ℝ => A y x) heq
  have he := congrFun (Matrix.mulVec_injective_of_det_ne_zero (minor_det_ne_zero n) hvec) x
  by_cases hxz : x = z
  · have hs := h.resolve_left (not_not.mpr hxz)
    norm_num [hxz, hs] at he
  · simp [Pi.single_eq_of_ne hxz] at he

/-- Every fixed watch pattern of degree at most two admits an undetected edit. -/
theorem missed_edit (hn : 1609 ≤ n) (N : Fin n → Finset (Fin n))
    (hdeg : ∀ x, (N x).card ≤ 2) :
    ∃ B : Matrix (Fin n) (Fin n) ℝ, Allowed (minor n) B ∧ B ≠ minor n ∧
      ∀ x y, y ∈ N x → B y x = minor n y x := by
  by_cases hne : ∀ x, (N x).Nonempty
  · obtain ⟨x, z, hxz, s, hs, agree⟩ := missed_pair hn N hdeg hne
    refine ⟨exchange (minor n) x z s, Or.inr ⟨x, z, hxz, ?_⟩,
      different x z s (Or.inl hxz), ?_⟩
    · rcases hs with rfl | rfl
      · exact Or.inl rfl
      · exact Or.inr rfl
    intro c y hy
    rw [exchange, Matrix.of_apply]
    split
    · subst c
      exact agree y (Or.inl hy)
    split
    · subst c
      rw [← agree y (Or.inr hy)]
      rcases hs with rfl | rfl <;> simp
    · rfl
  · obtain ⟨x, hx⟩ := not_forall.mp hne
    refine ⟨exchange (minor n) x x (-1), Or.inl ⟨x, rfl⟩, different x x (-1) (Or.inr rfl), ?_⟩
    intro c y hy
    have hcx : c ≠ x := fun heq => hx ⟨y, heq ▸ hy⟩
    simp [exchange, hcx]

end WalshEdit
