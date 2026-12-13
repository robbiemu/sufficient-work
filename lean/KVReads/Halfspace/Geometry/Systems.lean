module

public import KVReads.Halfspace.Geometry.Dual
public import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
public import Mathlib.LinearAlgebra.Matrix.DotProduct

/-!
# Finite enumeration and exact rational systems

Both the writer (plane intersection) and the reader (simplex search) use
this finite tuple enumerator and Cramer's rule. Our rectangular solver is
needed only on consistent systems with independent columns. The reader
checks each answer directly, so a dependent tuple cannot yield a false hit.
-/

@[expose] public section

namespace KVReads.Halfspace.Geometry

open Matrix

def tuples {α : Type} (xs : List α) : (r : ℕ) → List (Fin r → α)
  | 0 => [Fin.elim0]
  | r + 1 => xs.flatMap fun x => (tuples xs r).map fun p => vecCons x p

@[simp] theorem mem_tuples {α : Type} {xs : List α} {r : ℕ} {p : Fin r → α} :
    p ∈ tuples xs r ↔ ∀ i, p i ∈ xs := by
  induction r with
  | zero =>
    simp only [tuples, List.mem_singleton]
    exact ⟨fun _ i => Fin.elim0 i, fun _ => funext fun i => Fin.elim0 i⟩
  | succ r ih =>
    rw [tuples, List.mem_flatMap]
    constructor
    · rintro ⟨x, hx, hmap⟩
      obtain ⟨q, hq, rfl⟩ := List.mem_map.mp hmap
      intro i
      exact Fin.cases hx (ih.mp hq) i
    · intro hp
      refine ⟨p 0, hp 0, List.mem_map.mpr ⟨vecTail p, ih.mpr (fun i => hp i.succ), ?_⟩⟩
      exact Fin.cons_self_tail p

@[simp] theorem length_tuples {α : Type} (xs : List α) (r : ℕ) :
    (tuples xs r).length = xs.length ^ r := by
  induction r with
  | zero => simp [tuples]
  | succ r ih =>
    simp [tuples, List.length_flatMap, ih, List.map_const', pow_succ, Nat.mul_comm]

variable {r n : ℕ}

def solve (A : Matrix (Fin r) (Fin r) ℚ) (b : Fin r → ℚ) : Fin r → ℚ :=
  A.det⁻¹ • A.cramer b

theorem solve_eq {A : Matrix (Fin r) (Fin r) ℚ} (ha : A.det ≠ 0) (w : Fin r → ℚ) :
    solve A (A *ᵥ w) = w := by
  rw [solve, cramer_eq_adjugate_mulVec, mulVec_mulVec, adjugate_mul,
    smul_mulVec, one_mulVec, inv_smul_smul₀ ha]

/-- A square system is nonsingular when its homogeneous solutions
are trivial. -/
theorem nonsingular_of_ker {A : Matrix (Fin r) (Fin r) ℚ}
    (ha : ∀ w, A *ᵥ w = 0 → w = 0) : A.det ≠ 0 := by
  rw [← isUnit_iff_ne_zero, ← isUnit_iff_isUnit_det, ← mulVec_injective_iff_isUnit]
  intro x y h
  exact sub_eq_zero.mp (ha _ (by rw [mulVec_sub, h, sub_self]))

def solveTall (A : Matrix (Fin n) (Fin r) ℚ) (b : Fin n → ℚ) : Fin r → ℚ :=
  solve (Aᵀ * A) (Aᵀ *ᵥ b)

theorem solveTall_eq {A : Matrix (Fin n) (Fin r) ℚ}
    (ha : Function.Injective A.mulVec) (w : Fin r → ℚ) :
    solveTall A (A *ᵥ w) = w := by
  rw [solveTall, mulVec_mulVec]
  apply solve_eq
  apply nonsingular_of_ker
  intro v hv
  apply ha
  rw [mulVec_zero, ← dotProduct_self_eq_zero]
  have he := congrArg (dotProduct v) hv
  rwa [← mulVec_mulVec, dotProduct_mulVec, vecMul_transpose, dotProduct_zero] at he

end KVReads.Halfspace.Geometry
