module

public import KVReads.Halfspace.Geometry.Base
public import Mathlib.Algebra.Order.Field.Rat
public import Mathlib.Algebra.Order.Ring.Abs
public import Mathlib.Data.Finset.Lattice.Fold
public import Mathlib.LinearAlgebra.Matrix.Notation
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring

/-!
# The integer predicate as a strict sign

The dual point uses the threshold coordinate first. This permutation keeps
the formulas valid also for a node with no varying coordinates. All
coordinates, the infinity norm and its reciprocal are exact rationals.
-/

@[expose] public section

namespace KVReads.Halfspace.Geometry

open Finset Matrix

abbrev Key (d : ℕ) := Fin d → ℤ
abbrev Point (d : ℕ) := Fin (d + 1) → ℚ

variable {d : ℕ}

def normal (k : Key d) : Point d := vecCons (-1) fun i => k i

def form (k : Key d) (x : Point d) : ℚ := normal k ⬝ᵥ x

def raw (Q : Key d) (T : ℤ) : Point d :=
  vecCons ((2 * T - 1 : ℤ) : ℚ) fun i => ((2 * Q i : ℤ) : ℚ)

def scale (Q : Key d) (T : ℤ) : ℚ :=
  univ.sup' univ_nonempty fun i => |raw Q T i|

def query (Q : Key d) (T : ℤ) : Point d :=
  (scale Q T)⁻¹ • raw Q T

theorem scale_pos (Q : Key d) (T : ℤ) : 0 < scale Q T := by
  have h0 : (2 * T - 1 : ℤ) ≠ 0 := by omega
  apply lt_of_lt_of_le _ (le_sup' (fun i => |raw Q T i|) (mem_univ 0))
  exact abs_pos.mpr (Int.cast_ne_zero.mpr h0)

theorem query_cube (Q : Key d) (T : ℤ) (i : Fin (d+1)) : |query Q T i| ≤ 1 := by
  have hp := scale_pos Q T
  rw [query, Pi.smul_apply, smul_eq_mul, abs_mul, abs_of_pos (inv_pos.mpr hp),
    inv_mul_le_iff₀ hp, mul_one]
  exact le_sup' (fun j => |raw Q T j|) (mem_univ i)

theorem form_query (Q k : Key d) (T : ℤ) :
    form k (query Q T) = (scale Q T)⁻¹ * ((2 * (dot Q k - T) + 1 : ℤ) : ℚ) := by
  rw [query, form, dotProduct_smul, smul_eq_mul, normal, raw, cons_dotProduct_cons]
  congr 1
  unfold dotProduct dot
  push_cast
  rw [mul_sub, mul_sub, mul_sum]
  have hs : ∑ i, (k i : ℚ) * (2 * Q i) = ∑ i, 2 * ((Q i : ℚ) * k i) := by
    apply sum_congr rfl
    intro i _
    ring
  rw [hs]
  ring

/-- The half-grid shift turns equality into a strictly positive sign. -/
theorem query_pos_iff (Q k : Key d) (T : ℤ) : 0 < form k (query Q T) ↔ T ≤ dot Q k := by
  rw [form_query, mul_pos_iff_of_pos_left (inv_pos.mpr (scale_pos Q T)), Int.cast_pos]
  omega

theorem query_ne_zero (Q k : Key d) (T : ℤ) : form k (query Q T) ≠ 0 := by
  rw [form_query]
  exact mul_ne_zero (inv_ne_zero (scale_pos Q T).ne') (Int.cast_ne_zero.mpr (by omega))

end KVReads.Halfspace.Geometry
