module

public import KVReads.Halfspace.Tree.AppendCost
public import Mathlib.Algebra.Order.BigOperators.Expect
public import Mathlib.Basic.Real.Basic

/-!
# Expected work through all binary carries

The internal geometry and prices of a static tree can depend on the
writer's bits. The schedule of intervals rebuilt in the forest does not.
This module proves that fact on the executable directory, then sums
expectations over that same schedule. The trees produced by different
rebuilds need no independence for this step.
-/

@[expose] public section

namespace KVReads.Halfspace.Forest

open Finset
open scoped BigOperators

variable {n d e m : ℕ} {K V : Fin n → Fin d → ℤ} {Ω : Type}

/-- A common directory shape across a family of writer outcomes. -/
inductive Scheduled (K V : Fin n → Fin d → ℤ) (Ω : Type) :
    {e m : ℕ} → (Ω → Forest K V e m) → Prop where
  | empty {e : ℕ} : Scheduled K V Ω (e := e) (fun _ => .empty)
  | skip {e m : ℕ} (used : 0 < m) {older : Ω → Forest K V (e + 1) m}
      (scheduled : Scheduled K V Ω older) :
      Scheduled K V Ω (fun ω => .skip used (older ω))
  | slot {e m : ℕ} (room : m + 2 ^ e ≤ n) {older : Ω → Forest K V (e + 1) m}
      (scheduled : Scheduled K V Ω older)
      (blocks : Ω → Block K V (intervalRows n m (2 ^ e))) :
      Scheduled K V Ω (fun ω => .slot room (older ω) (blocks ω))

namespace Scheduled

theorem change_length {a b : ℕ} {fs : Ω → Forest K V e a}
    (scheduled : Scheduled K V Ω fs) (h : a = b) :
    Scheduled K V Ω (fun ω => reindex h (fs ω)) := by
  subst b
  exact scheduled

theorem after_carry {fs : Ω → Forest K V e m}
    (scheduled : Scheduled K V Ω fs) (build : Ω → Builder K V) (room : m + 2 ^ e ≤ n) :
    Scheduled K V Ω (fun ω => (carry (build ω) (fs ω) room).state) := by
  induction scheduled with
  | empty =>
    simp only [carry]
    exact .slot room .empty _
  | skip _ scheduled =>
    simp only [carry]
    exact .slot room scheduled _
  | @slot e a _ _ _ _ ih =>
    simp only [carry]
    exact .skip _ ((ih (by rw [double]; exact room)).change_length (double a e))

theorem after_appends (build : Ω → Builder K V) (m : ℕ) (room : m ≤ n) :
    Scheduled K V Ω (fun ω => (grow (build ω) m room).state) := by
  induction m with
  | zero => exact .empty
  | succ m ih => exact (ih (by omega)).after_carry build room

end Scheduled

variable [Fintype Ω] [Nonempty Ω] {build : Ω → Builder K V} {rate : ℕ}

/-- Cost of geometric preparation in a single static interval. The page
writes and source reads have separate deterministic counters. -/
def AverageBuild (build : Ω → Builder K V) (rate : ℕ) : Prop :=
  ∀ a p hp room, (𝔼 ω, ((build ω a p hp room).preparation : ℝ)) ≤ ((rate * p : ℕ) : ℝ)

def AverageBills (bills : Ω → Charges) (rate : ℕ) : Prop :=
  (𝔼 ω, ((bills ω).preparation : ℝ)) ≤ 𝔼 ω, ((rate * (bills ω).rows : ℕ) : ℝ)

namespace AverageBills

omit [Nonempty Ω] in
theorem zero : AverageBills (fun _ : Ω => Charges.zero) rate := by
  simp [AverageBills, Charges.zero]

theorem one (avg : AverageBuild build rate) {a p : ℕ} (hp : 0 < p) (room : a + p ≤ n) :
    AverageBills (fun ω => Charges.one (build ω a p hp room)) rate := by
  simpa only [AverageBills, Charges.one, Fintype.expect_const] using avg a p hp room

omit [Nonempty Ω] in
theorem plus {a b : Ω → Charges} (ha : AverageBills a rate) (hb : AverageBills b rate) :
    AverageBills (fun ω => (a ω).plus (b ω)) rate := by
  simp only [AverageBills, Charges.plus, Nat.mul_add, Nat.cast_add, expect_add_distrib]
  exact add_le_add ha hb

end AverageBills

theorem average_carry (avg : AverageBuild build rate) {fs : Ω → Forest K V e m}
    (scheduled : Scheduled K V Ω fs) (room : m + 2 ^ e ≤ n) :
    AverageBills (fun ω => (carry (build ω) (fs ω) room).paid) rate := by
  induction scheduled with
  | empty =>
    simp only [carry]
    exact .one avg (Nat.pow_pos (by decide)) room
  | skip =>
    simp only [carry]
    exact .one avg (Nat.pow_pos (by decide)) room
  | slot _ _ _ ih =>
    simp only [carry]
    exact (AverageBills.one avg (Nat.pow_pos (by decide)) room).plus
      (ih (by rw [double]; exact room))

theorem average_grow (avg : AverageBuild build rate) (m : ℕ) (room : m ≤ n) :
    AverageBills (fun ω => (grow (build ω) m room).paid) rate := by
  induction m with
  | zero => exact .zero
  | succ m ih =>
    have prev : m ≤ n := by omega
    exact (ih prev).plus (average_carry avg (Scheduled.after_appends build m prev) room)

/-- Preparation of all static trees, including every intermediate
rebuild that is discarded immediately by another carry. -/
theorem expected_preparation (avg : AverageBuild build rate) (m : ℕ) (room : m ≤ n) :
    (𝔼 ω, ((grow (build ω) m room).paid.preparation : ℝ)) ≤
      ((rate * ((Nat.clog 2 m + 1) * m) : ℕ) : ℝ) := by
  apply le_trans (average_grow avg m room)
  exact expect_le univ_nonempty fun ω _ =>
    Nat.cast_le.mpr (Nat.mul_le_mul_left _ (construction (build ω) m room).1)

end KVReads.Halfspace.Forest
