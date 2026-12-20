module

public import WalshSigns.Scan.Blocks.Run
import Mathlib.Tactic.Ring

/-! Every rough subset call produces two cap queries, followed at each level by
a pair of square queries. The work outside the block routines is linear in the
number of rows plus the padded width, times an explicit polynomial. -/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Blocks

open CappedEnergy (Slots)

variable {X : Type} {n i q : ℕ}

private theorem pair_length {α : Type} (f : α → Request n × Request n) (xs : List α) :
    (xs.flatMap fun x => both (f x)).length = 2 * xs.length := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    rw [List.flatMap_cons, List.length_append, ih, List.length_cons]
    change 2 + _ = _
    ring

theorem requests_length (b : Layout n (i + 1)) (r : Rough.Run q X (Slots i)) :
    (requests b r).length = 2 * r.calls.length + 2 := by
  rw [requests, List.length_append, pair_length]
  rfl

variable [Fintype X] (L : ℕ) (h : Maps q) (query : Query X n) (w : X → ℝ)

theorem level_calls (b : Layout n (i + 1)) :
    (level L h query w b).calls.length = Work.levelCalls L q := by
  simp only [level, requests_length, Rough.run_calls, Work.levelCalls]
  ring

private def perLevel (L q : ℕ) :=
  Rough.Work.factor L q + (Work.levelCalls L q + 1) * 64

private theorem level_work (b : Layout n (i + 1)) :
    (level L h query w b).work ≤ (Fintype.card X + 2 ^ n + 1) * perLevel L q := by
  have hw : 2 ^ i ≤ 2 ^ n :=
    Nat.pow_le_pow_right (by decide : 0 < 2) (Nat.le_of_succ_le b.le)
  have hm : Fintype.card X + 2 ^ i + 1 ≤ Fintype.card X + 2 ^ n + 1 :=
    Nat.add_le_add_right (Nat.add_le_add_left hw _) _
  change (Rough.run L (h i) (coefficients query b)).work +
    ((level L h query w b).calls.length + 1) * Work.pass (Fintype.card X) n ≤ _
  rw [level_calls, Rough.run_work, slots_card]
  refine (Nat.add_le_add_right (Nat.mul_le_mul_right _ hm) _).trans_eq ?_
  unfold Work.pass perLevel
  ring

private theorem descend_counts (i : ℕ) (b : Layout n i) :
    (descend L h query w i b).calls.length = i * Work.levelCalls L q ∧
    (descend L h query w i b).work ≤ (Fintype.card X + 2 ^ n + 1) * (i * perLevel L q) := by
  induction i with
  | zero => simp [descend]
  | succ i ih =>
    obtain ⟨hc, hw⟩ := ih (b.join (level L h query w b).rel)
    constructor
    · simp only [descend, List.length_append, level_calls, hc]
      ring
    · refine (Nat.add_le_add (level_work L h query w b) hw).trans_eq ?_
      ring

theorem run_calls :
    (run L h query w).calls.length = n * Work.levelCalls L q + 2 := by
  simp only [run, List.length_append, (descend_counts L h query w n (leaves n)).1]
  rfl

theorem run_work :
    (run L h query w).work ≤ (Fintype.card X + 2 ^ n + 1) * Work.factor L q n := by
  have hw := (descend_counts L h query w n (leaves n)).2
  refine (Nat.add_le_add_right hw (3 * Work.pass (Fintype.card X) n)).trans_eq ?_
  unfold Work.factor Work.pass perLevel
  ring

end WalshSigns.Scan.Blocks
