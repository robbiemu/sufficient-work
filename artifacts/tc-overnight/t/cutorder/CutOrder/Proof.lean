module

public import CutOrder.Prepare
public import CutOrder.Cost

@[expose] public section

open Std Lean.Grind

namespace CutOrder

variable {R : Type} {n : Nat} [Field R] [LT R] [DecidableLT R]
  [LE R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

/-- The offline sort and the online decision tree meet the challenge. -/
theorem solution : Challenge (prepare (R := R) (n := n)) plan where
  permutation := prepare_permutation
  directions := prepare_negative
  cost rows := plan_cost (prepare_permutation rows)
  recover rows _ _ exactBits :=
    plan_correct (prepare_permutation rows) (prepare_monotone exactBits)

/-- The returned cut describes every oriented test. The ID-indexed output gives
    every strict decision at the same parameter, including ties and constants. -/
theorem upper (rows : Fin n → Row R) (t : R) (q : Fin n → Bool) (exactBits : Exact rows t q) :
    let cache := prepare rows
    let run := (plan cache).run q
    run.probes.length ≤ budget n ∧ (run.probes.map Prod.fst).Nodup ∧
    cache.Prefix q run.answer.cut ∧
    ∀ i : Fin n, run.answer.bits[i.val] = true ↔ 0 < (rows i).score t := by
  have checked := solution (n := n) (R := R)
  obtain ⟨cost, distinct⟩ := checked.cost rows q
  obtain ⟨cut, correct⟩ := checked.recover rows t q exactBits
  exact ⟨cost, distinct, cut, fun i => by rw [correct i]; exact exactBits i⟩

/-- Correct replies on the actual trace alone certify every output, even when
    the response function would be wrong on some unvisited IDs. -/
theorem certified (rows : Fin n → Row R) (t : R) (q : Fin n → Bool)
    (probed : ∀ i bit, (i, bit) ∈ ((plan (prepare rows)).run q).probes →
      (bit = true ↔ 0 < (rows i).score t)) :
    let run := (plan (prepare rows)).run q
    run.probes.length ≤ budget n ∧
    ∀ i : Fin n, run.answer.bits[i.val] = true ↔ 0 < (rows i).score t := by
  let direct := fun i => decide (0 < (rows i).score t)
  have correct : Exact rows t direct := by simp [Exact, direct]
  have eq := (plan (prepare rows)).run_eq_of_agree q direct (by
    intro i bit mem
    exact Bool.eq_iff_iff.mpr ((correct i).trans (probed i bit mem).symm))
  obtain ⟨cost, _, _, out⟩ := upper rows t direct correct
  rw [← eq]
  exact ⟨cost, out⟩

theorem upper_64 (rows : Fin 64 → Row R) (t : R) (q : Fin 64 → Bool)
    (exactBits : Exact rows t q) :
    let run := (plan (prepare rows)).run q
    run.probes.length ≤ 7 ∧
    ∀ i : Fin 64, run.answer.bits[i.val] = true ↔ 0 < (rows i).score t := by
  obtain ⟨cost, _, _, out⟩ := upper rows t q exactBits
  rw [budget_64] at cost
  exact ⟨cost, out⟩

end CutOrder
