module

public import LossGate.Decision
public import LossGate.GlobalDecision

@[expose] public section

namespace LossGate

/-- Check the cap before constructing any product. The mask-only protocol
    uses cap = 4096. -/
def run (priced : Bool) (r : Rows) (n B cap : Nat) : Reply :=
  if count r n ≤ cap then
    let xs := possible r n B
    assess priced B xs (xs.minOn? (lowerKey n))
  else .abstain

theorem runCorrect {priced : Bool} {r : Rows} {t : Truth} {n : Nat}
    (valid : Valid priced r t n) (B cap : Nat) :
    Correct priced t n B (run priced r n B cap) := by
  unfold run
  split
  · exact assessCorrect valid (lowerSolve valid B)
  · trivial

/-- The gate abstains precisely at the cap overflow or a failed release test. -/
theorem abstainIff (priced : Bool) (r : Rows) (n B cap : Nat) :
    run priced r n B cap = .abstain ↔
      cap < (points r n).length ∨ ∃ x,
        (possible r n B).minOn? (lowerKey n) = some x ∧
        (B < x.hi.cost ∨ (priced = false ∧ separate x (possible r n B) = false)) := by
  rw [countPoints]
  by_cases small : count r n ≤ cap
  · cases h : (possible r n B).minOn? (lowerKey n) <;>
      simp [run, small, Nat.not_lt.mpr small, h, assess] <;> grind
  · simp [run, small, Nat.lt_of_not_ge small]

/-- The priced frontier needs a single upper-cost check on its winner.
    Preserve both infeasibility and abstention. -/
def confirmPriced (r : Rows) (n B : Nat) : Reply → Reply
  | .winner m price =>
    if (total (upper r) n m).cost ≤ B then .winner m price else .abstain
  | other => other

/-- The lower solve can use the ordinary frontier over all original masks.
    This implication does not require enumerating the retained product. -/
theorem pricedCorrect {r : Rows} {t : Truth} {n B : Nat} {reply : Reply}
    (valid : Valid true r t n) (solved : Correct true (lower r) n B reply) :
    Correct true t n B (confirmPriced r n B reply) := by
  have bounds (m : Nat) (hm : m < 2^n) :
      (total (lower r) n m).price = (total t n m).price ∧
      (total (lower r) n m).cost ≤ (total t n m).cost ∧
      (total t n m).cost ≤ (total (upper r) n m).cost := by
    have h := totalValid valid hm
    simp [Contains] at h
    omega
  cases reply with
  | abstain => trivial
  | infeasible =>
    intro m hm
    exact Nat.lt_of_lt_of_le (solved m hm) (bounds m hm).2.1
  | winner m price =>
    obtain ⟨hm, _, paid, wins⟩ := solved
    obtain ⟨same, _, high⟩ := bounds m hm
    simp only [confirmPriced]
    split
    · rename_i safe
      refine ⟨hm, Nat.le_trans high safe, by rwa [← same], ?_⟩
      intro k hk ok
      obtain ⟨eq, low, _⟩ := bounds k hk
      rw [← same, ← eq]
      exact wins k hk (Nat.le_trans low ok)
    · trivial

end LossGate
