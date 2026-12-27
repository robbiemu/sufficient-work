module

public import LossGate.Decision
public import LossGate.GlobalDecision
public import LossGate.WorkerRows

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

namespace Priced

/-- Caching each point's upper cost during planning implements the same
release test as recomputing the selected upper sum at query time. -/
theorem annotatedGate (r : Rows) (n B : Nat) (p : Option Plan) :
    priceGate B (p.map (annotate r n)) = confirmPriced r n B (exactReply n B p) := by
  cases p with
  | none => rfl
  | some p =>
    simp only [Option.map_some, priceGate, annotate, pointMap, exactReply]
    change (match (point Global.State.cost B p.states).map (quote r n) with
      | none => Reply.infeasible
      | some q => if q.high ≤ B then Reply.winner q.mask (some q.price) else Reply.abstain) = _
    cases point Global.State.cost B p.states <;> rfl

/-- The executable supplies the optimistic all-mask solve required by
pricedCorrect. The only data assumption is validity of the priced rows. -/
theorem runCorrect {r : Rows} {t : Truth} {n : Nat} (valid : Valid true r t n)
    (B work memory spent : Nat) :
    Correct true t n B (priceGate B (pricePlan r n work memory spent)) := by
  rw [pricePlan, annotatedGate]
  exact pricedCorrect valid (exactReplyCorrect (cap := none) rfl)

theorem withFallbackCorrect {r : Rows} {t : Truth} {n : Nat} (valid : Valid true r t n)
    (B work memory spent : Nat) :
    Correct true t n B (withFallback r t n B work memory spent) := by
  have paid := runCorrect valid B work memory spent
  unfold withFallback
  cases built : pricePlan r n work memory spent with
  | none => trivial
  | some p =>
    rw [built] at paid
    change Correct true t n B (fallbackAfter t n B work memory p)
    unfold fallbackAfter
    cases quoted : priceGate B (some p) with
    | abstain => exact exactReplyCorrect (cap := none) rfl
    | infeasible => rwa [quoted] at paid
    | winner m price => rwa [quoted] at paid

end Priced

namespace Radius

theorem tilewiseCorrect {s : Sources} {n : Nat} (h : LocalRows s n) (B cap : Nat) :
    Correct false (trueTable s) n B (run false (maskRows (reported s)) n B cap) :=
  LossGate.runCorrect (maskRowsValid h) B cap

theorem globalCorrect {s : Sources} {n : Nat} (h : LocalRows s n) (B work memory : Nat) :
    Correct false (trueTable s) n B (Global.run (reported s) n B work memory) :=
  Global.runCorrect (validCells h) B work memory

theorem pricedGateCorrect {s : Sources} {n : Nat} (h : LocalRows s n) (prices : ExactPrices s n)
    (B work memory spent : Nat) :
    Correct true (trueTable s) n B
      (Priced.priceGate B (Priced.pricePlan (Priced.priceRows (reported s)) n work memory spent)) :=
  Priced.runCorrect (pricedRowsValid h prices) B work memory spent

theorem fallbackCorrect {s : Sources} {n : Nat} (h : LocalRows s n) (prices : ExactPrices s n)
    (B work memory spent : Nat) :
    Correct true (trueTable s) n B
      (Priced.withFallback (Priced.priceRows (reported s)) (trueTable s) n B work memory spent) :=
  Priced.withFallbackCorrect (pricedRowsValid h prices) B work memory spent

end Radius

end LossGate
