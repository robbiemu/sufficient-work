import LossRectangles

namespace RelativeMenu
open LossRectangles

/-- Evaluate the complete ordered list using second costs alone. -/
def lastAffordable {n : Nat} (xs : List (Mask n)) (cost : Values n) (budget : Nat) :=
  (xs.filter (fun m => decide (total cost m ≤ budget))).getLast?

theorem lastAffordable_eq_reply {n stride : Nat} (wide : 2 ^ n ≤ stride) {box : Box n}
    {xs : List (Mask n)} (cert : OrderedPossible stride box xs) {v : World n}
    (hv : Valid box v) (budget : Nat) : lastAffordable xs v.cost budget = reply stride v budget := by
  cases eqn : reply stride v budget with
  | none =>
    have no := reply_none_iff.mp eqn
    simp [lastAffordable, fun m => Nat.not_le_of_lt (no m)]
  | some a =>
    have winner := (reply_some_iff wide).mp eqn
    have ha := (cert.1 a).mpr ⟨v, hv, budget, winner⟩
    obtain ⟨front, back, rfl⟩ := List.append_of_mem ha
    have after := (List.pairwise_cons.mp (List.pairwise_append.mp (cert.pairwise hv)).2.1).1
    have noneAfter : back.filter (fun m => decide (total v.cost m ≤ budget)) = [] := by
      apply List.filter_eq_nil_iff.mpr
      intro x hx fitsX
      exact Nat.not_lt_of_ge (winner.2 x (of_decide_eq_true fitsX)) (after x hx).2
    simp [lastAffordable, List.filter_append, winner.1, noneAfter]

/-- A common winner determines the affordable prefix even when the two budgets differ. -/
private theorem transfer_affordable {n stride b c : Nat} {box : Box n} {xs : List (Mask n)}
    (cert : OrderedPossible stride box xs) {v w : World n} (hv : Valid box v) (hw : Valid box w)
    {a m : Mask n} (va : Wins stride v b a) (wa : Wins stride w c a) (hm : m ∈ xs)
    (affordable : total v.cost m ≤ b) : total w.cost m ≤ c := by
  have ha := (cert.1 a).mpr ⟨v, hv, b, va⟩
  rcases pairwise_compare ((cert.pairwise hv).and (cert.pairwise hw)) hm ha with same | ma | am
  · exact same ▸ wa.1
  · exact Nat.le_trans (Nat.le_of_lt ma.2.1) wa.1
  · exact False.elim (Nat.not_lt_of_ge (va.2 m affordable) am.1.2)

theorem replies_eq_iff {n stride b c : Nat} (wide : 2 ^ n ≤ stride) {box : Box n}
    {xs : List (Mask n)} (cert : OrderedPossible stride box xs) {v w : World n}
    (hv : Valid box v) (hw : Valid box w) :
    reply stride v b = reply stride w c ↔ ∀ m ∈ xs, (total v.cost m ≤ b ↔ total w.cost m ≤ c) := by
  constructor
  · intro same m hm
    cases ev : reply stride v b with
    | none =>
      have vNone := reply_none_iff.mp ev
      have wNone := reply_none_iff.mp (same.symm.trans ev)
      exact iff_of_false (Nat.not_le_of_lt (vNone m)) (Nat.not_le_of_lt (wNone m))
    | some a =>
      have va := (reply_some_iff wide).mp ev
      have wa := (reply_some_iff wide).mp (same.symm.trans ev)
      exact ⟨transfer_affordable cert hv hw va wa hm, transfer_affordable cert hw hv wa va hm⟩
  · intro same
    rw [← lastAffordable_eq_reply wide cert hv, ← lastAffordable_eq_reply wide cert hw]
    exact congrArg List.getLast? (List.filter_congr (fun m hm => by simp [same m hm]))

end RelativeMenu
