module

public import ProbeLimits.Neighbors

/-! Pad a stopped adaptive decision without restricting its use of numerical replies.
The padded tree also truncates over-budget paths. Thus only the original cap on the
actual panel is needed to preserve its decision, even for trees defined on arbitrary replies. -/

@[expose] public section

namespace ProbeLimits.FullPanels

open Finset Neighbors

noncomputable section

variable {Reply : Type*}

def queried (tree : Policy Reply) (panel : Oracle Reply) : Finset Id :=
  ((tree.run panel).1.map Prod.fst).toFinset

@[simp] theorem queried_stop (answer : Bool) (panel : Oracle Reply) :
    queried (.stop answer) panel = ∅ := rfl

@[simp] theorem queried_ask (i : Id) (next : Reply → Policy Reply) (panel : Oracle Reply) :
    queried (.ask i next) panel = insert i (queried (next (panel i)) panel) := by
  simp [queried, ProbeTree.run]

def askRest (list : List Id) (answer : Bool) : Policy Reply :=
  match list with
  | [] => .stop answer
  | i :: rest => .ask i (fun _ ↦ askRest rest answer)

private theorem askRest_spec (list : List Id) (answer : Bool) (panel : Oracle Reply) :
    queried (askRest list answer) panel = list.toFinset ∧
    ((askRest list answer).run panel).2 = answer := by
  induction list with
  | nil => exact ⟨rfl, rfl⟩
  | cons i rest ih =>
    exact ⟨by simp only [List.toFinset_cons, askRest, queried_ask, ih.1], ih.2⟩

theorem complete_exists (seen : Finset Id) (b : ℕ) (h : seen.card ≤ b) (hb : b ≤ 64) :
    ∃ s : Finset Id, seen ⊆ s ∧ s.card = b :=
  exists_superset_card_eq h (by simpa using hb)

def finish (seen : Finset Id) (b : ℕ) (answer : Bool) (hb : b ≤ 64) : Policy Reply :=
  if h : seen.card ≤ b then
    askRest (((complete_exists seen b h hb).choose \ seen).toList) answer
  else .stop answer

private theorem finish_spec (seen : Finset Id) (b : ℕ) (answer : Bool) (hb : b ≤ 64)
    (panel : Oracle Reply) (h : seen.card ≤ b) :
    (seen ∪ queried (finish seen b answer hb) panel).card = b ∧
    ((finish seen b answer hb).run panel).2 = answer := by
  rw [finish, dite_eq_left h]
  let s := (complete_exists seen b h hb).choose
  obtain ⟨hs, hc⟩ := (complete_exists seen b h hb).choose_spec
  have rest := askRest_spec (s \ seen).toList answer panel
  refine ⟨?_, rest.2⟩
  rw [rest.1, toList_toFinset, union_sdiff_of_subset hs]
  exact hc

def padFrom (b : ℕ) (hb : b ≤ 64) (tree : Policy Reply) (seen : Finset Id) : Policy Reply :=
  match tree with
  | .stop answer => finish seen b answer hb
  | .ask i next =>
    if (insert i seen).card ≤ b then
      .ask i (fun reply ↦ padFrom b hb (next reply) (insert i seen))
    else .stop false

private theorem padFrom_spec (b : ℕ) (hb : b ≤ 64) (tree : Policy Reply)
    (panel : Oracle Reply) (seen : Finset Id) (hs : seen.card ≤ b) :
    (seen ∪ queried (padFrom b hb tree seen) panel).card = b ∧
      ((seen ∪ queried tree panel).card ≤ b →
        ((padFrom b hb tree seen).run panel).2 = (tree.run panel).2) := by
  induction tree generalizing seen with
  | stop answer =>
    exact ⟨(finish_spec seen b answer hb panel hs).1,
      fun _ ↦ (finish_spec seen b answer hb panel hs).2⟩
  | ask i next ih =>
    rw [padFrom]
    by_cases h : (insert i seen).card ≤ b
    · rw [ite_eq_left h]
      obtain ⟨size, same⟩ := ih (panel i) (insert i seen) h
      simp only [queried_ask, union_insert, ← insert_union, ProbeTree.run] at *
      exact ⟨size, same⟩
    · rw [ite_eq_right h]
      simp only [queried_stop, union_empty, queried_ask, union_insert, ← insert_union]
      refine ⟨by have := card_insert_le i seen; omega, ?_⟩
      intro over
      exact False.elim (h ((card_le_card subset_union_left).trans over))

def padded (b : ℕ) (hb : b ≤ 64) (tree : Policy Reply) : Policy Reply :=
  padFrom b hb tree ∅

/-- One policy works for every oracle. Its original answer is preserved on every path
using at most the budget, including repeated requests and stopping without a probe. -/
theorem padded_spec (b : ℕ) (hb : b ≤ 64) (tree : Policy Reply) (panel : Oracle Reply) :
    (queried (padded b hb tree) panel).card = b ∧
      ((queried tree panel).card ≤ b →
        (view (padded b hb tree) panel).approve = (view tree panel).approve) := by
  simpa [padded, view] using padFrom_spec b hb tree panel ∅ (by simp)

theorem padded_counts (b : ℕ) (hb : b ≤ 64) {Ω : Type*} (policy : Ω → Policy Reply) :
    RandomPolicy.Padded (fun seed ↦ padded b hb (policy seed)) b := by
  intro seed panel
  exact (card_toLeft_add_card_toRight (u := queried (padded b hb (policy seed)) panel)).trans
    (padded_spec b hb (policy seed) panel).1

end
end ProbeLimits.FullPanels
