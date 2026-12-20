module

public import WalshSigns.Scan.Rough.Run
import Mathlib.Tactic.Ring

/-! The complete answer vector for each request determines the run. A replacement
routine only has to agree on the calls that were actually issued. -/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Rough

variable {q : ℕ} {R ι : Type} [Fintype R] [Fintype ι]
  (θ : ℝ) (h : Maps q ι) (query : Query R ι)

theorem transition_eq (g : ι → Fin q) (s : State R ι) :
    transition θ query g s =
      let z := answers query (request g s.y)
      let pick := choose (score θ g s z)
      ⟨request g s.y, advance g s z pick.signs, pick.comparisons⟩ := rfl

theorem transition_count (g : ι → Fin q) (s : State R ι) :
    (transition θ query g s).comparisons = q := by
  simp only [transition_eq, choose_count]

theorem walk_cons_calls (t : Fin q) (ts : List (Fin q)) (s : State R ι) :
    (walk θ h query (t :: ts) s).calls =
      (List.finRange q).map (request (h t) s.y) ++
        (walk θ h query ts (transition θ query (h t) s).next).calls := by
  simp only [walk, Run.calls, List.flatMap_cons]
  rfl

private theorem walk_congr (other : Query R ι) (ts : List (Fin q)) (s : State R ι)
    (he : ∀ I ∈ (walk θ h query ts s).calls, query I = other I) :
    walk θ h query ts s = walk θ h other ts s := by
  induction ts generalizing s with
  | nil => rfl
  | cons t ts ih =>
    rw [walk_cons_calls] at he
    have htable : answers query (request (h t) s.y) = answers other (request (h t) s.y) := by
      funext r k
      have hk := List.mem_map_of_mem (f := request (h t) s.y) (List.mem_finRange k)
      rw [answers_apply, answers_apply, he _ (List.mem_append_left _ hk)]
    have ht : transition θ query (h t) s = transition θ other (h t) s := by
      rw [transition_eq, transition_eq, htable]
    have hr := ih (transition θ query (h t) s).next
      (fun I hi => he I (List.mem_append_right _ hi))
    simp only [walk, ← ht, hr]

theorem run_congr (L : ℕ) (other : Query R ι)
    (he : ∀ I ∈ (run L h query).calls, query I = other I) :
    run L h query = run L h other :=
  walk_congr _ _ _ _ _ _ he

private theorem walk_counts (ts : List (Fin q)) (s : State R ι) :
    (walk θ h query ts s).calls.length = ts.length * q ∧
    (walk θ h query ts s).comparisons = ts.length * q ∧
    (walk θ h query ts s).work = Work.pass (Fintype.card R) (Fintype.card ι) +
      ts.length * Work.round (Fintype.card R) (Fintype.card ι) q q := by
  induction ts generalizing s with
  | nil => simp [walk, Run.calls]
  | cons t ts ih =>
    obtain ⟨hc, hp, hw⟩ := ih (transition θ query (h t) s).next
    refine ⟨?_, ?_, ?_⟩
    · rw [walk_cons_calls, List.length_append, List.length_map, List.length_finRange, hc,
        List.length_cons]
      ring
    · simp only [walk, transition_count, hp, List.length_cons]
      ring
    · simp only [walk, transition_count, hw, List.length_cons]
      ring

theorem run_calls (L : ℕ) : (run L h query).calls.length = 12 * L * q ^ 3 := by
  rw [run, (walk_counts ..).1, schedule_length]
  ring

theorem run_comparisons (L : ℕ) : (run L h query).comparisons = 12 * L * q ^ 3 := by
  rw [run, (walk_counts ..).2.1, schedule_length]
  ring

theorem run_work (L : ℕ) :
    (run L h query).work = (Fintype.card R + Fintype.card ι + 1) * Work.factor L q := by
  rw [run, (walk_counts ..).2.2, schedule_length]
  unfold Work.round Work.score Work.pass Work.factor
  ring

end WalshSigns.Scan.Rough
