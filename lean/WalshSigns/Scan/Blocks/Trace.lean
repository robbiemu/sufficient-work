module

public import WalshSigns.Scan.Blocks.Run

/-! Adequacy of the trace. Replacing the block evaluator while preserving just
the vector answers in the log preserves all decisions, queries and outputs. -/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Blocks

open CappedEnergy (Slots)

variable {X : Type} [Fintype X] {n i q : ℕ}
  (L : ℕ) (h : Maps q) (query : Query X n) (w : X → ℝ) (other : Query X n)

theorem level_congr (b : Layout n (i + 1))
    (he : ∀ u ∈ (level L h query w b).calls, query u = other u) :
    level L h query w b = level L h other w b := by
  let r := Rough.run L (h i) (coefficients query b)
  change ∀ u ∈ r.calls.flatMap (fun I => both (capPair b I)) ++ both (squarePair b r.state.y),
    query u = other u at he
  have hr : Rough.run L (h i) (coefficients query b) =
      Rough.run L (h i) (coefficients other b) := by
    apply Rough.run_congr
    intro I hI
    have hp (u : Request n) (hu : u ∈ both (capPair b I)) : query u = other u :=
      he u (List.mem_append_left _ (List.mem_flatMap.mpr ⟨I, hI, hu⟩))
    have ep := hp (capPair b I).1 (by simp [both])
    have em := hp (capPair b I).2 (by simp [both])
    simp only [coefficients, ep, em]
  have hs : reversal query b w r.state.y = reversal other b w r.state.y := by
    have ep := he (squarePair b r.state.y).1 (List.mem_append_right _ (by simp [both]))
    have em := he (squarePair b r.state.y).2 (List.mem_append_right _ (by simp [both]))
    simp only [reversal, ep, em]
  simp only [level, ← hr]
  rw [hs]

private theorem descend_congr (i : ℕ) (b : Layout n i)
    (he : ∀ u ∈ (descend L h query w i b).calls, query u = other u) :
    descend L h query w i b = descend L h other w i b := by
  induction i with
  | zero => rfl
  | succ i ih =>
    simp only [descend] at he
    have hl := level_congr L h query w other b
      (fun u hu => he u (List.mem_append_left _ hu))
    have hr := ih (b.join (level L h query w b).rel)
      (fun u hu => he u (List.mem_append_right _ hu))
    simp only [descend, ← hl, hr]

theorem run_congr (he : ∀ u ∈ (run L h query w).calls, query u = other u) :
    run L h query w = run L h other w := by
  simp only [run] at he
  have hd := descend_congr L h query w other n (leaves n)
    (fun u hu => he u (List.mem_append_left _ hu))
  have hz := he ((descend L h query w n (leaves n)).root.full .identity)
    (List.mem_append_right _ (by simp))
  have hv := he ((leaves n).full .square) (List.mem_append_right _ (by simp))
  simp only [run, ← hd, hz, hv]

end WalshSigns.Scan.Blocks
