module

public import KVReads.RefineKV.Switching.Witness
public import KVReads.RefineKV.Switching.Policy
public import KVReads.RefineKV.Switching.Ledger

/-! The charged-byte separation for the concrete BF16 decoy quartet. -/

@[expose] public section

namespace KVReads.RefineKV.Switching

open Feedback (mean onGrid rawBytes)

theorem adaptive_first_certified_stop (w : Fin 4) (k : ℕ) :
    passes w (openingPrefix (adaptiveOrder w) k) ↔ 219 ≤ k :=
  (passes_iff ..).trans (adaptive_first_stop w k)

theorem adaptive_first_certified_grid_stop (w : Fin 4) {k : ℕ} (hk : onGrid k) :
    passes w (openingPrefix (adaptiveOrder w) k) ↔ 224 ≤ k :=
  (passes_iff ..).trans (adaptive_first_grid_stop w hk)

theorem refresh_sound (w : Fin 4) (h : Fin 6) :
    ‖denseOutput (cachePage w h) 1 (0 : Feedback.Value) -
      mixedOutput (cachePage w h) (openingPrefix (adaptiveOrder w) 224)
        1 (0 : Feedback.Value)‖ ≤ 1 / 20 :=
  concrete_sound w _ ((passes_iff ..).mpr (adaptive_grid_enough w)) h

theorem optimal_fixed_stops (w : Fin 4) (k : ℕ) :
    passes w (openingPrefix serveInTurn k) ↔ firstPass w ≤ k :=
  (passes_iff ..).trans (serveInTurn_enough_iff w k)

theorem optimal_fixed_grid_stops (w : Fin 4) {k : ℕ} (hk : onGrid k) :
    passes w (openingPrefix serveInTurn k) ↔ gridPass w ≤ k :=
  (passes_iff ..).trans (serveInTurn_grid_iff w hk)

theorem certified_switch_stop_lower {orders : ListId → PageOrder} (ho : InitialLists orders)
    {w : Fin 4} {S : Finset PageId} (hs : Reachable orders S) (hp : passes w S) :
    315 ≤ S.card :=
  initialSwitch_stop_lower ho hs ((passes_iff ..).mp hp)

theorem certified_switch_attains {orders : ListId → PageOrder} (ho : InitialLists orders)
    (w : Fin 4) : ∃ S, Reachable orders S ∧ passes w S ∧ S.card = 315 := by
  obtain ⟨h, hl⟩ := exists_light w
  obtain ⟨hr, hp, hc⟩ := initialSwitch_attains ho w h hl
  exact ⟨_, hr, (passes_iff ..).mpr hp, hc⟩

/-- The fixed reader chooses its permutation from the initial observation.
It may choose a different successful stopping count in each world. The
switching lower bound allows any path reaching a passing set in each world. -/
theorem feedback_separation {orders : ListId → PageOrder} (ho : InitialLists orders)
    (S : Fin 4 → Finset PageId) (policy : Observation → PageOrder) (K : Fin 4 → ℕ)
    (hs : ∀ w, Reachable orders (S w) ∧ passes w (S w))
    (hf : ∀ w, passes w (openingPrefix (policy (observations w)) (K w))) :
    (∀ w, refreshBytes 224 + 336016 ≤ rawBytes (S w).card) ∧
      (refreshBytes 224 : ℚ) + 213136 ≤ mean (rawBytes ∘ K) := by
  refine ⟨fun w => raw_switch_gap (certified_switch_stop_lower ho (hs w).1 (hs w).2), ?_⟩
  apply raw_fixed_gap (policy (observations 0)) K
  intro w
  apply (passes_iff ..).mp
  rw [← congrArg policy (observations_eq w 0)]
  exact hf w

end KVReads.RefineKV.Switching
