module

public import KVReads.SharedMarks.ChargedLiveCall
public import KVReads.SharedMarks.ChargedGrowth
public import KVReads.SharedMarks.ChargedBitsMachine
public import KVReads.SharedMarks.ChargedCachedMarks

/-! Paid mark-comparison requests on a funded trace. -/

@[expose] public section

open MeasureTheory Set

namespace KVReads.SharedMarks.ChargedSeedCall

open ChargedDiscovery ChargedBF16Call ChargedReader ChargedGapLaw ChargedAccuracy
open ChargedGrid ChargedRunCost

noncomputable section

variable {Level State ReplyType H κ : Type*} {n d k : ℕ}

def checkedLevels : Run Level ReplyType → List Level
  | .finished | .overrun .. => []
  | .completed l _ _ tail => l :: checkedLevels tail

private theorem full_levels_sublist (n cap : ℕ) (hit : Level → ℕ → Bool)
    (ctl : PaidControl Level State ReplyType) (levels : List Level) (state : State) (prior : ℕ → Bool) :
    List.Sublist (checkedLevels (runFull n cap hit ctl levels state prior)) levels := by
  induction levels generalizing state prior with
  | nil => simp [runFull, checkedLevels]
  | cons j levels ih =>
    simp only [runFull]
    split
    · exact List.nil_sublist _
    · simp only [checkedLevels]
      split
      · exact (List.nil_sublist _).cons_cons _
      · exact (ih _ _).cons_cons _

/-- A row keeps its local stream; only active heads request its comparison
at a completed level. The unfinished band does not request comparisons. -/
def rowChecks (i : Fin n) : Run (Fin (k+1)) (Reply H κ n) → List (H × Fin (k+1))
  | .finished | .overrun .. => []
  | .completed j paid reply tail =>
    (if i ∈ retained n paid then reply.checked.toList.map (fun h => (h,j)) else []) ++ rowChecks i tail

theorem rowChecks_level (i : Fin n) (run : Run (Fin (k+1)) (Reply H κ n)) {q : H × Fin (k+1)}
    (h : q ∈ rowChecks i run) : q.2 ∈ checkedLevels run := by
  induction run with
  | finished | overrun => simp [rowChecks] at h
  | completed j paid reply tail ih =>
    simp only [rowChecks, checkedLevels, List.mem_append, List.mem_cons] at h ⊢
    rcases h with h | h
    · split at h
      · obtain ⟨a, _, rfl⟩ := List.mem_map.mp h
        exact Or.inl rfl
      · simp at h
    · exact Or.inr (ih h)

theorem rowChecks_nodup (i : Fin n) (run : Run (Fin (k+1)) (Reply H κ n))
    (h : (checkedLevels run).Nodup) : (rowChecks i run).Nodup := by
  induction run with
  | finished | overrun => simp [rowChecks]
  | completed j paid reply tail ih =>
    simp only [checkedLevels, List.nodup_cons] at h
    by_cases hpaid : i ∈ retained n paid
    · simp only [rowChecks, ite_eq_left hpaid]
      apply List.nodup_append.mpr
      have hinj : Function.Injective (fun a : H => (a,j)) := by
        intro a b he
        exact congrArg Prod.fst he
      refine ⟨reply.checked.nodup_toList.map hinj, ih h.2, ?_⟩
      intro q hq x hx he
      obtain ⟨a, _, rfl⟩ := List.mem_map.mp hq
      subst x
      exact h.1 (rowChecks_level i tail (q := (a,j)) hx)
    · simpa only [rowChecks, ite_eq_right hpaid, List.nil_append] using ih h.2

/-- A requested comparison implies that the envelope included this row by
that level. This is the input needed to look up its first-band mark. -/
theorem rowChecks_eligible {p : Parameters H} [Fintype H] (u : Fin n → ℝ) (i : Fin n)
    (run : Run (Fin (k+1)) (Reply H κ n))
    (hp : run.AllPaid (fun j paid => paid = (List.range' 0 n).filter (tapeEnvelope p u j)))
    (q : H × Fin (k+1)) (hq : q ∈ rowChecks i run) : u i ≤ levelCut p n k q.2 := by
  induction run with
  | finished | overrun => simp [rowChecks] at hq
  | completed j paid reply tail ih =>
    obtain ⟨rfl, htail⟩ := hp
    simp only [rowChecks, List.mem_append] at hq
    rcases hq with hq | hq
    · split at hq
      · rename_i h
        obtain ⟨a, _, rfl⟩ := List.mem_map.mp hq
        have hm := (List.mem_filter.mp ((mem_retained _ i).mp h)).2
        exact (tapeHit_fin u (levelCut p n k j) i).mp hm
      · simp at hq
    · exact ih htail hq

variable [Fintype H] [Nonempty H] [DecidableEq H]

theorem live_checkedLevels_nodup (input : Data H κ n d) (δ₀ : ℚ) (k : ℕ) :
    let p := input.prepare δ₀
    ∀ᵐ z ∂seedMeasure p n k, (checkedLevels (liveTrace input δ₀ k z)).Nodup := by
  dsimp only
  filter_upwards [freshRun_eq_full (input.prepare δ₀) k
    (fun z => control (input.prepare δ₀) input.value
      (completeTest (input.prepare δ₀) input.weight (assembled (input.prepare δ₀) n k z))) (initial n)] with z hz
  unfold liveTrace
  rw [hz]
  exact List.Sublist.nodup (full_levels_sublist _ _ _ _ _ _ _) (List.nodup_finRange _)

theorem live_rowChecks_entered (input : Data H κ n d) (δ₀ : ℚ) (k : ℕ) :
    let p := input.prepare δ₀
    ∀ᵐ z ∂seedMeasure p n k, ∀ i : Fin n, ∀ q ∈ rowChecks i (liveTrace input δ₀ k z),
      ∃ j, z.1 ∈ entered p k j i := by
  let p := input.prepare δ₀
  filter_upwards [freshRun_eq_full p k (fun z => control p input.value
    (completeTest p input.weight (assembled p n k z))) (initial n),
    almostSure_gapAgrees n (cutoffs p n k) (valid_cutoffs p n k)] with z hz hag
  intro i q hq
  apply (entered_final p k z hag i).2
  have hpaid : (liveTrace input δ₀ k z).AllPaid (fun j paid =>
      paid = (List.range' 0 n).filter (tapeEnvelope p (assembled p n k z) j)) := by
    unfold liveTrace
    rw [hz]
    exact full_paid _ _ _ _ _ _ _
  have hh := rowChecks_eligible (assembled p n k z) i _ hpaid q hq
  exact hh.trans ((levelCut_mono p n k (Fin.le_last q.2)).trans_eq (dyadicCutoff_last _ _ _))

end
end KVReads.SharedMarks.ChargedSeedCall
