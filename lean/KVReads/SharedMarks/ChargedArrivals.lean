module

public import KVReads.SharedMarks.ChargedBirthHandle

/-!
# Causal installation of a mark handle

The retained list of the preceding completed band determines which rows
already have handles. A row newly retained at a completed band has that
band as its first-entry index. No claim is made about the unfunded trigger.
-/

@[expose] public section

open MeasureTheory Set

namespace KVReads.SharedMarks.ChargedSeedCall

open ChargedReader ChargedBF16Call ChargedDiscovery ChargedRunCost ChargedGapLaw

noncomputable section

variable {H κ : Type*} [Fintype H] {n d k : ℕ}

def PaidArrivals (born : Fin (k+1) → Fin n → Prop) :
    List ℕ → Run (Fin (k+1)) (Reply H κ n) → Prop
  | _, .finished | _, .overrun .. => True
  | old, .completed j paid _ tail =>
    (retained n old ⊆ retained n paid) ∧
      (∀ i ∈ retained n paid, i ∉ retained n old → born j i) ∧ PaidArrivals born paid tail

private def priorAt (p : Parameters H) (z : Seeds p n k) (offset : ℕ) (i : Fin n) : Prop :=
  ∃ j : Fin (k+1), j.val < offset ∧ assembled p n k z i ≤ levelCut p n k j

private theorem arrivals_of_complete_lists (p : Parameters H) (z : Seeds p n k)
    (ha : GapAgrees 0 (cutoffs p n k) z.1 (assembled p n k z))
    (r : Run (Fin (k+1)) (Reply H κ n)) (offset : ℕ) (old : List ℕ)
    (hprior : ∀ i, i ∈ retained n old ↔ priorAt p z offset i)
    (hindices : ∀ t (ht : t < (checkedLevels r).length), (checkedLevels r)[t].val = offset+t)
    (hpaid : r.AllPaid (fun j paid => paid = (List.range' 0 n).filter (tapeEnvelope p (assembled p n k z) j))) :
    PaidArrivals (fun j i => z.1 ∈ entered p k j i) old r := by
  induction r generalizing offset old with
  | finished | overrun => trivial
  | completed j paid reply tail ih =>
    obtain ⟨rfl, htail⟩ := hpaid
    let paid := (List.range' 0 n).filter (tapeEnvelope p (assembled p n k z) j)
    have hv : j.val = offset := by
      simpa only [checkedLevels, List.getElem_cons_zero, Nat.add_zero] using
        hindices 0 (by simp [checkedLevels])
    have him (i : Fin n) : i ∈ retained n paid ↔ assembled p n k z i ≤ levelCut p n k j := by
      have hr : i.val ∈ List.range' 0 n := List.mem_range'.2 ⟨i.val, i.isLt, by simp⟩
      simp only [paid, mem_retained, List.mem_filter, hr, true_and, tapeEnvelope, tapeHit_fin]
    change retained n old ⊆ retained n paid ∧
      (∀ i ∈ retained n paid, i ∉ retained n old → z.1 ∈ entered p k j i) ∧ _
    constructor
    · intro i hi
      obtain ⟨l,hl,hu⟩ := (hprior i).1 hi
      exact (him i).2 (hu.trans (levelCut_mono p n k (show l ≤ j from by
        change l.val ≤ j.val
        omega)))
    · constructor
      · intro i hi hnot
        refine (entered_iff_first p k z ha j i).2 ⟨(him i).1 hi, ?_⟩
        intro l hl hu
        exact hnot ((hprior i).2 ⟨l, by
          change l.val < j.val at hl
          omega, hu⟩)
      · refine ih (offset+1) paid ?_ ?_ htail
        · intro i
          rw [him i]
          constructor
          · intro hu
            exact ⟨j, by omega, hu⟩
          · rintro ⟨l,hl,hu⟩
            exact hu.trans (levelCut_mono p n k (show l ≤ j from by
              change l.val ≤ j.val
              omega))
        · intro t ht
          have hnext := hindices (t+1) (by simp [checkedLevels, ht])
          simpa only [checkedLevels, List.getElem_cons_succ, Nat.add_assoc,
            Nat.add_comm 1 t] using hnext

omit [Fintype H] in
private theorem prefix_fin_indices (r : Run (Fin (k+1)) (Reply H κ n))
    (hp : (checkedLevels r).IsPrefix (List.finRange (k+1))) :
    ∀ t (ht : t < (checkedLevels r).length), (checkedLevels r)[t].val = 0+t := by
  intro t ht
  rw [hp.getElem ht]
  simp

variable [Nonempty H] [DecidableEq H]

theorem live_arrivals (input : Data H κ n d) (δ₀ : ℚ) (k : ℕ) :
    let p := input.prepare δ₀
    ∀ᵐ z ∂seedMeasure p n k, PaidArrivals (fun j i => z.1 ∈ entered p k j i) []
      (liveTrace input δ₀ k z) := by
  let p := input.prepare δ₀
  filter_upwards [freshRun_eq_full p k (fun z => control p input.value
    (completeTest p input.weight (assembled p n k z))) (initial n),
    almostSure_gapAgrees n (cutoffs p n k) (valid_cutoffs p n k)] with z hrun hgap
  have hpaid : (liveTrace input δ₀ k z).AllPaid (fun j paid => paid =
      (List.range' 0 n).filter (tapeEnvelope p (assembled p n k z) j)) := by
    unfold liveTrace
    rw [hrun]
    exact full_paid ..
  have hpre : (checkedLevels (liveTrace input δ₀ k z)).IsPrefix (List.finRange (k+1)) := by
    unfold liveTrace
    rw [hrun]
    exact completed_prefix ..
  exact arrivals_of_complete_lists p z hgap _ 0 [] (by simp [priorAt])
    (prefix_fin_indices _ hpre) hpaid

end
end KVReads.SharedMarks.ChargedSeedCall
