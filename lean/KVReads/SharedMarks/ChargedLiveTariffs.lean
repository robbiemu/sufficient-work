module

public import KVReads.SharedMarks.ChargedLiveTariffTrace
public import KVReads.SharedMarks.ChargedInstalledTariffs
public import KVReads.SharedMarks.ChargedOperational

/-! Funded address and state visits of the constant-format reader. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedSeedCall

open KVReads.Moments.Parity (FiniteBF16)
open ChargedAccuracy ChargedBF16Call ChargedReader ChargedDiscovery ChargedGapLaw ChargedBits
open ChargedGrid ChargedLevelArithmetic ChargedFixedTariffs ChargedPayloadWork

noncomputable section

def fixedStructure (H κ : Type*) [Fintype H] [Fintype κ] (d k : ℕ) (δ : ℚ) (K₀ : ℕ) : Structure :=
  ⟨d,Fintype.card H,Fintype.card κ,k+1,K₀,NatRatio.ofRat accuracyRadius,
    NatRatio.ofRat (δ/(Fintype.card H*(k+1:ℕ)))⟩

variable {H κ : Type*} [Fintype H] [Nonempty H] [DecidableEq H] [Fintype κ] {n d k : ℕ}

def liveVisits (input : Data H κ n d) (δ : ℚ) (k : ℕ) (z : Seeds (input.prepare δ) n k) :
    List (Visit (Fin (k+1)) (State H n) (Reply H κ n)) :=
  let p := input.prepare δ
  visits n (addressCap (n+1) (target p k))
    (freshDraw (fun j => (survival (n+1) (target p k) k j : ℝ)) (fun j => z.1 (cutoffIndex p n k j)))
    (control p input.value (completeTest p input.weight (assembled p n k z))) (List.finRange (k+1)) (initial n) []

omit [Fintype κ] in
theorem liveVisits_replay (input : Data H κ n d) (δ : ℚ) (k : ℕ) (z : Seeds (input.prepare δ) n k) :
    replayVisits (liveVisits input δ k z) = liveTrace input δ k z := replayVisits_stream ..

omit [Fintype κ] in
theorem liveVisits_funded (input : Data H κ n d) (δ : ℚ) (k : ℕ) (z : Seeds (input.prepare δ) n k) :
    let A := addressCap (n+1) (target (input.prepare δ) k)
    let vs := liveVisits input δ k z
    vs.length≤k+1 ∧ ∀ v∈vs, v.state.cachedValues ⊆ retained n v.old ∧ v.old.length≤A ∧
      v.ranks.length≤A+1 ∧ v.paid.length≤A := by
  let p := input.prepare δ
  let t := completeTest p input.weight (assembled p n k z) (k:=k)
  let I := fun (s : State H n) (old : List ℕ) => s.cachedValues ⊆ retained n old
  have hs (s : State H n) (l : Fin (k+1)) (old bought : List ℕ) (next : State H n)
      (h : I s old) (hnext : (control p input.value t s l (old.merge bought (·≤·))).2=some next) :
      I next (old.merge bought (·≤·)) := by
    let paid := old.merge bought (·≤·)
    obtain ⟨_,hnew,hstate⟩ := ChargedValueReads.control_purchases p input.value t s l paid
    have hs' : s.cachedValues ⊆ retained n paid := by
      intro i hi
      rw [mem_retained]
      exact List.mem_merge.mpr (.inl ((mem_retained old i).mp (h hi)))
    change next.cachedValues ⊆ retained n paid
    rw [hstate next hnext]
    exact Finset.union_subset hs' hnew
  have h := visits_funded n (addressCap (n+1) (target p k))
    (freshDraw (fun j => (survival (n+1) (target p k) k j : ℝ)) (fun j => z.1 (cutoffIndex p n k j)))
    (control p input.value t) I hs (List.finRange (k+1)) (initial n) [] (by simp [I,initial]) (by simp)
  exact ⟨by simpa [liveVisits,p,t] using h.1,h.2⟩

/-- Only heads whose first issue is the dense fallback traverse every row. -/
def denseFor {L : Type*} (h : H) : Run L (Reply H κ n) → Bool
  | .finished => false
  | .overrun .. => true
  | .completed _ _ r rest => if (r.issued h).isSome then false else denseFor h rest

omit [Fintype H] [Nonempty H] [DecidableEq H] [Fintype κ] in
theorem denseFor_output {L : Type*} (dense : H → κ → ChargedWords.Word)
    (h : H) (run : Run L (Reply H κ n)) (hu : denseFor h run = true) :
    output dense h run=some (dense h) := by
  induction run with
  | finished => simp [denseFor] at hu
  | overrun => rfl
  | completed j paid reply tail ih =>
    cases he : reply.issued h with
    | none => exact (show output dense h (.completed j paid reply tail) = output dense h tail by simp [output,he]).trans (ih (by simpa [denseFor,he] using hu))
    | some word => simp [denseFor,he] at hu

def visibleRows (n : ℕ) : List (Option (Fin n)) := hitRows (List.finRange n)

theorem visibleRows_spec (n : ℕ) : (visibleRows n).Nodup ∧
    (∀ i, i ∈ visibleRows n) ∧ (visibleRows n).length=n+1 := by
  refine ⟨by simp [visibleRows, hitRows, (List.nodup_finRange n).map (Option.some_injective _)], ?_,
    by simp [visibleRows, hitRows]⟩
  rintro (_|i) <;> simp [visibleRows, hitRows]

end
end KVReads.SharedMarks.ChargedSeedCall
