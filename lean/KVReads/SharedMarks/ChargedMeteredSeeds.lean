module

public import KVReads.SharedMarks.ChargedMeteredRun

/-! Connect the executed gap requests, with their returned fees, to the
finite schedule used in the independent-seed cost argument. -/

@[expose] public section

open MeasureTheory Set
open scoped ENNReal

namespace KVReads.SharedMarks.ChargedSeedCall

open ChargedBits ChargedDiscovery ChargedReader ChargedLevelArithmetic ChargedRefinement

noncomputable section

variable {H State Reply : Type} [Fintype H]

def gapDraw (p : Parameters H) (n k : ℕ) (z : Seeds p n k) :
    Fin (k+1) → List ℕ → ℕ → ℕ → ℕ :=
  freshDraw (fun j => (survival (n+1) (target p k) k j : ℝ))
    (fun j => z.1 (cutoffIndex p n k j))

theorem ae_meteredDraw (p : Parameters H) (n k : ℕ) :
    ∀ᵐ z ∂seedMeasure p n k, (∀ j (i : Fin (n+1)), z.1 (cutoffIndex p n k j) i ∈ Ioc (0:ℝ) 1) ∧
      ∃ bound, ∀ g ≥ bound, ∀ j old i, i < n+1 → ∀ m ≤ n,
        (meteredDraw n (target p k) k g (seedGapBits p n k z) j old i m).map Prod.fst =
          some (gapDraw p n k z j old i m) := by
  let q := survival (n+1) (target p k) k
  have hall : ∀ᵐ z ∂seedMeasure p n k, ∀ j (i m : Fin (n+1)),
      let w := z.1 (cutoffIndex p n k j) i
      w ∈ Ioc (0:ℝ) 1 ∧ ∃ f, ∀ g ≥ f,
        readGap (q j) (n+1) m.val (uniformBit w) g = some (inverse (q j) w m.val) := by
    apply ae_all_iff.2
    intro j
    apply ae_all_iff.2
    intro i
    apply ae_all_iff.2
    intro m
    have hq := survival_valid (n+1) (target p k) k j
    exact (evalGap_preserving p n k j i).quasiMeasurePreserving.ae
      (ae_readGap hq.1 hq.2 m.isLt.le)
  filter_upwards [hall] with z hz
  refine ⟨fun j i => (hz j i 0).1, ?_⟩
  choose f hf using fun j i m => (hz j i m).2
  let upper := Finset.univ.sup fun t : Fin (k+1) × Fin (n+1) × Fin (n+1) => f t.1 t.2.1 t.2.2
  refine ⟨upper,fun gf hgf j old serial hs m hm => ?_⟩
  let i : Fin (n+1) := ⟨serial,hs⟩
  let a : Fin (n+1) := ⟨m,by omega⟩
  have hmax : f j i a ≤ upper := Finset.le_sup (f := fun t : Fin (k+1) × Fin (n+1) × Fin (n+1) =>
    f t.1 t.2.1 t.2.2) (Finset.mem_univ (j,i,a))
  have hseed := (hz j i a).1
  have hout := hf j i a gf (hmax.trans hgf)
  rw [meteredDraw_projection, dite_eq_left hs]
  dsimp only [i] at hseed
  simpa only [gapDraw, hs, ↓reduceDIte, freshDraw, tapeAt, unitSeed, hseed, ↓reduceIte,
    seedGapBits, q, i, a] using hout

set_option maxHeartbeats 800000 in
theorem meteredGapBill_le (p : Parameters H) (n k fuel : ℕ) (z : Seeds p n k)
    (ctl : PaidControl (Fin (k+1)) State Reply) (st : State) (attempts : List (GapAttempt (Fin (k+1))))
    (hseed : ∀ j (i : Fin (n+1)), z.1 (cutoffIndex p n k j) i ∈ Ioc (0:ℝ) 1)
    (hslots : attempts.map GapAttempt.slot =
      runRequests n (ChargedGrid.addressCap (n+1) (target p k)) (gapDraw p n k z)
        ctl (List.finRange (k+1)) st [])
    (hfees : ∀ a ∈ attempts, ∃ xs, meteredDraw n (target p k) k fuel (seedGapBits p n k z)
      a.level xs a.serial a.remaining = some (a.gap,a.fee)) :
    ((attempts.map GapAttempt.fee).sum : ℝ≥0∞) ≤ freshGapCharge p n k z ctl st := by
  let s (r : Fin (k+1) × ℕ × ℕ) :=
    bitGapCharge (n+1) (target p k) k r.1 r.2.2 (tapeAt (z.1 (cutoffIndex p n k r.1)) r.2.1)
  have hpoint (a : GapAttempt (Fin (k+1))) (ha : a ∈ attempts) : (a.fee : ℝ≥0∞) ≤ s a.slot := by
    obtain ⟨xs,hx⟩ := hfees a ha
    unfold meteredDraw at hx
    split at hx
    next hs =>
      let i : Fin (n+1) := ⟨a.serial, hs⟩
      have hi := hseed a.level i
      dsimp only [seedGapBits] at hx
      have hcost := readMeteredGap_cost (n+1) (target p k) k a.level a.remaining fuel
        (z.1 (cutoffIndex p n k a.level) i) hi (gap := a.gap) (fee := a.fee) hx
      dsimp only [i] at hi
      simpa only [s,GapAttempt.slot,tapeAt,hs,↓reduceDIte,unitSeed,hi,↓reduceIte,i] using hcost
    next => contradiction
  rw [Nat.cast_list_sum, List.map_map]
  refine (List.sum_le_sum (g := s ∘ GapAttempt.slot) hpoint).trans_eq ?_
  rw [← List.map_map, hslots]
  rfl

end
end KVReads.SharedMarks.ChargedSeedCall
