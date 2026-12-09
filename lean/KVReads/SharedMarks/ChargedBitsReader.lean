module

public import KVReads.SharedMarks.ChargedBitsRun
public import KVReads.SharedMarks.ChargedSeedCall
public import KVReads.SharedMarks.ChargedGapAgreement

/-! The actual funded stream and its complete reference on the common random source. -/

@[expose] public section

open MeasureTheory

namespace KVReads.SharedMarks.ChargedSeedCall

open ChargedBits ChargedDiscovery ChargedGapLaw ChargedReader ChargedLevelArithmetic ChargedGrid

noncomputable section

variable {H κ State Reply : Type*} [Fintype H] {n : ℕ}

/-- Each reached gap queries its own uniform at the current original level and
serial number. Row purchases, cap, and paid controller use the common stream. -/
def freshRun (p : Parameters H) (k : ℕ) (z : Seeds p n k)
    (ctl : PaidControl (Fin (k+1)) State Reply) (state : State) :
    Run (Fin (k+1)) Reply × ℕ :=
  runStream n (addressCap (n+1) (target p k))
    (freshDraw (fun j => (survival (n+1) (target p k) k j : ℝ))
      (fun j => z.1 (cutoffIndex p n k j)))
    ctl (List.finRange (k+1)) state []

/-- Even a controller using the source to answer its paid tests sees the same
transcript when its envelope lists are projected from the assembled tape. -/
theorem freshRun_eq_full (p : Parameters H) (k : ℕ)
    (ctl : Seeds p n k → PaidControl (Fin (k+1)) State Reply) (state : State) :
    ∀ᵐ z ∂seedMeasure p n k,
      (freshRun p k z (ctl z) state).1 = runFull n (addressCap (n+1) (target p k))
        (tapeEnvelope p (assembled p n k z)) (ctl z) (List.finRange (k+1)) state (fun _ => false) := by
  filter_upwards [almostSure_gapAgrees n (cutoffs p n k) (valid_cutoffs p n k)] with z hz
  let u := assembled p n k z
  let cut := levelCut p n k
  let seeds := gridSeeds cut z.1
  have ha : GapAgrees 0 ((List.finRange (k+1)).map cut) (along cut seeds (List.finRange (k+1))) u := by
    exact Eq.mpr (congrArg (fun g : GapSeeds n ((List.finRange (k+1)).map cut) =>
      GapAgrees 0 ((List.finRange (k+1)).map cut) g u) (along_gridSeeds cut z.1)) hz
  exact fresh_run_eq n _ _ cut seeds (tapeEnvelope p u) u (fun j i => ChargedRunCost.tapeHit_fin u (cut j) i)
    (ctl z) (List.finRange (k+1)) state (grid_rates _ _ _) (tapeEnvelope_nested p u) ha

/-- In particular all returned keys, checks, values and words of the actual
fresh inverse draws agree almost surely with the already analysed controller. -/
theorem freshRun_eq_coupled [DecidableEq H] (p : Parameters H)
    (v : Option (Fin n) → κ → KVReads.Moments.Parity.FiniteBF16)
    (w : H → Fin n → ℝ) (k : ℕ) :
    ∀ᵐ z ∂seedMeasure p n k,
      (freshRun p k z (control p v (completeTest p w (assembled p n k z))) (initial n)).1 =
        (coupledRun p v w (assembled p n k z) k).1 := by
  filter_upwards [freshRun_eq_full p k
    (fun z => control p v (completeTest p w (assembled p n k z))) (initial n)] with z hz
  exact hz.trans (coupledRun_eq _ _ _ _ _).symm

end
end KVReads.SharedMarks.ChargedSeedCall
