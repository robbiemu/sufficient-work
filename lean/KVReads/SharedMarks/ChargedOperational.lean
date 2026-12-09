module

public import KVReads.SharedMarks.ChargedArrivalRun
public import KVReads.SharedMarks.ChargedBitsOnlineRows

/-!
# The online reader from fair bits

The executable receives separate gap and local bit sources. It buys ranks
before installing mark handles and updates the controller with the paid
integer test results. On a sufficiently large finite precision budget
this execution returns precisely the funded trace used by the proof.
-/

@[expose] public section

open MeasureTheory Set

namespace KVReads.SharedMarks.ChargedSeedCall

open ChargedBF16Call ChargedReader ChargedBits ChargedDiscovery ChargedGrid ChargedLevelArithmetic

variable {H κ : Type*} [Fintype H] [Nonempty H] [DecidableEq H] {n d : ℕ}

/-- The outer option controls finite precision in the bit machine. The inner
none is the immediate dense dispatch and performs no sparse requests. -/
def bitPaidTrace (input : Data H κ n d) (δ₀ : ℚ) (k : ℕ) (order : List H) (gf mf : ℕ)
    (gapBits : Fin (k+1) → Fin (n+1) → ℕ → Bool)
    (localBits : Fin (k+1) → Fin n → ℕ → Bool) :
    Option (Option (Run (Fin (k+1)) (Reply H κ n))) :=
  let p := input.prepare δ₀
  if n+1 < target p k then some none
  else (bitRun p n k gf gapBits
    (onlineControl input p order localBits mf) (OnlineState.initial H n k)).map
      (fun result => some result.1)

theorem ae_bitPaidTrace (input : Data H κ n d) (δ₀ : ℚ) (k : ℕ)
    (order : List H) (allHeads : ∀ h, h ∈ order) (hd : 0 < d) (hvalid : input.headerValid) :
    let p := input.prepare δ₀
    ∀ᵐ z ∂seedMeasure p n k, ∃ gBound mBound, ∀ gf ≥ gBound, ∀ mf ≥ mBound,
      bitPaidTrace input δ₀ k order gf mf (seedGapBits p n k z) (seedLocalBits p k z) =
        some (paidSparseTrace input δ₀ k z) := by
  let p := input.prepare δ₀
  have hB (h : H) : 1 ≤ p.upper h := by exact_mod_cast (input.envelopes δ₀ hd hvalid h).upper_ref
  filter_upwards [ae_bitRun_eq (State := State H n) (Reply := Reply H κ n) p n k,
    ae_onlineReady input p k hd hB, live_arrivals input δ₀ k] with z hgap hready harr
  obtain ⟨gBound,hgap⟩ := hgap
  obtain ⟨bound,hready⟩ := hready
  let mBound := Finset.univ.sup (fun t : Fin n × Fin (k+1) => bound t.1 t.2)
  refine ⟨gBound, mBound, fun gf hgf mf hmf => ?_⟩
  by_cases hn : n+1 < target (input.prepare δ₀) k
  · simp only [bitPaidTrace, paidSparseTrace, ite_eq_left hn]
  · let gbits := seedGapBits p n k z
    let lbits := seedLocalBits p k z
    let ctl : PaidControl (Fin (k+1)) (State H n) (Reply H κ n) :=
      control p input.value (completeTest p input.weight (assembled p n k z))
    let initial := OnlineState.initial H n k
    let run := freshRun p k z ctl initial.core
    let online := onlineControl input p order lbits mf
    let er := OnlineState.core (H := H) (n := n) (k := k)
    let draw (j : Fin (k+1)) (_ : List ℕ) (serial m : ℕ) :=
      if hs : serial < n+1 then
        readGap (survival (n+1) (target p k) k j) (n+1) m (gbits j ⟨serial,hs⟩) gf
      else none
    let cap := addressCap (n+1) (target p k)
    let levels := List.finRange (k+1)
    have hm : ∀ i birth, bound i birth ≤ mf := fun i birth =>
      (Finset.le_sup (f := fun t : Fin n × Fin (k+1) => bound t.1 t.2)
        (Finset.mem_univ (i,birth))).trans hmf
    have hs : tryRun n cap draw (fun s j rows => some (ctl s j rows)) levels (er initial) [] =
        some (run.1, run.2) := hgap gf hgf ctl initial.core
    have hc := controlsAgree_of_arrivals cap draw er ctl online (fun j i => z.1 ∈ entered p k j i)
      (fun rows st => HandlesValid p k z bound rows st)
      (fun st old paid j hs hb => onlineControl_step input p k z bound hready hd hB order allHeads
        mf hm st j old paid hs hb)
      levels initial [] run.1 run.2 (initialHandlesValid p k z bound) hs harr
    have hr : bitRun p n k gf gbits online initial = some run :=
      (tryRun_erase n cap draw er ctl online levels initial [] hc).trans hs
    simp only [bitPaidTrace, paidSparseTrace, ite_eq_right hn]
    change (bitRun p n k gf gbits online initial).map _ = some (some (liveTrace input δ₀ k z))
    rw [hr]
    rfl

def bitOutput (input : Data H κ n d) (δ₀ : ℚ) (k : ℕ) (order : List H) (gf mf : ℕ)
    (gapBits : Fin (k+1) → Fin (n+1) → ℕ → Bool)
    (localBits : Fin (k+1) → Fin n → ℕ → Bool) (h : H) :
    Option (κ → ChargedWords.Word) :=
  (bitPaidTrace input δ₀ k order gf mf gapBits localBits).bind fun out =>
    match out with
    | none => some (denseOutput input.denseApprox input.value h)
    | some trace => output (denseOutput input.denseApprox input.value) h trace

theorem ae_bitOutput (input : Data H κ n d) (δ₀ : ℚ) (k : ℕ)
    (order : List H) (allHeads : ∀ h, h ∈ order) (hd : 0 < d) (hvalid : input.headerValid) :
    let p := input.prepare δ₀
    ∀ᵐ z ∂seedMeasure p n k, ∃ gBound mBound, ∀ gf ≥ gBound, ∀ mf ≥ mBound, ∀ h,
      bitOutput input δ₀ k order gf mf (seedGapBits p n k z) (seedLocalBits p k z) h =
        liveOutput input δ₀ k z h := by
  filter_upwards [ae_bitPaidTrace input δ₀ k order allHeads hd hvalid] with z hz
  obtain ⟨g,m,h⟩ := hz
  refine ⟨g,m,fun gf hg mf hm head => ?_⟩
  unfold bitOutput
  rw [h gf hg mf hm]
  by_cases hn : n+1 < target (input.prepare δ₀) k
  · simp [paidSparseTrace, liveOutput, hn]
  · simp [paidSparseTrace, liveOutput, hn]

end KVReads.SharedMarks.ChargedSeedCall
