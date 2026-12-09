module

public import KVReads.SharedMarks.Adaptive
public import KVReads.SharedMarks.ConditionalLaw

/-! On a finite uniform tape, conditioning on the complete adaptive transcript
fixes each paid word and leaves independent upper-band words at the other rows.
The next address pattern and the words conditional on that pattern have exact
product laws, also for a request chosen from the observed history. -/

@[expose] public section

namespace KVReads.SharedMarks

variable {Row Region Reply : Type*} {M : ℕ}

/-- A right-endpoint tape starts with every row unpaid at the zero cutoff. -/
theorem rightEndpoint_zero_view (region : Row → Region) (tape : Row → Fin M) :
    paidView (fun u : Fin M => u.val + 1) region tape (fun _ => 0) = fun _ => none := by
  funext i
  exact (paidView_eq_none_iff _ _ _ _ i).mpr (Nat.zero_lt_succ _)

/-- The adaptive band reader on positive word levels `1, …, M`. -/
abbrev finiteTrace (region : Row → Region) (control : Controller Row Region (Fin M) ℕ Reply)
    (s : Region → ℕ) (n : ℕ) (tape : Row → Fin M) :=
  bandTrace (fun u => u.val + 1) region tape control s n

/-- The Boolean pattern emitted by a raise on a particular finite tape. -/
def finiteBandMask (region : Row → Region) (s t : Region → ℕ)
    (tape : Row → Fin M) (i : Row) : Bool :=
  (bandView (fun u => u.val + 1) region tape s t i).isSome

theorem newlyHit_iff_bandMask (region : Row → Region) (s t : Region → ℕ)
    (u : Row → Fin M) (i : Row) :
    NewlyHit (t (region i)) (paidView (fun x => x.val + 1) region u s i) (u i) ↔
      finiteBandMask region s t u i = true := by
  rw [NewlyHit, paidView_eq_none_iff]
  by_cases h : s (region i) < (u i).val + 1 ∧ (u i).val + 1 ≤ t (region i) <;>
    simp [finiteBandMask, bandView, h]

variable (region : Row → Region) (control : Controller Row Region (Fin M) ℕ Reply)
    (hmono : MonotoneController control) (s : Region → ℕ) (n : ℕ) (tape : Row → Fin M)

local notation "traceOf" => finiteTrace region control s n
local notation "finalCut" => Snapshot.cut (Transcript.last (traceOf tape))
local notation "paidWords" => Snapshot.seen (Transcript.last (traceOf tape))

include hmono

/-- Pointwise compatibility characterizes the subtype of tapes following this transcript. -/
theorem finiteTrace_fits_iff (other : Row → Fin M) :
    traceOf other = traceOf tape ↔ ViewFits (finalCut ∘ region) paidWords other := by
  have hseen := (adaptive_trace_realizes (fun u => u.val + 1) region tape control hmono s n).2
  rw [trace_fiber_iff _ _ _ _ _ hmono, hseen, paidView_eq_iff]
  unfold ViewFits
  apply forall_congr'
  intro i
  cases paidView (fun u : Fin M => u.val + 1) region tape finalCut i <;> rfl

private theorem realizedView_nonempty :
    Nonempty {u : Row → Fin M // ViewFits (finalCut ∘ region) paidWords u} :=
  ⟨tape, (finiteTrace_fits_iff region control hmono s n tape tape).mp rfl⟩

/-- The conditional word law after an actual transcript, for arbitrary row tests. -/
theorem conditionalTrace_rectangle [Fintype Row] (E : Row → Fin M → Prop) :
    0 < Nat.card {u : Row → Fin M // traceOf u = traceOf tape} ∧
    (Nat.card {u : Row → Fin M // traceOf u = traceOf tape ∧ ∀ i, E i (u i)} : ℚ) /
      Nat.card {u : Row → Fin M // traceOf u = traceOf tape} =
      ∏ i, (Nat.card {x : Fin M // RowFits (finalCut (region i)) (paidWords i) x ∧
        E i x} : ℚ) / rowWidth (finalCut (region i)) (paidWords i) := by
  simp_rw [finiteTrace_fits_iff region control hmono s n tape]
  exact conditionalView_rectangle (finalCut ∘ region) paidWords E
    (realizedView_nonempty region control hmono s n tape)

/-- Following the recorded history and emitting exactly `hit` is the coordinate
event used in the finite conditional sampling law. -/
theorem finiteTrace_band_iff (t : Region → ℕ) (hit : Row → Bool) (other : Row → Fin M) :
    (traceOf other = traceOf tape ∧ finiteBandMask region finalCut t other = hit) ↔
      BandObservation (finalCut ∘ region) (t ∘ region) paidWords hit other := by
  have hfits := finiteTrace_fits_iff region control hmono s n tape other
  have hmask (heq : traceOf other = traceOf tape) :
      finiteBandMask region finalCut t other = hit ↔
        ∀ i, NewlyHit (t (region i)) (paidWords i) (other i) ↔ hit i = true := by
    have hseen := (adaptive_trace_realizes (fun u => u.val + 1) region other control hmono s n).2
    change (traceOf other).last.seen =
      paidView (fun u : Fin M => u.val + 1) region other (traceOf other).last.cut at hseen
    simp only [heq] at hseen
    rw [hseen, funext_iff]
    apply forall_congr'
    intro i
    rw [newlyHit_iff_bandMask]
    exact Bool.eq_iff_iff
  constructor
  · rintro ⟨heq, hpat⟩
    exact ⟨hfits.mp heq, (hmask heq).mp hpat⟩
  · rintro ⟨hv, hpat⟩
    exact ⟨hfits.mpr hv, (hmask (hfits.mpr hv)).mpr hpat⟩

variable (t : Region → ℕ) (hit : Row → Bool)

/-- Conditional on the complete history, each possible new address pattern
has the product of the appropriate band probabilities. -/
theorem conditionalTrace_bandProbability [Fintype Row]
    (hle : ∀ i, finalCut (region i) ≤ t (region i)) (hcap : ∀ i, t (region i) ≤ M) :
    0 < Nat.card {u : Row → Fin M // traceOf u = traceOf tape} ∧
    (Nat.card {u : Row → Fin M // traceOf u = traceOf tape ∧
        finiteBandMask region finalCut t u = hit} : ℚ) /
      Nat.card {u : Row → Fin M // traceOf u = traceOf tape} =
      ∏ i, (bandWidth (finalCut (region i)) (t (region i)) (paidWords i) (hit i) : ℚ) /
        rowWidth (finalCut (region i)) (paidWords i) := by
  simp_rw [finiteTrace_band_iff region control hmono s n tape t hit,
    finiteTrace_fits_iff region control hmono s n tape]
  exact bandPattern_probability (finalCut ∘ region) (t ∘ region) hle hcap paidWords hit
    (realizedView_nonempty region control hmono s n tape)

/-- After observing the next possible address pattern, the hidden and newly
revealed words are independent uniform draws on their respective bands. -/
theorem conditionalTrace_bandRectangle [Fintype Row]
    (hle : ∀ i, finalCut (region i) ≤ t (region i)) (hcap : ∀ i, t (region i) ≤ M)
    (E : Row → Fin M → Prop)
    (possible : Nonempty {u : Row → Fin M // traceOf u = traceOf tape ∧
      finiteBandMask region finalCut t u = hit}) :
    0 < Nat.card {u : Row → Fin M // traceOf u = traceOf tape ∧
      finiteBandMask region finalCut t u = hit} ∧
    (Nat.card {u : Row → Fin M // (traceOf u = traceOf tape ∧
      finiteBandMask region finalCut t u = hit) ∧ ∀ i, E i (u i)} : ℚ) /
      Nat.card {u : Row → Fin M // traceOf u = traceOf tape ∧
        finiteBandMask region finalCut t u = hit} =
      ∏ i, (Nat.card {x : Fin M // BandFits (finalCut (region i)) (t (region i))
        (paidWords i) (hit i) x ∧ E i x} : ℚ) /
        bandWidth (finalCut (region i)) (t (region i)) (paidWords i) (hit i) := by
  simp_rw [finiteTrace_band_iff region control hmono s n tape t hit] at possible ⊢
  exact conditionalBandPattern_rectangle (finalCut ∘ region) (t ∘ region) hle hcap paidWords hit E possible

end KVReads.SharedMarks
