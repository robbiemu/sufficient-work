module

public import KVReads.RollingValue.DirectedReader
public import KVReads.RollingValue.DirectedTraffic
public import KVReads.RollingValue.SnapshotFixture
import Mathlib.Tactic.NormNum

/-! One sealed row and one suffix row exercise the directed scan and reader.
A single head can widen the coarse cap or run out of carried lower energy. -/

@[expose] public section

open scoped BigOperators
open KVReads.AttentionRefinement

namespace KVReads.RollingValue.DirectedSnapshotFixture

open SnapshotFixture

noncomputable def exactInput : DirectedSnapshot records query :=
  DirectedSnapshot.analytic records query

/-- Only the false head widens the upper bound on the coarse residual. -/
noncomputable def widenedInput : DirectedSnapshot records query :=
  { exactInput with
    tileBounds := fun j ↦
      let b := exactInput.tileBounds j
      { b with
        coarseCap := fun h ↦ b.coarseCap h + if h then 0 else 1
        coarseCap_ge := fun h ↦ (b.coarseCap_ge h).trans
          (le_add_of_nonneg_right (by cases h <;> norm_num)) } }

/-- The false head supplies zero as its sealed lower-energy bound. All other
local inputs and score endpoints match the exact input. -/
noncomputable def zeroEnergyInput : DirectedSnapshot records query :=
  { exactInput with
    tileBounds := fun j ↦
      let b := exactInput.tileBounds j
      { b with
        energy := fun h ↦ if h then b.energy h else 0
        energy_nonneg := fun h ↦ by cases h <;> simp [b.energy_nonneg]
        energy_le := fun h ↦ by
          cases h
          · exact (b.energy_nonneg _).trans (b.energy_le _)
          · exact b.energy_le _ } }

def sealedTile : history.Tile := (0 : Fin 1)

private theorem one_step (input : DirectedSnapshot records query) :
    input.scan .exact 0 = advance .exact 0
      (.fromSuffix (query.suffixNumerator sourceValue) input.suffixMass input.suffixEnergy)
      (input.tile sealedTile) := by
  have oneTile : input.tiles = [input.tile sealedTile] := rfl
  rw [DirectedSnapshot.scan, oneTile, scanNewest_cons]
  rfl

private theorem coarse_cap_zero (j : history.Tile) (h : Bool) :
    (records.tile query j).coarseCap h = 0 := by
  simp [SealedValues.tile, RollingTile.ofRows, records, receipt, SealBounds.coarseCap]

private theorem coarse_trace (input : DirectedSnapshot records query)
    (cap_zero : ∀ h, (input.tile sealedTile).coarseCap h = 0) :
    (input.scan .exact 0).decisions = [.coarse] := by
  rw [one_step]
  have choice : chooseMode .exact 0
      (.fromSuffix (query.suffixNumerator sourceValue) input.suffixMass input.suffixEnergy)
      (input.tile sealedTile) = .coarse := by
    rw [chooseMode, sharedMode_coarse_iff]
    refine ⟨by norm_num [records], fun h ↦ ?_⟩
    change 0 + (input.tile sealedTile).coarseCap h ≤ 0 * _
    simp [cap_zero h]
  simp only [advance, choice]
  rfl

private theorem exact_trace : (exactInput.scan .exact 0).decisions = [.coarse] :=
  coarse_trace exactInput (coarse_cap_zero sealedTile)

private theorem widened_trace : (widenedInput.scan .exact 0).decisions = [.complete] := by
  rw [one_step]
  have choice : chooseMode .exact 0
      (.fromSuffix (query.suffixNumerator sourceValue) widenedInput.suffixMass widenedInput.suffixEnergy)
      (widenedInput.tile sealedTile) = .complete := by
    unfold chooseMode
    apply (sharedMode_complete_iff ..).2
    right
    refine ⟨false, ?_⟩
    change (0 : ℝ) * _ < 0 + ((records.tile query sealedTile).coarseCap false + 1)
    norm_num [coarse_cap_zero]
  simp only [advance, choice]
  rfl

private theorem mode_of_trace {input : DirectedSnapshot records query} {mode : TileMode}
    (trace : (input.scan .exact 0).decisions = [mode]) : input.mode .exact 0 sealedTile = mode := by
  rw [input.decisions_eq_ofFn_mode] at trace
  change [input.mode .exact 0 sealedTile] = [mode] at trace
  exact (List.cons.inj trace).1

/-- A zero coarse cap meets the zero allowance and skips the aligned refinement.
Widening one head's cap makes the group read the same 128-byte record. -/
theorem refinement_reads :
    (exactInput.tile sealedTile).coarseCap false = 0 ∧ (widenedInput.tile sealedTile).coarseCap false = 1 ∧
    exactInput.mode .exact 0 sealedTile = .coarse ∧ widenedInput.mode .exact 0 sealedTile = .complete ∧
    (exactInput.mode .exact 0 sealedTile).refinementRead (records.refinementBytes sealedTile) = 0 ∧
    (widenedInput.mode .exact 0 sealedTile).refinementRead (records.refinementBytes sealedTile) = 128 := by
  have exactMode := mode_of_trace exact_trace
  have widenedMode := mode_of_trace widened_trace
  refine ⟨coarse_cap_zero _ _, ?_, exactMode, widenedMode, ?_, ?_⟩
  · change (records.tile query sealedTile).coarseCap false + 1 = 1
    simp [coarse_cap_zero]
  · rw [exactMode]; rfl
  · rw [widenedMode]; rfl

/-- The ordinary-query bills differ by exactly the refinement traffic. -/
theorem ordinary_bytes_gap (keys suffix prefixBytes : ℕ) :
    widenedInput.ordinaryRollingBytes .exact 0 keys suffix (fun _ ↦ prefixBytes) -
      exactInput.ordinaryRollingBytes .exact 0 keys suffix (fun _ ↦ prefixBytes) = 128 := by
  have singleton_sum (f : history.Tile → ℤ) : (∑ j, f j) = f sealedTile := by
    change (∑ j : Fin 1, f j) = f (0 : Fin 1)
    exact Fin.sum_univ_one f
  have exactSkip : exactInput.skips .exact 0 sealedTile = true := by
    simp [DirectedSnapshot.skips, mode_of_trace exact_trace]
  have widenedSkip : widenedInput.skips .exact 0 sealedTile = false := by
    simp [DirectedSnapshot.skips, mode_of_trace widened_trace]
  have extent : records.refinementBytes sealedTile = 128 := rfl
  simp [DirectedSnapshot.ordinaryRollingBytes, rollingQueryBytes, singleton_sum,
    exactSkip, widenedSkip, extent]

private theorem stored_norm : ‖storedValue‖ = 25 := by
  norm_num [storedValue, EuclideanSpace.single, PiLp.norm_single]

private theorem suffix_mass (h : Bool) : query.suffixMass h = 399 := by
  change (∑ _ : Fin 1, (399 : ℝ)) = 399
  simp

private theorem suffix_energy (h : Bool) : query.suffixEnergy sourceValue h = 0 := by
  change (∑ _ : Fin 1, (399 : ℝ) * ‖(0 : Vec)‖ ^ 2) = 0
  simp

private theorem sealed_mass (h : Bool) : (records.tile query sealedTile).mass h = 1 := by
  change (∑ _ : Fin 1, (1 : ℝ)) = 1
  simp

private theorem sealed_energy (h : Bool) : (records.tile query sealedTile).energy h = 625 := by
  change (∑ _ : Fin 1, (1 : ℝ) * ‖storedValue‖ ^ 2) = 625
  norm_num [Fin.sum_univ_one, stored_norm]

private theorem exact_totals (h : Bool) :
    (exactInput.scan .exact 0).mass h = 400 ∧ (exactInput.scan .exact 0).energy h = 625 := by
  rw [one_step]
  change query.suffixMass h + (records.tile query sealedTile).mass h = 400 ∧
    query.suffixEnergy sourceValue h + (records.tile query sealedTile).energy h = 625
  norm_num [suffix_mass, sealed_mass, suffix_energy, sealed_energy]

private theorem exact_upper_mass (h : Bool) : exactInput.upperMass .exact h = 400 := by
  change (∑ _ : Fin 1, (399 : ℝ)) + (∑ _ : Fin 1, (1 : ℝ)) = 400
  norm_num [Fin.sum_univ_one]

private theorem exact_cap (h : Bool) : (exactInput.scan .exact 0).cap h = 0 := by
  have charge_zero (mode : TileMode) : (exactInput.tile sealedTile).charge mode h = 0 := by
    cases mode
    · exact coarse_cap_zero _ _
    · change (records.tile query sealedTile).completeCap h = 0
      simp [SealedValues.tile, RollingTile.ofRows, records, receipt, SealBounds.completeCap]
  rw [one_step]
  simp [advance, RollingArithmetic.exact, RollingState.fromSuffix, charge_zero]

noncomputable def exactMixed : DirectedMixedOutput exactInput .exact 0 where
  output := mixedWords
  enclosure h :=
    { SnapshotFixture.enclosure h with
      norm_le := by
        simpa only [exactInput, DirectedSnapshot.analytic_selected] using (SnapshotFixture.enclosure h).norm_le
      sum_rounding_le := by
        simpa only [exactInput, DirectedSnapshot.analytic_selected] using (SnapshotFixture.enclosure h).sum_rounding_le
      ratio_le := by
        rw [exact_cap]
        cases h <;> norm_num [SnapshotFixture.enclosure, mixedWords] }
  lo_eq _ := rfl
  hi_eq _ := rfl
  zLower_le_carried h := by rw [(exact_totals h).1]; exact le_rfl
  qLower_le_carried h := by rw [(exact_totals h).2]; exact le_rfl
  carried_le_zUpper h := by rw [exact_upper_mass]; exact le_rfl

/-- At the same writer and score endpoints, one head's zero carried lower
energy prevents a mixed proposal. The scan still chooses coarse and carries
positive lower mass on that head. -/
theorem zero_energy_declines_mixed :
    zeroEnergyInput.mode .exact 0 sealedTile = .coarse ∧
    (zeroEnergyInput.scan .exact 0).mass false = 400 ∧
    (zeroEnergyInput.scan .exact 0).energy false = 0 ∧
    IsEmpty (DirectedMixedOutput zeroEnergyInput .exact 0) := by
  have totals :
      (zeroEnergyInput.scan .exact 0).mass false = 400 ∧
      (zeroEnergyInput.scan .exact 0).energy false = 0 := by
    rw [one_step]
    change query.suffixMass false + (records.tile query sealedTile).mass false = 400 ∧
      query.suffixEnergy sourceValue false + 0 = 0
    norm_num [suffix_mass, sealed_mass, suffix_energy]
  exact ⟨mode_of_trace (coarse_trace zeroEnergyInput (coarse_cap_zero sealedTile)),
    totals.1, totals.2, DirectedMixedOutput.isEmpty_of_nonpos false (.inr totals.2.le)⟩

private theorem zero_energy_no_candidate (mixed : Option (DirectedMixedOutput zeroEnergyInput .exact 0)) :
    mixed = none := by
  cases mixed with
  | none => rfl
  | some candidate => exact (zero_energy_declines_mixed.2.2.2.false candidate).elim

noncomputable def readFixture (input : DirectedSnapshot records query) (tolerance : ℝ)
    (mixed : Option (DirectedMixedOutput input .exact 0))
    (complete : Option (CompleteProposal query.weight records.complete))
    (recentered : Option (RecenteredComplete query.weight records.complete)) :
    Option (GroupOutput Bool Vec) :=
  readDirectedSnapshot input .exact 0 tolerance (by decide) valid_history (by norm_num) (by norm_num)
    (fun _ _ ↦ by simp [records])
    (fun h ↦ lt_of_lt_of_le (by norm_num : (0 : ℝ) < 400) (enclosure h).zLower_le)
    mixed (fun _ ↦ complete) (fun _ ↦ recentered)

private noncomputable def gate (tolerance : ℝ) (words : GroupOutput Bool Vec) :
    Option (GroupOutput Bool Vec) :=
  if ∀ h, words.bound h ≤ tolerance then some words else none

private theorem exact_attempt_order (tolerance : ℝ) :
    readFixture exactInput tolerance (some exactMixed) (some completeProposal) (some recenteredProposal) =
      [mixedWords, recoveredWords, recenteredWords].findSome? (gate tolerance) := by
  simp only [readFixture, readDirectedSnapshot, DirectedSnapshot.attempts, issueAttempts,
    List.findSome?_cons, List.findSome?_nil, Option.map_some, issueGroup, exactMixed, DirectedMixedOutput.attempt,
    GroupAttempt.ofRolling, GroupAttempt.ofEmission, completeProposal, CompleteProposal.attempt,
    GroupAttempt.ofComplete, recenteredProposal, RecenteredComplete.attempt, gate, zero_add,
    add_zero, one_mul]

/-- With positive carried totals, the mixed words win at their bound. As the
tolerance drops, the primary retry wins at equality, then the recentered
retry, then the group has no candidate within tolerance. -/
theorem exact_reader_order :
    readFixture exactInput (1/10) (some exactMixed) (some completeProposal) (some recenteredProposal) =
      some mixedWords ∧
    readFixture exactInput (1/20) (some exactMixed) (some completeProposal) (some recenteredProposal) =
      some recoveredWords ∧
    readFixture exactInput (1/32) (some exactMixed) (some completeProposal) (some recenteredProposal) =
      some recenteredWords ∧
    readFixture exactInput (1/40) (some exactMixed) (some completeProposal) (some recenteredProposal) =
      none := by
  simp only [exact_attempt_order]
  norm_num [List.findSome?, gate, mixedWords, recoveredWords, recenteredWords]

/-- At a tolerance that would admit the mixed words with positive carried
energy, the zero-energy scan issues only through checked complete recovery. -/
theorem zero_energy_recovery (mixed : Option (DirectedMixedOutput zeroEnergyInput .exact 0)) :
    readFixture zeroEnergyInput (1/10) mixed (some completeProposal) none = some recoveredWords ∧
    readFixture zeroEnergyInput (1/10) mixed none none = none := by
  rw [zero_energy_no_candidate mixed]
  norm_num [readFixture, readDirectedSnapshot, DirectedSnapshot.attempts, issueAttempts, List.findSome?, issueGroup,
    completeProposal, CompleteProposal.attempt, GroupAttempt.ofComplete, recoveredWords]

end KVReads.RollingValue.DirectedSnapshotFixture
