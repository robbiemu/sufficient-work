module

public import KVReads.RollingValue.SnapshotReader
public import KVReads.RollingValue.SnapshotTraffic
import Mathlib.Tactic.NormNum

/-! A two-row published cache. The sealed scalar has value 25 and weight 1.
The exact suffix has value zero and weight 399. Both output coordinates accepted
on recovery are exactly representable in binary. -/

@[expose] public section

open scoped BigOperators Matrix.Norms.L2Operator
open KVReads.AttentionRefinement

namespace KVReads.RollingValue.SnapshotFixture

abbrev Vec := EuclideanSpace ℝ Unit

noncomputable def storedValue : Vec := EuclideanSpace.single () 25

private theorem stored_norm : ‖storedValue‖ = 25 := by
  norm_num [storedValue, EuclideanSpace.single, PiLp.norm_single]

private theorem stored_ne : storedValue ≠ 0 := norm_pos_iff.mp (by rw [stored_norm]; norm_num)

def history : Cache Bool := Cache.empty.appendRows 1 1 [true, false]

theorem published_rows : history.sealed = [[true]] ∧ history.tail = [false] := by decide

theorem valid_history : history.Valid 1 1 :=
  Cache.valid_appendRows (by decide) _ (Cache.empty_valid (by decide)) _

noncomputable def sourceValue (row : Bool) : Vec := if row then storedValue else 0
noncomputable def keyWeight (row : Bool) : ℝ := if row then 1 else 399

private theorem mean_constant {I : Type*} [Fintype I] [Nonempty I] :
    pageMean (fun _ : I ↦ storedValue) = storedValue := by
  have hn : (Fintype.card I : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr Fintype.card_ne_zero
  simp [pageMean, ← Nat.cast_smul_eq_nsmul ℝ, smul_smul, hn]

/-- The coarse record on the sealed row decodes to zero. Adding the stored
center recovers 25. The full code decodes to 25 directly. -/
noncomputable def receipt {I : Type*} [Fintype I] [Nonempty I] (v : I → Vec) :
    SealBounds v (fun i ↦ v i - storedValue) v where
  lowerEnergy i := ‖v i‖ ^ 2
  rowRadius _ := 0
  center := storedValue
  centerRadius := 0
  spectralRadius := 0
  energy_nonneg i := sq_nonneg _
  energy_le _ := le_rfl
  row_le _ := by simp
  mean_le := by simp [mean_constant]
  spectral_le := by
    have h : centeredRows (fun _ : I ↦ storedValue) = 0 := by
      ext i j
      simp [centeredRows, mean_constant]
    simp [h]

noncomputable def records : SealedValues history sourceValue where
  coarse j i := history.original sourceValue (some j) i - storedValue
  full j := history.original sourceValue (some j)
  bounds j := by
    letI := history.sealedRows_nonempty (by decide : 0 < 1) valid_history j
    exact receipt (history.original sourceValue (some j))
  refinementBytes _ := 128

noncomputable def query : SnapshotQuery history Bool where
  weight _ p i := keyWeight (history.source p i)
  lo _ p i := keyWeight (history.source p i)
  hi _ p i := keyWeight (history.source p i)
  pivot _ _ := 1
  lo_nonneg _ p i := by cases history.source p i <;> norm_num [keyWeight]
  lo_le _ _ _ := le_rfl
  le_hi _ _ _ := le_rfl

private theorem complete_value : records.complete = history.original sourceValue := by
  funext p i
  cases p <;> rfl

private theorem mixed_value :
    records.selected query .exact 0 = history.original sourceValue := by
  funext p i
  cases p with
  | none => rfl
  | some j =>
    change records.represented j (records.mode query .exact 0 j) i = _
    cases records.mode query .exact 0 j with
    | coarse => exact sub_add_cancel (history.original sourceValue (some j) i) storedValue
    | complete => rfl

private theorem two_rows {M : Type*} [AddCommMonoid M] (f : Bool → M) :
    (∑ p, ∑ i, history.original f p i) = f true + f false := by
  rw [history.sum_original, show history.rows = [true, false] by decide]
  simp

private theorem original_mass (h : Bool) : mass (query.weight h) = 400 := by
  change (∑ p, ∑ i, history.original keyWeight p i) = _
  rw [two_rows]
  norm_num [keyWeight]

private theorem original_energy (h : Bool) :
    weightedEnergy (query.weight h) (history.original sourceValue) = 625 := by
  change (∑ p, ∑ i, history.original (fun row ↦ keyWeight row * ‖sourceValue row‖ ^ 2) p i) = _
  rw [two_rows]
  norm_num [keyWeight, sourceValue, stored_norm]

private theorem original_numerator (h : Bool) :
    numerator (query.weight h) (history.original sourceValue) = storedValue := by
  change (∑ p, ∑ i, history.original (fun row ↦ keyWeight row • sourceValue row) p i) = _
  rw [two_rows]
  norm_num [keyWeight, sourceValue]

private theorem nonzero_mass (h : Bool) : supportMass (query.weight h) records.complete = 1 := by
  classical
  let support := supportWeight (fun (_ : Unit) (row : Bool) ↦ keyWeight row)
    (fun _ row ↦ sourceValue row) ()
  have entry (p : history.Page) (i : history.Row p) :
      supportWeight (query.weight h) records.complete p i = history.original support p i := by
    rw [complete_value]
    rfl
  rw [supportMass, mass]
  simp_rw [entry]
  rw [two_rows]
  norm_num [support, supportWeight, sourceValue, keyWeight, stored_ne]

private theorem complete_output (h : Bool) :
    denseOutput (query.weight h) records.complete = (1/400:ℝ) • storedValue := by
  rw [complete_value, denseOutput, original_mass, original_numerator, one_div]

private theorem scan_step : records.scan query .exact 0 =
    advance .exact 0 (.fromSuffix (query.suffixNumerator sourceValue) query.suffixMass
      (query.suffixEnergy sourceValue)) (records.tile query (0 : Fin 1)) := by
  have oneTile : records.tiles query = [records.tile query (0 : Fin 1)] := by rfl
  rw [SealedValues.scan, oneTile, scanNewest_cons]
  rfl

private theorem tile_gate :
    chooseMode .exact 0 (.fromSuffix (query.suffixNumerator sourceValue) query.suffixMass
      (query.suffixEnergy sourceValue)) (records.tile query (0 : Fin 1)) = .coarse := by
  simp [chooseMode, sharedMode, SealedValues.tile, records, receipt, RollingTile.ofRows,
    SealBounds.coarseCap, RollingArithmetic.exact, RollingState.fromSuffix]

/-- The actual scan omits one aligned 128-byte refinement. -/
theorem skipped_refinement : (records.scan query .exact 0).decisions = [.coarse] ∧
    records.refinementBytes (0 : Fin 1) = 128 := by
  rw [scan_step]
  exact ⟨by simp only [advance, tile_gate]; rfl, rfl⟩

/-- The ordinary-query ledger sees the same skipped refinement and charges zero. -/
theorem refinement_bill :
    records.skips query .exact 0 (0 : Fin 1) = true ∧
    (records.mode query .exact 0 (0 : Fin 1)).refinementRead (records.refinementBytes (0 : Fin 1)) = 0 := by
  have trace := skipped_refinement.1
  rw [records.decisions_eq_ofFn_mode] at trace
  change [records.mode query .exact 0 (0 : Fin 1)] = [.coarse] at trace
  have mode := (List.cons.inj trace).1
  simp [SealedValues.skips, mode, TileMode.refinementRead]

private theorem zero_cap (h : Bool) : (records.scan query .exact 0).cap h = 0 := by
  rw [scan_step]
  simp only [advance, tile_gate]
  simp [RollingTile.charge, SealedValues.tile, RollingTile.ofRows, records, receipt,
    SealBounds.coarseCap, RollingArithmetic.exact, RollingState.fromSuffix]

noncomputable def mixedWords : GroupOutput Bool Vec :=
  ⟨(fun h ↦ (if h then (1/400 : ℝ) else 3/400) • storedValue),
   (fun h ↦ if h then 0 else 1/10)⟩

private theorem residual_norm (a : ℝ) : ‖storedValue - a • storedValue‖ = |1 - a| * 25 := by
  calc
    _ = ‖(1 - a) • storedValue‖ := by rw [sub_smul, one_smul]
    _ = _ := by rw [norm_smul, Real.norm_eq_abs, stored_norm]

noncomputable def enclosure (h : Bool) :
    EmissionEnclosure (query.weight h) (history.original sourceValue) (records.selected query .exact 0)
      (mixedWords.vector h) ((records.scan query .exact 0).cap h) (mixedWords.bound h) where
  lo := query.weight h
  hi := query.weight h
  blockNorm := fun _ ↦ 25
  lo_le := fun _ _ ↦ le_rfl
  le_hi := fun _ _ ↦ le_rfl
  norm_le p i := by
    rw [mixed_value]
    change ‖sourceValue (history.source p i)‖ ≤ 25
    cases history.source p i <;> norm_num [sourceValue, stored_norm]
  machineN := storedValue
  machineZ := 400
  zLower := 400
  zUpper := 400
  qLower := 625
  zLower_nonneg := by norm_num
  qLower_nonneg := by norm_num
  zLower_le := by rw [original_mass]
  le_zUpper := by rw [original_mass]
  qLower_le := by rw [original_energy]
  scaleLower := 500
  scale_pos := by norm_num
  scale_le := Real.le_sqrt_of_sq_le (by norm_num)
  W := 0
  J := 0
  H := if h then 0 else 50
  D := 0
  weight_gap_le := by simp
  sum_rounding_le := by simp [mixed_value, original_numerator]
  quotient_residual_le := by cases h <;> norm_num [mixedWords, smul_smul, residual_norm]
  mass_error_le := by norm_num
  ratio_le := by cases h <;> norm_num [zero_cap, mixedWords]

noncomputable def recoveredWords : GroupOutput Bool Vec :=
  ⟨fun h ↦ if h then (1/400 : ℝ) • storedValue else 0, fun h ↦ if h then 0 else 1/20⟩

noncomputable def completeProposal : CompleteProposal query.weight records.complete :=
  .bounded recoveredWords fun head ↦ by
    cases head with
    | true => exact Or.inl (by simp [recoveredWords, OutputBound, complete_output])
    | false =>
      right
      have root : Real.sqrt 400 = 20 := by
        rw [show (400:ℝ) = 20 ^ 2 by norm_num, Real.sqrt_sq (by norm_num : (0:ℝ) ≤ 20)]
      norm_num [recoveredWords, nonzero_mass, original_mass, Real.sqrt_div, root]

noncomputable def mixedProposal : SnapshotMixedOutput records query .exact 0 :=
  ⟨mixedWords, enclosure⟩

noncomputable def recenteredWords : GroupOutput Bool Vec :=
  ⟨fun _ ↦ (1/400 : ℝ) • storedValue, fun _ ↦ 1/32⟩

/-- The last retry doubles every weight. Its exact quotient is unchanged. A
positive reported bound allows the same fixture to exercise an exhausted read. -/
noncomputable def recenteredProposal : RecenteredComplete query.weight records.complete where
  scale := fun _ ↦ 2
  scale_pos _ := by norm_num
  proposal := .bounded recenteredWords fun head ↦ Or.inl (by
    apply (outputBound_rescale_iff (w := query.weight head) 2 (by norm_num)).mpr
    simp only [OutputBound, recenteredWords, complete_output, sub_self, norm_zero]
    exact ⟨by norm_num, mul_nonneg (by norm_num) (Real.sqrt_nonneg _)⟩)

private theorem row_error (j : history.Tile) (i : history.Row (some j)) :
    ‖history.original sourceValue (some j) i - records.full j i‖ ≤ 0 * ‖history.original sourceValue (some j) i‖ := by
  simp [records]

/-- All three proposals use the same published operands. Only the acceptance
threshold varies between the outcomes below. -/
noncomputable def run (tolerance : ℝ) : Option (GroupOutput Bool Vec) :=
  readSnapshot records query .exact 0 tolerance (by decide) valid_history (by norm_num) (by norm_num)
    (by exact row_error) (fun head ↦ by rw [original_mass]; norm_num)
    (some mixedProposal) (fun _ ↦ some completeProposal) (fun _ ↦ some recenteredProposal)

private noncomputable def gate (tolerance : ℝ) (words : GroupOutput Bool Vec) : Option (GroupOutput Bool Vec) :=
  if ∀ head, words.bound head ≤ tolerance then some words else none

private theorem attempt_order (tolerance : ℝ) :
    run tolerance = [mixedWords, recoveredWords, recenteredWords].findSome? (gate tolerance) := by
  simp only [run, readSnapshot, issueAttempts, List.findSome?_cons, List.findSome?_nil, Option.map_some,
    issueGroup, mixedProposal, SnapshotMixedOutput.attempt, SealedValues.mixedAttempt,
    GroupAttempt.ofRolling, GroupAttempt.ofEmission, completeProposal, CompleteProposal.attempt,
    GroupAttempt.ofComplete, recenteredProposal, RecenteredComplete.attempt, gate, zero_add, add_zero, one_mul]

/-- One mixed veto prompts ordinary complete recovery. Each issued vector is
paired with its own bound, and the zero proposal passes exactly at tolerance. -/
theorem mixedVetoRecovery :
    mixedWords.bound true ≤ 1/20 ∧ 1/20 < mixedWords.bound false ∧
    mixedWords.vector false () = 3/16 ∧ run (1/20) = some recoveredWords ∧
    recoveredWords.vector true () = 1/16 ∧ recoveredWords.bound true = 0 ∧
    recoveredWords.vector false = 0 ∧ recoveredWords.bound false = 1/20 := by
  rw [attempt_order]
  norm_num [List.findSome?, gate, mixedWords, recoveredWords, recenteredWords, storedValue,
    EuclideanSpace.single, PiLp.smul_apply]

/-- A tighter threshold requires the recentered quotient for both heads. -/
theorem recenteredRecovery : run (1/25) = some recenteredWords := by
  rw [attempt_order]
  norm_num [List.findSome?, gate, mixedWords, recoveredWords, recenteredWords]

/-- Here all three supplied proposals exceed tolerance for at least one head. -/
theorem exhausted : run (1/40) = none := by
  rw [attempt_order]
  norm_num [List.findSome?, gate, mixedWords, recoveredWords, recenteredWords]

end KVReads.RollingValue.SnapshotFixture
