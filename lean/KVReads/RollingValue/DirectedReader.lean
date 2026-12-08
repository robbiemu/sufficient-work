module

public import KVReads.RollingValue.DirectedSnapshot
public import KVReads.RollingValue.SnapshotReader

/-! Certify the observed output of a directed snapshot scan and try the two
complete-code recoveries when the mixed pass cannot issue the whole group. -/

@[expose] public section

open KVReads.AttentionRefinement

namespace KVReads.RollingValue

variable {α D Head : Type*} [Fintype D] [DecidableEq D] [Fintype Head]
variable {cache : Cache α} {value : α → EuclideanSpace ℝ D}
variable {codes : SealedValues cache value} {query : SnapshotQuery cache Head}

/-- The numerical backend supplies the observed machine numerator and denominator
and the five-term enclosure for these output words. The scan fixes the selected
rows, cap, weight endpoints and carried mass and energy bounds. The final check
may round either lower bound down again and the upper mass up again. -/
structure DirectedMixedOutput (input : DirectedSnapshot codes query) (arithmetic : RollingArithmetic)
    (η : ℝ) where
  output : GroupOutput Head (EuclideanSpace ℝ D)
  enclosure : ∀ h, EmissionEnclosure (query.weight h) (cache.original value)
    (input.selected arithmetic η) (output.vector h) ((input.scan arithmetic η).cap h) (output.bound h)
  lo_eq : ∀ h, (enclosure h).lo = query.lo h
  hi_eq : ∀ h, (enclosure h).hi = query.hi h
  zLower_le_carried : ∀ h, (enclosure h).zLower ≤ (input.scan arithmetic η).mass h
  qLower_le_carried : ∀ h, (enclosure h).qLower ≤ (input.scan arithmetic η).energy h
  carried_le_zUpper : ∀ h, input.upperMass arithmetic h ≤ (enclosure h).zUpper

namespace DirectedMixedOutput

variable {input : DirectedSnapshot codes query} {arithmetic : RollingArithmetic} {η : ℝ}

theorem scale_le_carried (mixed : DirectedMixedOutput input arithmetic η) (h : Head) :
    (mixed.enclosure h).scaleLower ≤
      Real.sqrt ((input.scan arithmetic η).mass h * (input.scan arithmetic η).energy h) := by
  let cert := mixed.enclosure h
  exact cert.scale_le.trans (Real.sqrt_le_sqrt (mul_le_mul (mixed.zLower_le_carried h)
    (mixed.qLower_le_carried h) cert.qLower_nonneg (cert.zLower_nonneg.trans (mixed.zLower_le_carried h))))

/-- Issuing a mixed result requires positive carried lower mass and energy on every head. -/
theorem carried_pos (mixed : DirectedMixedOutput input arithmetic η) (h : Head) :
    0 < (input.scan arithmetic η).mass h ∧ 0 < (input.scan arithmetic η).energy h := by
  have product := Real.sqrt_pos.mp ((mixed.enclosure h).scale_pos.trans_le (mixed.scale_le_carried h))
  obtain ⟨mass_nonneg, energy_nonneg⟩ := input.scan_nonneg arithmetic η h
  exact ⟨pos_of_mul_pos_left product energy_nonneg, pos_of_mul_pos_right product mass_nonneg⟩

theorem isEmpty_of_nonpos (h : Head)
    (failed : (input.scan arithmetic η).mass h ≤ 0 ∨ (input.scan arithmetic η).energy h ≤ 0) :
    IsEmpty (DirectedMixedOutput input arithmetic η) :=
  ⟨fun mixed ↦ failed.elim (mixed.carried_pos h).1.not_ge (mixed.carried_pos h).2.not_ge⟩

noncomputable def attempt (mixed : DirectedMixedOutput input arithmetic η) {tileSize keep : ℕ}
    (hsize : 0 < tileSize) (valid : cache.Valid tileSize keep) :
    GroupAttempt query.weight (cache.original value) :=
  GroupAttempt.ofRolling arithmetic η (query.suffixNumerator value) input.suffixMass input.suffixEnergy
    input.tiles (input.tiles_enclose hsize valid) (input.selected arithmetic η) mixed.output
    (input.original_sum arithmetic η) (input.selected_sum arithmetic η) mixed.enclosure
    (fun h ↦ (mixed.carried_pos h).1.trans_le (input.mass_le arithmetic η h))

end DirectedMixedOutput

variable (input : DirectedSnapshot codes query) (arithmetic : RollingArithmetic) (η tolerance : ℝ)
variable {tileSize keep : ℕ} (hsize : 0 < tileSize) (valid : cache.Valid tileSize keep)
variable (hη : 0 ≤ η) (hη_lt : η < 1)
variable (sealed_error : ∀ j i, ‖cache.original value (some j) i - codes.full j i‖ ≤
  η * ‖cache.original value (some j) i‖) (mass_pos : ∀ h, 0 < mass (query.weight h))
variable (mixed : Option (DirectedMixedOutput input arithmetic η))
variable (complete : Unit → Option (CompleteProposal query.weight codes.complete))
variable (recentered : Unit → Option (RecenteredComplete query.weight codes.complete))

/-- A failed numerical observation supplies `none`. Otherwise each stage binds
its actual proposed words to a certificate on the original values and weights.
The callbacks defer the two complete streams until needed. -/
noncomputable def DirectedSnapshot.attempts : List (Unit → Option (GroupAttempt query.weight (cache.original value))) :=
  let row_error := codes.complete_row_error hη sealed_error
  [fun () ↦ mixed.map (·.attempt hsize valid),
   fun () ↦ (complete ()).map (·.attempt (cache.original value) query.weight_nonneg mass_pos hη hη_lt row_error),
   fun () ↦ (recentered ()).map (·.attempt (cache.original value) query.weight_nonneg mass_pos hη hη_lt row_error)]

/-- Issue the first unanimous success in mixed, complete, recentered order. -/
noncomputable def readDirectedSnapshot : Option (GroupOutput Head (EuclideanSpace ℝ D)) :=
  issueAttempts tolerance (input.attempts arithmetic η hsize valid hη hη_lt sealed_error mass_pos
    mixed complete recentered)

variable {input arithmetic η tolerance hsize valid hη hη_lt sealed_error mass_pos mixed complete recentered}
variable {output : GroupOutput Head (EuclideanSpace ℝ D)}

theorem readDirectedSnapshot_unavailable_iff :
    readDirectedSnapshot input arithmetic η tolerance hsize valid hη hη_lt sealed_error mass_pos
      mixed complete recentered = none ↔
    ∀ attempt ∈ input.attempts arithmetic η hsize valid hη hη_lt sealed_error mass_pos mixed complete recentered,
      issueGroup tolerance (attempt ()) = none :=
  List.findSome?_eq_none_iff

theorem readDirectedSnapshot_first_success_iff :
    readDirectedSnapshot input arithmetic η tolerance hsize valid hη hη_lt sealed_error mass_pos
      mixed complete recentered = some output ↔
    ∃ earlier attempt later,
      input.attempts arithmetic η hsize valid hη hη_lt sealed_error mass_pos mixed complete recentered =
        earlier ++ attempt :: later ∧
      issueGroup tolerance (attempt ()) = some output ∧
      ∀ previous ∈ earlier, issueGroup tolerance (previous ()) = none :=
  List.findSome?_eq_some_iff

variable (issued : readDirectedSnapshot input arithmetic η tolerance hsize valid hη hη_lt sealed_error mass_pos
  mixed complete recentered = some output)

include issued in
theorem readDirectedSnapshot_sound (h : Head) :
    OutputBound (query.weight h) (cache.original value) (output.vector h) (output.bound h) ∧
      output.bound h ≤ tolerance :=
  issueAttempts_sound issued h

include issued in
/-- On each head, the issued bound uses the occurrence-specific weights zipped
with the original rows in chronological order, including repeated row values. -/
theorem readDirectedSnapshot_visible (h : Head) :
    let weights := cache.flattenRows (query.weight h)
    let Z := weights.sum
    let N := (List.zipWith (fun w row ↦ w • value row) weights cache.rows).sum
    let Q := (List.zipWith (fun w row ↦ w * ‖value row‖ ^ 2) weights cache.rows).sum
    0 ≤ output.bound h ∧ output.bound h ≤ tolerance ∧
      ‖output.vector h - Z⁻¹ • N‖ ≤ output.bound h * Real.sqrt (Q / Z) := by
  obtain ⟨bound, pass⟩ := readDirectedSnapshot_sound issued h
  have visible := (cache.outputBound_iff_visible (value := value) (query.weight h) _ _).mp bound
  exact ⟨visible.1, pass, visible.2⟩

end KVReads.RollingValue
