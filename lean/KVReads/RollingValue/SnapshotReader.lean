module

public import KVReads.RollingValue.Snapshot

/-! Construct and check recovery proposals for the actual rows and emitted
vectors. The snapshot reader uses these attempts in the prescribed order. -/

@[expose] public section

open scoped BigOperators
open KVReads.AttentionRefinement

namespace KVReads.RollingValue

section Recovery

variable {Head P : Type*} {I : P → Type*} [Fintype P] [∀ p, Fintype (I p)]
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
variable {w : Head → (p : P) → I p → ℝ} {v f : (p : P) → I p → E}

/-- Complete recovery supplies either evidence for each proposed vector or a
proof that the entire complete representation is zero. -/
inductive CompleteProposal (w : Head → (p : P) → I p → ℝ) (f : (p : P) → I p → E)
  | bounded (output : GroupOutput Head E)
      (evidence : ∀ head, OutputBound (w head) f (output.vector head) (output.bound head) ∨
        (output.vector head = 0 ∧
          Real.sqrt (supportMass (w head) f / mass (w head)) ≤ output.bound head))
  | zero (allZero : ∀ p i, f p i = 0)

def CompleteProposal.attempt (proposal : CompleteProposal w f) (v : (p : P) → I p → E)
    {η : ℝ} (weight_nonneg : ∀ head p i, 0 ≤ w head p i) (mass_pos : ∀ head, 0 < mass (w head))
    (hη : 0 ≤ η) (hη_lt : η < 1) (row_error : ∀ p i, ‖v p i - f p i‖ ≤ η * ‖v p i‖) :
    GroupAttempt w v :=
  match proposal with
  | .bounded output evidence =>
    GroupAttempt.ofComplete f output weight_nonneg mass_pos hη row_error evidence
  | .zero allZero => GroupAttempt.ofZeroComplete f hη_lt row_error allZero

/-- A retry can change the shift of every head. Its weights must be the
original weights multiplied by a positive factor common to that head. -/
structure RecenteredComplete (w : Head → (p : P) → I p → ℝ) (f : (p : P) → I p → E) where
  scale : Head → ℝ
  scale_pos : ∀ head, 0 < scale head
  proposal : CompleteProposal (fun head p i ↦ scale head * w head p i) f

noncomputable def RecenteredComplete.attempt (retry : RecenteredComplete w f)
    (v : (p : P) → I p → E) {η : ℝ} (weight_nonneg : ∀ head p i, 0 ≤ w head p i)
    (mass_pos : ∀ head, 0 < mass (w head)) (hη : 0 ≤ η) (hη_lt : η < 1)
    (row_error : ∀ p i, ‖v p i - f p i‖ ≤ η * ‖v p i‖) : GroupAttempt w v := by
  let checked := retry.proposal.attempt v
    (fun head p i ↦ mul_nonneg (retry.scale_pos head).le (weight_nonneg head p i))
    (fun head ↦ by
      simp only [mass, ← Finset.mul_sum]
      exact mul_pos (retry.scale_pos head) (mass_pos head))
    hη hη_lt row_error
  exact ⟨checked.output, fun head ↦
    (outputBound_rescale_iff (retry.scale head) (retry.scale_pos head)).mp (checked.sound head)⟩

/-- The first attempt whose entire group meets the tolerance wins. Thunks
represent subsequent attempts that are evaluated only after an earlier failure. -/
noncomputable def issueAttempts (tolerance : ℝ) (attempts : List (Unit → Option (GroupAttempt w v))) :
    Option (GroupOutput Head E) :=
  attempts.findSome? fun attempt ↦ issueGroup tolerance (attempt ())

theorem issueAttempts_sound {tolerance : ℝ} {attempts : List (Unit → Option (GroupAttempt w v))}
    {output : GroupOutput Head E} (issued : issueAttempts tolerance attempts = some output) :
    ∀ head, OutputBound (w head) v (output.vector head) (output.bound head) ∧
      output.bound head ≤ tolerance := by
  obtain ⟨_, _, pass⟩ := List.exists_of_findSome?_eq_some issued
  exact issueGroup_sound pass

end Recovery

section Snapshot

variable {α D : Type*} [Fintype D]
variable {cache : Cache α} {value : α → EuclideanSpace ℝ D}

/-- The paged error bound is exactly the dense-output bound on chronological source
rows paired with their own weights. Repeated source rows keep distinct weights. -/
theorem Cache.outputBound_iff_visible (w : (p : cache.Page) → cache.Row p → ℝ)
    (x : EuclideanSpace ℝ D) (U : ℝ) :
    OutputBound w (cache.original value) x U ↔
      let weights := cache.flattenRows w
      let Z := weights.sum
      let N := (List.zipWith (fun weight row ↦ weight • value row) weights cache.rows).sum
      let Q := (List.zipWith (fun weight row ↦ weight * ‖value row‖ ^ 2) weights cache.rows).sum
      0 ≤ U ∧ ‖x - Z⁻¹ • N‖ ≤ U * Real.sqrt (Q / Z) := by
  dsimp only [OutputBound, denseOutput, weightedRMS]
  rw [cache.numerator_eq_visible_sum, cache.weightedEnergy_eq_visible_sum]
  rw [mass, cache.sum_pages_eq_flattenRows_sum]

variable {Head : Type*} [DecidableEq D] [Fintype Head]

/-- The emitted mixed words and the directed-arithmetic hypotheses for those words,
with the selected rows and cap fixed by the snapshot scan. -/
structure SnapshotMixedOutput (codes : SealedValues cache value) (query : SnapshotQuery cache Head)
    (arithmetic : RollingArithmetic) (η : ℝ) where
  output : GroupOutput Head (EuclideanSpace ℝ D)
  enclosure : ∀ head, EmissionEnclosure (query.weight head) (cache.original value)
    (codes.selected query arithmetic η) (output.vector head) ((codes.scan query arithmetic η).cap head)
    (output.bound head)

noncomputable def SnapshotMixedOutput.attempt {codes : SealedValues cache value}
    {query : SnapshotQuery cache Head} {arithmetic : RollingArithmetic} {η : ℝ}
    (mixed : SnapshotMixedOutput codes query arithmetic η) {tileSize keep : ℕ}
    (hsize : 0 < tileSize) (valid : cache.Valid tileSize keep) (mass_pos : ∀ head, 0 < mass (query.weight head)) :
    GroupAttempt query.weight (cache.original value) :=
  codes.mixedAttempt query arithmetic η hsize valid mixed.output mixed.enclosure mass_pos

/-- Check the mixed proposal, then complete recovery at the initial shift, then
complete recovery at a certified recentering. Each stage issues all heads together. -/
noncomputable def readSnapshot (codes : SealedValues cache value) (query : SnapshotQuery cache Head)
    (arithmetic : RollingArithmetic) (η tolerance : ℝ) {tileSize keep : ℕ}
    (hsize : 0 < tileSize) (valid : cache.Valid tileSize keep) (hη : 0 ≤ η) (hη_lt : η < 1)
    (sealed_error : ∀ j i, ‖cache.original value (some j) i - codes.full j i‖ ≤
      η * ‖cache.original value (some j) i‖)
    (mass_pos : ∀ head, 0 < mass (query.weight head)) (mixed : Option (SnapshotMixedOutput codes query arithmetic η))
    (complete : Unit → Option (CompleteProposal query.weight codes.complete))
    (recentered : Unit → Option (RecenteredComplete query.weight codes.complete)) :
    Option (GroupOutput Head (EuclideanSpace ℝ D)) :=
  let row_error := codes.complete_row_error hη sealed_error
  issueAttempts tolerance [fun () ↦ mixed.map (·.attempt hsize valid mass_pos),
    fun () ↦ (complete ()).map (·.attempt (cache.original value) query.weight_nonneg mass_pos hη hη_lt row_error),
    fun () ↦ (recentered ()).map (·.attempt (cache.original value) query.weight_nonneg mass_pos hη hη_lt row_error)]

theorem readSnapshot_sound {codes : SealedValues cache value} {query : SnapshotQuery cache Head}
    {arithmetic : RollingArithmetic} {η tolerance : ℝ} {tileSize keep : ℕ}
    {hsize : 0 < tileSize} {valid : cache.Valid tileSize keep} {hη : 0 ≤ η} {hη_lt : η < 1}
    {sealed_error : ∀ j i, ‖cache.original value (some j) i - codes.full j i‖ ≤
      η * ‖cache.original value (some j) i‖}
    {mass_pos : ∀ head, 0 < mass (query.weight head)} {mixed : Option (SnapshotMixedOutput codes query arithmetic η)}
    {complete : Unit → Option (CompleteProposal query.weight codes.complete)}
    {recentered : Unit → Option (RecenteredComplete query.weight codes.complete)}
    {output : GroupOutput Head (EuclideanSpace ℝ D)}
    (issued : readSnapshot codes query arithmetic η tolerance hsize valid hη hη_lt sealed_error mass_pos
      mixed complete recentered = some output) :
    ∀ head, OutputBound (query.weight head) (cache.original value) (output.vector head) (output.bound head) ∧
      output.bound head ≤ tolerance :=
  issueAttempts_sound issued

end Snapshot

end KVReads.RollingValue
