module

public import KVReads.RollingValue.SnapshotPages
public import KVReads.RollingValue.Reader

/-! The mixed and complete operands of one published cache. The writer attaches one
receipt to the coarse and complete codes of each sealed tile. The query supplies the
true weights and their endpoints on the same visible row indices. -/

@[expose] public section

open scoped BigOperators
open KVReads.AttentionRefinement

namespace KVReads.RollingValue

namespace Cache

variable {α E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] (cache : Cache α)
    (weight : (p : cache.Page) → cache.Row p → ℝ) (value : α → E)

/-- The dense numerator pairs each chronological weight with its actual source value. -/
theorem numerator_eq_visible_sum :
    numerator weight (cache.original value) =
      (List.zipWith (fun w row ↦ w • value row) (cache.flattenRows weight) cache.rows).sum :=
  cache.sum_with_source weight (fun w row ↦ w • value row)

omit [NormedSpace ℝ E] in
theorem weightedEnergy_eq_visible_sum :
    weightedEnergy weight (cache.original value) =
      (List.zipWith (fun w row ↦ w * ‖value row‖ ^ 2) (cache.flattenRows weight) cache.rows).sum :=
  cache.sum_with_source weight (fun w row ↦ w * ‖value row‖ ^ 2)

end Cache

variable {α D Head : Type*} [Fintype D] [DecidableEq D]

/-- The immutable writer data for a snapshot. Each receipt refers to the original
values at these positions and to the two decodes of this particular tile. -/
structure SealedValues (cache : Cache α) (value : α → EuclideanSpace ℝ D) where
  coarse : (j : cache.Tile) → cache.Row (some j) → EuclideanSpace ℝ D
  full : (j : cache.Tile) → cache.Row (some j) → EuclideanSpace ℝ D
  bounds : ∀ j, SealBounds (cache.original value (some j)) (coarse j) (full j)
  refinementBytes : cache.Tile → ℕ

/-- Interval endpoints for this call and the scalar used in each centered bound. -/
structure SnapshotQuery (cache : Cache α) (Head : Type*) where
  weight : Head → (p : cache.Page) → cache.Row p → ℝ
  lo : Head → (p : cache.Page) → cache.Row p → ℝ
  hi : Head → (p : cache.Page) → cache.Row p → ℝ
  pivot : cache.Tile → Head → ℝ
  lo_nonneg : ∀ h p i, 0 ≤ lo h p i
  lo_le : ∀ h p i, lo h p i ≤ weight h p i
  le_hi : ∀ h p i, weight h p i ≤ hi h p i

variable {cache : Cache α} {value : α → EuclideanSpace ℝ D}

namespace SnapshotQuery

variable (query : SnapshotQuery cache Head)

theorem weight_nonneg (h : Head) (p : cache.Page) (i : cache.Row p) : 0 ≤ query.weight h p i :=
  (query.lo_nonneg h p i).trans (query.lo_le h p i)

/-- The semantic numerator starts with the original values of every exact suffix row. -/
noncomputable def suffixNumerator (value : α → EuclideanSpace ℝ D) (h : Head) : EuclideanSpace ℝ D :=
  ∑ i, query.weight h none i • cache.original value none i

noncomputable def suffixMass (h : Head) : ℝ := ∑ i, query.lo h none i

noncomputable def suffixEnergy (value : α → EuclideanSpace ℝ D) (h : Head) : ℝ :=
  ∑ i, query.lo h none i * ‖cache.original value none i‖ ^ 2

end SnapshotQuery

namespace SealedValues

variable (codes : SealedValues cache value) (query : SnapshotQuery cache Head)

/-- All heads use the same corrected coarse or complete row for a given tile mode. -/
def represented (j : cache.Tile) : TileMode → cache.Row (some j) → EuclideanSpace ℝ D
  | .coarse => fun i ↦ codes.coarse j i + (codes.bounds j).center
  | .complete => codes.full j

/-- The complete stream replaces only sealed rows. -/
def complete : (p : cache.Page) → cache.Row p → EuclideanSpace ℝ D
  | some j => codes.full j
  | none => cache.original value none

theorem complete_row_error {η : ℝ} (hη : 0 ≤ η)
    (sealed_error : ∀ j i, ‖cache.original value (some j) i - codes.full j i‖ ≤
      η * ‖cache.original value (some j) i‖) :
    ∀ p i, ‖cache.original value p i - codes.complete p i‖ ≤ η * ‖cache.original value p i‖ := by
  intro p i
  cases p with
  | some j => exact sealed_error j i
  | none => simpa only [complete, sub_self, norm_zero] using mul_nonneg hη (norm_nonneg _)

/-- The tile read at chronological position `j` is built from those very rows. -/
noncomputable def tile (j : cache.Tile) : RollingTile Head (EuclideanSpace ℝ D) :=
  RollingTile.ofRows (codes.bounds j) (codes.refinementBytes j)
    (fun h ↦ query.weight h (some j)) (fun h ↦ query.lo h (some j))
    (fun h ↦ query.hi h (some j)) (query.pivot j)

@[simp] theorem tile_refinementBytes (j : cache.Tile) :
    (codes.tile query j).refinementBytes = codes.refinementBytes j := rfl

theorem tile_reconstruction (j : cache.Tile) (m : TileMode) (h : Head) :
    (codes.tile query j).reconstruction m h =
      ∑ i, query.weight h (some j) i • codes.represented j m i := by
  cases m <;> rfl

/-- This is the oldest-first publication list expected by `scanNewest`. -/
noncomputable def tiles : List (RollingTile Head (EuclideanSpace ℝ D)) := List.ofFn (codes.tile query)

theorem tiles_enclose {tileSize keep : ℕ} (hsize : 0 < tileSize) (valid : cache.Valid tileSize keep) :
    ∀ t ∈ codes.tiles query, t.Encloses := by
  intro t ht
  obtain ⟨j, rfl⟩ := List.mem_ofFn.mp ht
  let := cache.sealedRows_nonempty hsize valid j
  exact RollingTile.ofRows_encloses _ _ _ _ _ _
    (fun h i ↦ query.lo_nonneg h (some j) i) (fun h i ↦ query.lo_le h (some j) i)
    (fun h i ↦ query.le_hi h (some j) i)

variable [Fintype Head] (arithmetic : RollingArithmetic) (η : ℝ)

/-- The actual reverse scan, initialized with its exact suffix's weighted values. -/
noncomputable def scan : RollingState Head (EuclideanSpace ℝ D) :=
  scanNewest arithmetic η (query.suffixNumerator value) query.suffixMass (query.suffixEnergy value)
    (codes.tiles query)

theorem decisions_length : (codes.scan query arithmetic η).decisions.length = cache.sealed.length :=
  (scanNewest_decisions_length _ _ _ _ _ _).trans List.length_ofFn

/-- Index the returned oldest-first decisions by the cache's actual sealed-page indices. -/
noncomputable def mode (j : cache.Tile) : TileMode :=
  (codes.scan query arithmetic η).decisions[j.val]'(by rw [codes.decisions_length]; exact j.isLt)

theorem decisions_eq_ofFn_mode :
    (codes.scan query arithmetic η).decisions = List.ofFn (codes.mode query arithmetic η) := by
  apply List.ext_getElem
  · rw [codes.decisions_length, List.length_ofFn]
  · intro i _ _
    simp [mode]

/-- The single shared mode on each sealed page chooses every reconstructed row
on that page. The local suffix contributes its original values on both paths. -/
noncomputable def selected : (p : cache.Page) → cache.Row p → EuclideanSpace ℝ D
  | some j => codes.represented j (codes.mode query arithmetic η j)
  | none => cache.original value none

private theorem zipWith_ofFn {n : ℕ} {A B C : Type*} (f : A → B → C) (x : Fin n → A) (y : Fin n → B) :
    List.zipWith f (List.ofFn x) (List.ofFn y) = List.ofFn (fun i ↦ f (x i) (y i)) := by
  apply List.ext_getElem
  · simp
  · intro i _ _
    simp [List.getElem_zipWith]

/-- Both the original scan numerator and the paged target sum the original rows
of this snapshot with the same weights. -/
theorem original_sum (h : Head) :
    (codes.scan query arithmetic η).original h = numerator (query.weight h) (cache.original value) := by
  rw [scan, (scanNewest_numerators _ _ _ _ _ _ h).1]
  simp only [tiles, List.map_ofFn, Fin.sum_ofFn, Function.comp_apply, numerator, Fintype.sum_option]
  rfl

/-- Reindex the chronological zip of tiles and actual group decisions. Every
summand is the very row family passed to the emitted-word checker. -/
theorem selected_sum (h : Head) :
    (codes.scan query arithmetic η).selected h = numerator (query.weight h) (codes.selected query arithmetic η) := by
  rw [scan, (scanNewest_numerators _ _ _ _ _ _ h).2]
  change _ + (List.zipWith _ _ (codes.scan query arithmetic η).decisions).sum = _
  rw [codes.decisions_eq_ofFn_mode, tiles, zipWith_ofFn, Fin.sum_ofFn, numerator, Fintype.sum_option]
  simp only [tile_reconstruction]
  rfl

/-- The user of the mixed constructor supplies numerical evidence for the output
words. Seal order, row selection, enclosure of tile charges and both numerator
equalities follow from the cache and its actual scan. -/
noncomputable def mixedAttempt {tileSize keep : ℕ} (hsize : 0 < tileSize)
    (valid : cache.Valid tileSize keep) (output : GroupOutput Head (EuclideanSpace ℝ D))
    (enclosure : ∀ h, EmissionEnclosure (query.weight h) (cache.original value)
      (codes.selected query arithmetic η) (output.vector h) ((codes.scan query arithmetic η).cap h)
      (output.bound h))
    (mass_pos : ∀ h, 0 < mass (query.weight h)) : GroupAttempt query.weight (cache.original value) :=
  GroupAttempt.ofRolling arithmetic η (query.suffixNumerator value) query.suffixMass (query.suffixEnergy value)
    (codes.tiles query) (codes.tiles_enclose query hsize valid) (codes.selected query arithmetic η) output
    (codes.original_sum query arithmetic η) (codes.selected_sum query arithmetic η) enclosure mass_pos

end SealedValues

end KVReads.RollingValue
