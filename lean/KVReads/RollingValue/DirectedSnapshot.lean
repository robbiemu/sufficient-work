module

public import KVReads.RollingValue.Snapshot

/-! The directed operands of one mixed pass. The suffix and each sealed page supply
their own rounded bounds. The scan uses these values while its semantic numerators
continue to track the original suffix and the rows selected by the group's trace. -/

@[expose] public section

open scoped BigOperators
open KVReads.AttentionRefinement

namespace KVReads.RollingValue

variable {Head E : Type*}

/-- A tile's caps round up from its retained analytic bounds. The mass and energy
carried into the gate round down from the corresponding lower-endpoint sums. -/
structure DirectedTileBounds (base : RollingTile Head E) where
  coarseCap : Head → ℝ
  completeCap : Head → ℝ
  mass : Head → ℝ
  energy : Head → ℝ
  coarseCap_ge : ∀ h, base.coarseCap h ≤ coarseCap h
  completeCap_ge : ∀ h, base.completeCap h ≤ completeCap h
  mass_nonneg : ∀ h, 0 ≤ mass h
  mass_le : ∀ h, mass h ≤ base.mass h
  energy_nonneg : ∀ h, 0 ≤ energy h
  energy_le : ∀ h, energy h ≤ base.energy h

namespace DirectedTileBounds

/-- Exact evaluation of the four analytic controls is an admissible choice. -/
def analytic (base : RollingTile Head E)
    (hmass : ∀ h, 0 ≤ base.mass h) (henergy : ∀ h, 0 ≤ base.energy h) : DirectedTileBounds base where
  coarseCap := base.coarseCap
  completeCap := base.completeCap
  mass := base.mass
  energy := base.energy
  coarseCap_ge _ := le_rfl
  completeCap_ge _ := le_rfl
  mass_nonneg := hmass
  mass_le _ := le_rfl
  energy_nonneg := henergy
  energy_le _ := le_rfl

variable {base : RollingTile Head E} (bounds : DirectedTileBounds base)

def toTile : RollingTile Head E :=
  { base with coarseCap := bounds.coarseCap, completeCap := bounds.completeCap,
              mass := bounds.mass, energy := bounds.energy }

theorem encloses [NormedAddCommGroup E] (hbase : base.Encloses) : bounds.toTile.Encloses := by
  intro mode h
  cases mode with
  | coarse => exact (hbase .coarse h).trans (bounds.coarseCap_ge h)
  | complete => exact (hbase .complete h).trans (bounds.completeCap_ge h)

end DirectedTileBounds

variable {α D : Type*} [Fintype D] [DecidableEq D]
variable {cache : Cache α} {value : α → EuclideanSpace ℝ D}

/-- Block bounds from one query on one publication. Upper mass uses this query's
upper endpoints, and suffix energy uses the original values of its exact local rows. -/
structure DirectedSnapshot (codes : SealedValues cache value) (query : SnapshotQuery cache Head) where
  tileBounds : (j : cache.Tile) → DirectedTileBounds (codes.tile query j)
  suffixMass : Head → ℝ
  suffixEnergy : Head → ℝ
  suffixUpperMass : Head → ℝ
  tileUpperMass : cache.Tile → Head → ℝ
  suffixMass_nonneg : ∀ h, 0 ≤ suffixMass h
  suffixMass_le : ∀ h, suffixMass h ≤ query.suffixMass h
  suffixEnergy_nonneg : ∀ h, 0 ≤ suffixEnergy h
  suffixEnergy_le : ∀ h, suffixEnergy h ≤ query.suffixEnergy value h
  suffixUpperMass_ge : ∀ h, (∑ i, query.hi h none i) ≤ suffixUpperMass h
  tileUpperMass_ge : ∀ j h, (∑ i, query.hi h (some j) i) ≤ tileUpperMass j h

namespace DirectedSnapshot

/-- The previous analytic-block scan is recovered by evaluating every local
bound exactly. The running additions and the gate can still use directed arithmetic. -/
noncomputable def analytic (codes : SealedValues cache value) (query : SnapshotQuery cache Head) :
    DirectedSnapshot codes query where
  tileBounds j := DirectedTileBounds.analytic (codes.tile query j)
    (fun h ↦ Finset.sum_nonneg (s := Finset.univ) fun i _ ↦ query.lo_nonneg h (some j) i)
    (fun h ↦ Finset.sum_nonneg (s := Finset.univ) fun i _ ↦
      mul_nonneg (query.lo_nonneg h (some j) i) ((codes.bounds j).energy_nonneg i))
  suffixMass := query.suffixMass
  suffixEnergy := query.suffixEnergy value
  suffixUpperMass h := ∑ i, query.hi h none i
  tileUpperMass j h := ∑ i, query.hi h (some j) i
  suffixMass_nonneg h := Finset.sum_nonneg fun i _ ↦ query.lo_nonneg h none i
  suffixMass_le _ := le_rfl
  suffixEnergy_nonneg h := Finset.sum_nonneg fun i _ ↦ mul_nonneg (query.lo_nonneg h none i) (sq_nonneg _)
  suffixEnergy_le _ := le_rfl
  suffixUpperMass_ge _ := le_rfl
  tileUpperMass_ge _ _ := le_rfl

variable {codes : SealedValues cache value} {query : SnapshotQuery cache Head}
variable (input : DirectedSnapshot codes query)

noncomputable def tile (j : cache.Tile) : RollingTile Head (EuclideanSpace ℝ D) :=
  (input.tileBounds j).toTile

@[simp] theorem tile_refinementBytes (j : cache.Tile) :
    (input.tile j).refinementBytes = codes.refinementBytes j := rfl

theorem tile_reconstruction (j : cache.Tile) (m : TileMode) (h : Head) :
    (input.tile j).reconstruction m h = ∑ i, query.weight h (some j) i • codes.represented j m i := by
  cases m <;> rfl

noncomputable def tiles : List (RollingTile Head (EuclideanSpace ℝ D)) := List.ofFn input.tile

theorem tiles_enclose {tileSize keep : ℕ} (hsize : 0 < tileSize) (valid : cache.Valid tileSize keep) :
    ∀ t ∈ input.tiles, t.Encloses := by
  intro t ht
  obtain ⟨j, rfl⟩ := List.mem_ofFn.mp ht
  exact (input.tileBounds j).encloses
    (codes.tiles_enclose query hsize valid _ (List.mem_ofFn.mpr ⟨j, rfl⟩))

variable (arithmetic : RollingArithmetic)

/-- The upper mass follows the scan's newest-first additions, starting at the suffix. -/
noncomputable def upperMass (h : Head) : ℝ :=
  (List.ofFn fun j ↦ input.tileUpperMass j h).reverse.foldl arithmetic.upperAdd (input.suffixUpperMass h)

private theorem sum_le_upperFold (start : ℝ) (terms : List ℝ) :
    start + terms.sum ≤ terms.reverse.foldl arithmetic.upperAdd start := by
  induction terms with
  | nil => simp
  | cons x xs ih =>
    simp only [List.reverse_cons, List.foldl_append, List.foldl_cons, List.foldl_nil, List.sum_cons]
    calc
      start + (x + xs.sum) = (start + xs.sum) + x := by ac_rfl
      _ ≤ xs.reverse.foldl arithmetic.upperAdd start + x := add_le_add_left ih _
      _ ≤ _ := arithmetic.upperAdd_ge _ _

/-- The upper total encloses the sum of the actual upper endpoints, including when
the upward addition depends on operand order. -/
theorem hi_le_upperMass (h : Head) : mass (query.hi h) ≤ input.upperMass arithmetic h := by
  rw [mass, Fintype.sum_option]
  refine (add_le_add (input.suffixUpperMass_ge h) (Finset.sum_le_sum fun j _ ↦ input.tileUpperMass_ge j h)).trans ?_
  simpa only [upperMass, Fin.sum_ofFn] using
    sum_le_upperFold arithmetic (input.suffixUpperMass h) (List.ofFn fun j ↦ input.tileUpperMass j h)

theorem le_upperMass (h : Head) : mass (query.weight h) ≤ input.upperMass arithmetic h :=
  (mass_mono _ _ (query.le_hi h)).trans (input.hi_le_upperMass arithmetic h)

variable [Fintype Head] (η : ℝ)

/-- Only the semantic numerator seeds from the exact weighted suffix. The gate
uses the directed mass and energy produced for that suffix. -/
noncomputable def scan : RollingState Head (EuclideanSpace ℝ D) :=
  scanNewest arithmetic η (query.suffixNumerator value) input.suffixMass input.suffixEnergy input.tiles

theorem analytic_scan (codes : SealedValues cache value) (query : SnapshotQuery cache Head)
    (arithmetic : RollingArithmetic) (η : ℝ) :
    (analytic codes query).scan arithmetic η = codes.scan query arithmetic η := rfl

theorem decisions_length : (input.scan arithmetic η).decisions.length = cache.sealed.length :=
  (scanNewest_decisions_length _ _ _ _ _ _).trans List.length_ofFn

/-- The chronological index selects the group's one decision for that sealed tile. -/
noncomputable def mode (j : cache.Tile) : TileMode :=
  (input.scan arithmetic η).decisions[j.val]'(by rw [input.decisions_length]; exact j.isLt)

theorem decisions_eq_ofFn_mode :
    (input.scan arithmetic η).decisions = List.ofFn (input.mode arithmetic η) := by
  apply List.ext_getElem
  · rw [input.decisions_length, List.length_ofFn]
  · intro i _ _
    simp [mode]

noncomputable def selected : (p : cache.Page) → cache.Row p → EuclideanSpace ℝ D
  | some j => codes.represented j (input.mode arithmetic η j)
  | none => cache.original value none

theorem analytic_selected (codes : SealedValues cache value) (query : SnapshotQuery cache Head)
    (arithmetic : RollingArithmetic) (η : ℝ) :
    (analytic codes query).selected arithmetic η = codes.selected query arithmetic η := rfl

theorem original_sum (h : Head) :
    (input.scan arithmetic η).original h = numerator (query.weight h) (cache.original value) := by
  rw [scan, (scanNewest_numerators _ _ _ _ _ _ h).1]
  simp only [tiles, List.map_ofFn, Fin.sum_ofFn, Function.comp_apply, numerator, Fintype.sum_option]
  rfl

theorem selected_sum (h : Head) :
    (input.scan arithmetic η).selected h = numerator (query.weight h) (input.selected arithmetic η) := by
  rw [scan, (scanNewest_numerators _ _ _ _ _ _ h).2]
  change _ + (List.zipWith _ _ (input.scan arithmetic η).decisions).sum = _
  have pages : List.zipWith (fun (t : RollingTile Head (EuclideanSpace ℝ D)) m ↦ t.reconstruction m h)
      input.tiles (List.ofFn (input.mode arithmetic η)) =
      List.ofFn (fun j ↦ (input.tile j).reconstruction (input.mode arithmetic η j) h) := by
    apply List.ext_getElem <;> simp [tiles, List.getElem_zipWith]
  rw [input.decisions_eq_ofFn_mode, pages, Fin.sum_ofFn, numerator, Fintype.sum_option]
  simp only [tile_reconstruction]
  rfl

theorem scan_nonneg (h : Head) :
    0 ≤ (input.scan arithmetic η).mass h ∧ 0 ≤ (input.scan arithmetic η).energy h := by
  unfold scan scanNewest
  apply List.foldlRecOn (motive := fun s : RollingState Head (EuclideanSpace ℝ D) ↦
    0 ≤ s.mass h ∧ 0 ≤ s.energy h)
  · exact ⟨input.suffixMass_nonneg h, input.suffixEnergy_nonneg h⟩
  · intro s hs t ht
    obtain ⟨j, rfl⟩ := List.mem_ofFn.mp (List.mem_reverse.mp ht)
    exact ⟨arithmetic.lowerAdd_nonneg hs.1 ((input.tileBounds j).mass_nonneg h),
      arithmetic.lowerAdd_nonneg hs.2 ((input.tileBounds j).energy_nonneg h)⟩

/-- The lower-running sums are bounded already at the pass's lower endpoints.
The sealed rows contribute only their writer-certified lower energies. -/
theorem lower_totals (h : Head) :
    (input.scan arithmetic η).mass h ≤ mass (query.lo h) ∧
      (input.scan arithmetic η).energy h ≤ weightedEnergy (query.lo h) (cache.original value) := by
  have bounds := scanNewest_lower_totals arithmetic η (query.suffixNumerator value)
    input.suffixMass input.suffixEnergy input.tiles h
  simp only [tiles, List.map_ofFn, Fin.sum_ofFn, Function.comp_apply] at bounds
  simp only [weightedEnergy, mass, Fintype.sum_option]
  refine ⟨bounds.1.trans (add_le_add (input.suffixMass_le h)
    (Finset.sum_le_sum fun j _ ↦ (input.tileBounds j).mass_le h)), ?_⟩
  refine bounds.2.trans (add_le_add (input.suffixEnergy_le h) (Finset.sum_le_sum fun j _ ↦ ?_))
  apply ((input.tileBounds j).energy_le h).trans
  change (∑ i, query.lo h (some j) i * (codes.bounds j).lowerEnergy i) ≤ _
  exact Finset.sum_le_sum fun i _ ↦
    mul_le_mul_of_nonneg_left ((codes.bounds j).energy_le i) (query.lo_nonneg h (some j) i)

theorem mass_le (h : Head) : (input.scan arithmetic η).mass h ≤ mass (query.weight h) :=
  (input.lower_totals arithmetic η h).1.trans (mass_mono _ _ (query.lo_le h))

theorem energy_le (h : Head) :
    (input.scan arithmetic η).energy h ≤ weightedEnergy (query.weight h) (cache.original value) :=
  (input.lower_totals arithmetic η h).2.trans (mass_mono _ _ fun p i ↦
    mul_le_mul_of_nonneg_right (query.lo_le h p i) (sq_nonneg _))

end DirectedSnapshot
end KVReads.RollingValue
