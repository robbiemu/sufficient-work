module

public import KVReads.RollingValue.Centered
import Mathlib.Tactic.Abel

/-! A newest-first tile reader with one decision for the whole query group. The exact
weighted numerators track the error of the selected values. Only the proposed caps,
lower masses and energies, and the existence of refinement bytes enter the decision. -/

@[expose] public section

open scoped BigOperators

namespace KVReads.RollingValue

inductive TileMode where
  | coarse
  | complete
  deriving DecidableEq, Repr

/-- The finite group takes exactly one branch. Equality with the allowance passes. -/
def sharedMode {H K : Type*} [Fintype H] [LE K] [DecidableLE K]
    (refinementBytes : ℕ) (proposed allowed : H → K) : TileMode :=
  if decide (0 < refinementBytes) && decide (∀ h, proposed h ≤ allowed h) then .coarse else .complete

theorem sharedMode_coarse_iff {H K : Type*} [Fintype H] [LE K] [DecidableLE K]
    (bytes : ℕ) (proposed allowed : H → K) :
    sharedMode bytes proposed allowed = .coarse ↔ 0 < bytes ∧ ∀ h, proposed h ≤ allowed h := by
  simp [sharedMode]

theorem sharedMode_complete_iff {H K : Type*} [Fintype H] [LinearOrder K]
    (bytes : ℕ) (proposed allowed : H → K) :
    sharedMode bytes proposed allowed = .complete ↔ bytes = 0 ∨ ∃ h, allowed h < proposed h := by
  by_cases h : bytes = 0
  · simp [sharedMode, h]
  · simp [sharedMode, h, Nat.pos_of_ne_zero h]

/-- Reading the complete representation fetches its refinement once, regardless of the head count. -/
def TileMode.refinementRead (bytes : ℕ) : TileMode → ℕ
  | .coarse => 0
  | .complete => bytes

/-- For a nonempty refinement the two possible bills characterize unanimity exactly. -/
theorem refinementRead_eq_zero_iff {H K : Type*} [Fintype H] [LE K] [DecidableLE K]
    {bytes : ℕ} (hbytes : 0 < bytes) (proposed allowed : H → K) :
    (sharedMode bytes proposed allowed).refinementRead bytes = 0 ↔ ∀ h, proposed h ≤ allowed h := by
  by_cases hp : ∀ h, proposed h ≤ allowed h <;> simp [sharedMode, hbytes, hp, TileMode.refinementRead,
    Nat.ne_of_gt hbytes]

variable {H E : Type*}

/-- The first three fields are semantic weighted value numerators for each head. The remaining
fields give the retained or query-computed data that the decision can inspect. -/
structure RollingTile (H E : Type*) where
  original : H → E
  coarse : H → E
  complete : H → E
  coarseCap : H → ℝ
  completeCap : H → ℝ
  mass : H → ℝ
  energy : H → ℝ
  refinementBytes : ℕ

def RollingTile.reconstruction (t : RollingTile H E) : TileMode → H → E
  | .coarse => t.coarse
  | .complete => t.complete

def RollingTile.charge (t : RollingTile H E) : TileMode → H → ℝ
  | .coarse => t.coarseCap
  | .complete => t.completeCap

def RollingTile.Encloses [NormedAddCommGroup E] (t : RollingTile H E) : Prop :=
  ∀ mode h, ‖t.original h - t.reconstruction mode h‖ ≤ t.charge mode h

def RollingTile.IdealBudget (t : RollingTile H E) (η : ℝ) : Prop :=
  ∀ h, 0 ≤ t.mass h ∧ 0 ≤ t.energy h ∧ t.completeCap h ≤ η * Real.sqrt (t.mass h * t.energy h)

section FromRows

variable {I D : Type*} [Fintype I] [Fintype D] [DecidableEq D]
variable {v c f : I → EuclideanSpace ℝ D}

/-- Every head sees the same published reconstructions. The true weights enter the semantic
numerators only. The gate interfaces use the head's endpoints and the writer's receipt. -/
noncomputable def RollingTile.ofRows (s : SealBounds v c f) (bytes : ℕ)
    (w lo hi : H → I → ℝ) (b : H → ℝ) : RollingTile H (EuclideanSpace ℝ D) where
  original h := ∑ i, w h i • v i
  coarse h := ∑ i, w h i • (c i + s.center)
  complete h := ∑ i, w h i • f i
  coarseCap h := s.coarseCap (lo h) (hi h) (b h)
  completeCap h := s.completeCap (hi h)
  mass h := ∑ i, lo h i
  energy h := ∑ i, lo h i * s.lowerEnergy i
  refinementBytes := bytes

theorem RollingTile.ofRows_encloses [Nonempty I] (s : SealBounds v c f) (bytes : ℕ)
    (w lo hi : H → I → ℝ) (b : H → ℝ) (hlo₀ : ∀ h i, 0 ≤ lo h i)
    (hlo : ∀ h i, lo h i ≤ w h i) (hhi : ∀ h i, w h i ≤ hi h i) :
    (RollingTile.ofRows s bytes w lo hi b).Encloses := by
  have hw (h : H) (i : I) := (hlo₀ h i).trans (hlo h i)
  intro mode h
  cases mode with
  | coarse =>
    simpa only [ofRows, reconstruction, charge, smul_sub, Finset.sum_sub_distrib] using
      coarseResidual_le_interval s (w h) (lo h) (hi h) (b h) (hw h) (hlo h) (hhi h)
  | complete =>
    simpa only [ofRows, reconstruction, charge, smul_sub, Finset.sum_sub_distrib] using
      completeResidual_le_rows s (w h) (hi h) (hw h) (hhi h)

/-- The ideal run uses exact mass, original energy and the rowwise complete charge. -/
noncomputable def RollingTile.exactRows (s : SealBounds v c f) (bytes : ℕ)
    (w : H → I → ℝ) (b : H → ℝ) : RollingTile H (EuclideanSpace ℝ D) :=
  { RollingTile.ofRows s bytes w w w b with
      energy := fun h ↦ ∑ i, w h i * ‖v i‖ ^ 2
      completeCap := fun h ↦ ∑ i, w h i * ‖v i - f i‖ }

theorem RollingTile.exactRows_encloses [Nonempty I] (s : SealBounds v c f) (bytes : ℕ)
    (w : H → I → ℝ) (b : H → ℝ) (hw : ∀ h i, 0 ≤ w h i) :
    (RollingTile.exactRows s bytes w b).Encloses := by
  intro mode h
  cases mode with
  | coarse =>
    exact ofRows_encloses s bytes w w w b hw (fun _ _ ↦ le_rfl) (fun _ _ ↦ le_rfl) .coarse h
  | complete =>
    simpa only [exactRows, ofRows, reconstruction, charge, smul_sub, Finset.sum_sub_distrib] using
      KVReads.AttentionRefinement.pageResidual_le_rows (w h) (w h) (fun i ↦ ‖v i - f i‖)
        (fun i ↦ v i - f i) (hw h) (fun _ ↦ le_rfl) (fun _ ↦ le_rfl)

theorem RollingTile.exactRows_idealBudget (s : SealBounds v c f) (bytes : ℕ) (w : H → I → ℝ)
    (b : H → ℝ) {η : ℝ} (hη : 0 ≤ η) (hw : ∀ h i, 0 ≤ w h i)
    (hrow : ∀ i, ‖v i - f i‖ ≤ η * ‖v i‖) :
    (RollingTile.exactRows s bytes w b).IdealBudget η := fun h ↦
  ⟨Finset.sum_nonneg (fun i _ ↦ hw h i), Finset.sum_nonneg (fun i _ ↦ mul_nonneg (hw h i) (sq_nonneg _)),
    completeCost_le_budget (w h) v f hη (hw h) hrow⟩

end FromRows

/-- Accepted cap additions round upward. Mass and energy additions and the allowance round down.
The exact instance supplies ordinary addition and the real-valued budget. -/
structure RollingArithmetic where
  upperAdd : ℝ → ℝ → ℝ
  lowerAdd : ℝ → ℝ → ℝ
  allowance : ℝ → ℝ → ℝ → ℝ
  upperAdd_ge : ∀ x y, x + y ≤ upperAdd x y
  lowerAdd_le : ∀ x y, lowerAdd x y ≤ x + y
  lowerAdd_nonneg : ∀ {x y}, 0 ≤ x → 0 ≤ y → 0 ≤ lowerAdd x y
  allowance_le : ∀ {η z q}, 0 ≤ η → 0 ≤ z → 0 ≤ q → allowance η z q ≤ η * Real.sqrt (z * q)

noncomputable def RollingArithmetic.exact : RollingArithmetic where
  upperAdd := (· + ·)
  lowerAdd := (· + ·)
  allowance η z q := η * Real.sqrt (z * q)
  upperAdd_ge := fun _ _ ↦ le_rfl
  lowerAdd_le := fun _ _ ↦ le_rfl
  lowerAdd_nonneg := add_nonneg
  allowance_le := fun _ _ _ ↦ le_rfl

/-- Decisions are stored in the original, oldest-first order of the processed tiles. -/
structure RollingState (H E : Type*) where
  original : H → E
  selected : H → E
  cap : H → ℝ
  mass : H → ℝ
  energy : H → ℝ
  decisions : List TileMode

def RollingState.fromSuffix (num : H → E) (z q : H → ℝ) : RollingState H E where
  original := num
  selected := num
  cap := fun _ ↦ 0
  mass := z
  energy := q
  decisions := []

variable [Fintype H]

noncomputable def chooseMode (a : RollingArithmetic) (η : ℝ) (s : RollingState H E)
    (t : RollingTile H E) : TileMode :=
  sharedMode t.refinementBytes (fun h ↦ a.upperAdd (s.cap h) (t.coarseCap h))
    (fun h ↦ a.allowance η (a.lowerAdd (s.mass h) (t.mass h)) (a.lowerAdd (s.energy h) (t.energy h)))

/-- Every head uses the same selected reconstruction mode. Original and selected numerators
track the mathematical error while the cap includes outward additions. -/
noncomputable def advance [Add E] (a : RollingArithmetic) (η : ℝ) (s : RollingState H E)
    (t : RollingTile H E) : RollingState H E :=
  let mode := chooseMode a η s t
  { original := fun h ↦ s.original h + t.original h
    selected := fun h ↦ s.selected h + t.reconstruction mode h
    cap := fun h ↦ a.upperAdd (s.cap h) (t.charge mode h)
    mass := fun h ↦ a.lowerAdd (s.mass h) (t.mass h)
    energy := fun h ↦ a.lowerAdd (s.energy h) (t.energy h)
    decisions := mode :: s.decisions }

/-- The input list is in publication order. An exact suffix seeds the reverse scan. -/
noncomputable def scanNewest [Add E] (a : RollingArithmetic) (η : ℝ)
    (num : H → E) (z q : H → ℝ) (tiles : List (RollingTile H E)) : RollingState H E :=
  tiles.reverse.foldl (advance a η) (.fromSuffix num z q)

theorem scanNewest_cons [Add E] (a : RollingArithmetic) (η : ℝ) (num : H → E) (z q : H → ℝ)
    (t : RollingTile H E) (tiles : List (RollingTile H E)) :
    scanNewest a η num z q (t :: tiles) = advance a η (scanNewest a η num z q tiles) t := by
  simp [scanNewest, List.foldl_append]

/-- Each published tile has exactly one group decision in the returned trace. -/
theorem scanNewest_decisions_length [Add E] (a : RollingArithmetic) (η : ℝ)
    (num : H → E) (z q : H → ℝ) (tiles : List (RollingTile H E)) :
    (scanNewest a η num z q tiles).decisions.length = tiles.length := by
  induction tiles with
  | nil => rfl
  | cons t tiles ih => simpa only [scanNewest_cons, advance, List.length_cons] using congrArg (· + 1) ih

/-- Reconstruct the full semantic numerators from the chronological tiles and the returned trace.
In particular the decision at each position selects the same mode for every head. -/
theorem scanNewest_numerators [AddCommMonoid E] (a : RollingArithmetic) (η : ℝ)
    (num : H → E) (z q : H → ℝ) (tiles : List (RollingTile H E)) (h : H) :
    (scanNewest a η num z q tiles).original h = num h + (tiles.map fun t ↦ t.original h).sum ∧
    (scanNewest a η num z q tiles).selected h = num h +
      (List.zipWith (fun (t : RollingTile H E) m ↦ t.reconstruction m h)
        tiles (scanNewest a η num z q tiles).decisions).sum := by
  induction tiles with
  | nil => simp [scanNewest, RollingState.fromSuffix]
  | cons t tiles ih =>
    simp only [scanNewest_cons, advance, List.map_cons, List.zipWith_cons_cons, List.sum_cons,
      ih.1, ih.2]
    exact ⟨by ac_rfl, by ac_rfl⟩

/-- Lower-rounded mass and energy never exceed the suffix bounds plus the per-tile lower inputs. -/
theorem scanNewest_lower_totals [Add E] (a : RollingArithmetic) (η : ℝ)
    (num : H → E) (z q : H → ℝ) (tiles : List (RollingTile H E)) (h : H) :
    (scanNewest a η num z q tiles).mass h ≤ z h + (tiles.map fun t ↦ t.mass h).sum ∧
    (scanNewest a η num z q tiles).energy h ≤ q h + (tiles.map fun t ↦ t.energy h).sum := by
  induction tiles with
  | nil => simp [scanNewest, RollingState.fromSuffix]
  | cons t tiles ih =>
    simp only [scanNewest_cons, advance, List.map_cons, List.sum_cons]
    constructor
    · exact ((a.lowerAdd_le _ _).trans (add_le_add ih.1 (le_refl (t.mass h)))).trans_eq (by ac_rfl)
    · exact ((a.lowerAdd_le _ _).trans (add_le_add ih.2 (le_refl (t.energy h)))).trans_eq (by ac_rfl)

def RollingState.Encloses [NormedAddCommGroup E] (s : RollingState H E) : Prop :=
  ∀ h, ‖s.original h - s.selected h‖ ≤ s.cap h

/-- One step preserves the value-error cap even when the complete charge exceeds the gate. -/
theorem advance_error [NormedAddCommGroup E] (a : RollingArithmetic) (η : ℝ)
    (s : RollingState H E) (t : RollingTile H E) (hs : s.Encloses) (ht : t.Encloses) :
    (advance a η s t).Encloses := by
  intro h
  let mode := chooseMode a η s t
  change ‖(s.original h + t.original h) - (s.selected h + t.reconstruction mode h)‖ ≤
    a.upperAdd (s.cap h) (t.charge mode h)
  calc
    _ = ‖(s.original h - s.selected h) + (t.original h - t.reconstruction mode h)‖ := by
      congr 1
      abel
    _ ≤ _ := (norm_add_le _ _).trans ((add_le_add (hs h) (ht mode h)).trans (a.upperAdd_ge _ _))

/-- Unconditional numerical invariant for the actual newest-first sequence of chosen modes. -/
theorem scanNewest_error [NormedAddCommGroup E] (a : RollingArithmetic) (η : ℝ)
    (num : H → E) (z q : H → ℝ) (tiles : List (RollingTile H E))
    (ht : ∀ t ∈ tiles, t.Encloses) : (scanNewest a η num z q tiles).Encloses := by
  apply List.foldlRecOn (motive := RollingState.Encloses)
  · intro h
    simp [RollingState.fromSuffix]
  · intro s hs t ht'
    exact advance_error a η s t hs (ht t (List.mem_reverse.mp ht'))

/-- Two-term Cauchy–Schwarz, valid also when either block has zero mass or energy. -/
theorem sqrt_mass_energy_add {z q z' q' : ℝ}
    (hz : 0 ≤ z) (hq : 0 ≤ q) (hz' : 0 ≤ z') (hq' : 0 ≤ q') :
    Real.sqrt (z * q) + Real.sqrt (z' * q') ≤ Real.sqrt ((z + z') * (q + q')) := by
  let f : Bool → ℝ := fun b ↦ if b then z else z'
  let g : Bool → ℝ := fun b ↦ if b then q else q'
  have hf (b : Bool) : 0 ≤ f b := by cases b <;> simp [f, hz, hz']
  have hg (b : Bool) : 0 ≤ g b := by cases b <;> simp [g, hq, hq']
  have hcs := Real.sum_sqrt_mul_sqrt_le Finset.univ hf hg
  rw [Real.sqrt_mul hz, Real.sqrt_mul hz', Real.sqrt_mul (add_nonneg hz hz')]
  simpa [Fintype.sum_bool, f, g, add_comm] using hcs

def RollingState.WithinBudget (s : RollingState H E) (η : ℝ) : Prop :=
  ∀ h, 0 ≤ s.mass h ∧ 0 ≤ s.energy h ∧ s.cap h ≤ η * Real.sqrt (s.mass h * s.energy h)

/-- Unanimous coarse acceptance is tested on the updated mass and energy. On a complete choice,
even a head that voted for coarse remains in budget by the two-block inequality. -/
theorem advance_ideal_budget [Add E] {η : ℝ} (hη : 0 ≤ η)
    (s : RollingState H E) (t : RollingTile H E) (hs : s.WithinBudget η) (ht : t.IdealBudget η) :
    (advance .exact η s t).WithinBudget η := by
  intro h
  obtain ⟨hz, hq, hcap⟩ := hs h
  obtain ⟨hz', hq', hfull⟩ := ht h
  refine ⟨add_nonneg hz hz', add_nonneg hq hq', ?_⟩
  change s.cap h + t.charge (chooseMode .exact η s t) h ≤
    η * Real.sqrt ((s.mass h + t.mass h) * (s.energy h + t.energy h))
  cases hc : chooseMode .exact η s t with
  | coarse => exact ((sharedMode_coarse_iff ..).mp hc).2 h
  | complete =>
    calc
      _ ≤ _ := add_le_add hcap hfull
      _ = η * (Real.sqrt (s.mass h * s.energy h) + Real.sqrt (t.mass h * t.energy h)) :=
        (mul_add ..).symm
      _ ≤ _ := mul_le_mul_of_nonneg_left (sqrt_mass_energy_add hz hq hz' hq') hη

theorem scanNewest_ideal_invariant [Add E] {η : ℝ} (hη : 0 ≤ η) (num : H → E) (z q : H → ℝ)
    (hz : ∀ h, 0 ≤ z h) (hq : ∀ h, 0 ≤ q h) (tiles : List (RollingTile H E))
    (ht : ∀ t ∈ tiles, t.IdealBudget η) : (scanNewest .exact η num z q tiles).WithinBudget η := by
  unfold scanNewest
  apply List.foldlRecOn (motive := fun s : RollingState H E ↦ s.WithinBudget η)
  · intro h
    exact ⟨hz h, hq h, mul_nonneg hη (Real.sqrt_nonneg _)⟩
  · intro s hs t ht'
    exact advance_ideal_budget hη s t hs (ht t (List.mem_reverse.mp ht'))

theorem scanNewest_exact_totals [Add E] (η : ℝ) (num : H → E) (z q : H → ℝ)
    (tiles : List (RollingTile H E)) (h : H) :
    (scanNewest .exact η num z q tiles).mass h = z h + (tiles.map fun t ↦ t.mass h).sum ∧
    (scanNewest .exact η num z q tiles).energy h = q h + (tiles.map fun t ↦ t.energy h).sum := by
  induction tiles with
  | nil => simp [scanNewest, RollingState.fromSuffix]
  | cons t tiles ih =>
    rw [scanNewest_cons]
    change (scanNewest .exact η num z q tiles).mass h + t.mass h = _ ∧
      (scanNewest .exact η num z q tiles).energy h + t.energy h = _
    simp only [ih.1, ih.2, List.map_cons, List.sum_cons]
    exact ⟨by abel, by abel⟩

/-- The exact final cap fits the allowance of the full original mass and energy, including the
suffix. For row-constructed ideal tiles the two added terms are the sums over those original rows. -/
theorem scanNewest_ideal_budget [Add E] {η : ℝ} (hη : 0 ≤ η) (num : H → E) (z q : H → ℝ)
    (hz : ∀ h, 0 ≤ z h) (hq : ∀ h, 0 ≤ q h) (tiles : List (RollingTile H E))
    (ht : ∀ t ∈ tiles, t.IdealBudget η) (h : H) :
    (scanNewest .exact η num z q tiles).cap h ≤ η * Real.sqrt
      ((z h + (tiles.map fun t ↦ t.mass h).sum) * (q h + (tiles.map fun t ↦ t.energy h).sum)) := by
  have htotal := scanNewest_exact_totals η num z q tiles h
  rw [← htotal.1, ← htotal.2]
  exact (scanNewest_ideal_invariant hη num z q hz hq tiles ht h).2.2

end KVReads.RollingValue
