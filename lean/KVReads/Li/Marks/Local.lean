module

public import KVReads.Li.Marks.Gaps

/-!
# Resolving all tests from the same local prefix

The comparison thresholds are allowed to exceed one. A returned bit
certifies the weak inequality, including when the row is a sure hit.
Every uncertain answer causes the block to retry on the same streams.
-/

@[expose] public section

open MeasureTheory Set
open scoped ENNReal

namespace KVReads.Li.Marks

open SharedMarks ChargedBits ChargedRefinement

variable {m H p : ℕ} {c : ℚ} {z : Seed m}
  {box : Boxes m H} {cut : Fin m → Fin H → ℝ}

/-- Endpoints supplied by the caller's rational enclosure program. -/
def enclosure (box : Boxes m H) (b : ℕ) (i : Fin m) (h : Fin H) : Box :=
  let endpoints := box b i h
  ⟨endpoints.1, endpoints.2⟩

def compareAt (box : Boxes m H) (b : ℕ) (i : Fin m) (code : ℤ) (h : Fin H) : Option Bool :=
  certify (cellBox b code) (enclosure box b i h)

/-- The one addressed prefix is read once. Materialize the test results
before checking for uncertainty and collecting the successful tests. -/
def row (box : Boxes m H) (b : ℕ) (x : Bits m) (i : Fin m) :
    Option (Fin m × Finset (Fin H)) :=
  let code := readPrefix (x.mark i) b
  let checks := (List.finRange H).map fun h => (h, compareAt box b i code h)
  if checks.any (fun t => t.2.isNone) then none
  else some (i, (checks.filterMap fun t => if t.2 = some true then some t.1 else none).toFinset)

/-- This list is used only for the statement and proof of agreement. -/
noncomputable def idealRow (cut : Fin m → Fin H → ℝ) (u : Fin m → ℝ) (i : Fin m) :=
  (i, Finset.univ.filter fun h => u i ≤ cut i h)

noncomputable def ambiguous (box : Boxes m H) (b : ℕ) (i : Fin m) : Set ℝ :=
  {w | ∃ h, compareAt box b i (prefixWord b w) h = none}

noncomputable def badLocal (box : Boxes m H) (r : ℕ) : Set (Seed m) :=
  ⋃ i : Fin m, {z | z.2 0 i ∈ ambiguous box (precision m r) i}

theorem ambiguous_measurable (box : Boxes m H) (b : ℕ) (i : Fin m) :
    MeasurableSet (ambiguous box b i) :=
  measurable_prefix_event b (fun code => ∃ h, compareAt box b i code h = none)

theorem ambiguous_mass (hv : Valid c p cut box) (b : ℕ) (i : Fin m) :
    intervalLaw 0 1 (ambiguous box b i) ≤ ENNReal.ofReal (4 * (H:ℝ) / 2^b) := by
  have hc (h : Fin H) : (enclosure box b i h).Contains (cut i h / c) :=
    ⟨hv.lower b i h, hv.upper b i h⟩
  have hw (h : Fin H) : (enclosure box b i h).width ≤ ulp b := by
    simpa [Box.width, enclosure, ulp, scale] using hv.width b i h
  simpa only [Fintype.card_fin, ambiguous, compareAt] using mark_stage_tail _ _ b hc hw

private theorem cell_support (b : ℕ) (w : ℝ) :
    (cellBox b (prefixWord b w)).Contains w := by
  have h := prefix_mem b w
  dsimp [Box.Contains, cellBox, scale]
  push_cast
  exact ⟨h.1.le, h.2⟩

private theorem compare_exact (hv : Valid c p cut box)
    (b : ℕ) (i : Fin m) (hi : flag c z i = true)
    (h : Fin H) {v : Bool} (hs : compareAt box b i (prefixWord b (z.2 0 i)) h = some v) :
    v = decide (tape c z i ≤ cut i h) := by
  have hc : (enclosure box b i h).Contains (cut i h / c) :=
    ⟨hv.lower b i h, hv.upper b i h⟩
  rw [certify_sound (cell_support _ _) hc hs, flag_mark _ _ _ hi, mul_comm]
  simp only [le_div_iff₀ (by exact_mod_cast hv.positive : (0:ℝ) < c)]

theorem row_spec (hv : Valid c p cut box) (hz : Coupled c z) (r : ℕ)
    (i : Fin m) (hi : i ∈ chosen c z) :
    row box (precision m r) (digits z) i = some (idealRow cut (tape c z) i) ∨
    (row box (precision m r) (digits z) i = none ∧ z ∈ badLocal box r) := by
  let b := precision m r
  let code := prefixWord b (z.2 0 i)
  have hf : flag c z i = true := (List.mem_filter.mp hi).2
  by_cases hbad : ∃ h, compareAt box b i code h = none
  · right
    refine ⟨?_, mem_iUnion.mpr ⟨i,hbad⟩⟩
    obtain ⟨h,ht⟩ := hbad
    simp [row, digits, readPrefix_uniform _ (hz.localSeed i), List.any_eq_true,
      show ∃ h, compareAt box b i code h = none from ⟨h,ht⟩, ← show b = precision m r from rfl,
      ← show code = prefixWord b (z.2 0 i) from rfl]
  left
  have he (h : Fin H) : compareAt box b i code h = some (decide (tape c z i ≤ cut i h)) := by
    cases htest : compareAt box b i code h with
    | none => exact (hbad ⟨h,htest⟩).elim
    | some v => exact congrArg some (compare_exact hv b i hf h htest)
  change row box b (digits z) i = _
  dsimp only [code] at he
  simp [row, digits, readPrefix_uniform _ (hz.localSeed i), he, idealRow]
  ext h
  simp [List.mem_filterMap]

end KVReads.Li.Marks
