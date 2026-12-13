module

public import KVReads.Li.Marks.Tape
public import KVReads.SharedMarks.ChargedBitsGrid

/-!
# One finite-precision gap pass

The unchanged gap loop starts with no previously paid positions. Its
budget is the length of the block. A successful execution cannot run
out of addresses and uses at most one more draw than the proposal count.
-/

@[expose] public section

open MeasureTheory Set

namespace KVReads.Li.Marks

open SharedMarks ChargedBits ChargedRefinement ChargedDiscovery

variable {m H p : ℕ} {c : ℚ} {z : Seed m}

/-- The prefix at a request is addressed by its serial number. -/
def draw (c : ℚ) (b : ℕ) (x : Bits m) (j s : ℕ) : Option ℕ :=
  if h : j < m+1 then
    (packedStage (1-c) s b (readPrefix (x.gap ⟨j,h⟩) b)).1
  else none

def toRow (m i : ℕ) : Option (Fin m) :=
  if h : i < m then some ⟨i,h⟩ else none

def decode (m : ℕ) (result : Funded × ℕ) : Option (List (Fin m) × ℕ) :=
  match result.1 with
  | .complete rows => some (rows.filterMap (toRow m), result.2)
  | .dense _ _ => none

def gaps (c : ℚ) (b : ℕ) (x : Bits m) : Option (List (Fin m) × ℕ) :=
  (tryBand [] (draw c b x) m 0 m 0).bind (decode m)

noncomputable def chosen (c : ℚ) (z : Seed m) : List (Fin m) :=
  (List.finRange m).filter (flag c z)

theorem chosen_nodup (c : ℚ) (z : Seed m) : (chosen c z).Nodup :=
  (List.nodup_finRange m).filter _

theorem chosen_mem (hz : Coupled c z) (i : Fin m) :
    i ∈ chosen c z ↔ tape c z i ≤ (c:ℝ) := by
  simp [chosen, hz.agrees]

noncomputable def idealDraw (c : ℚ) (z : Seed m) (j s : ℕ) :=
  inverse (1 - (c:ℝ)) (tapeAt (z.1 0) j) s

noncomputable def requests (c : ℚ) (z : Seed m) :=
  (streamBand [] (idealDraw c z) m 0 m 0).2

private theorem project_finite (f : Fin m → Bool) :
    emitFunded [] (Gaps.encode (List.ofFn f)) 0 m =
      .complete (((List.finRange m).filter f).map Fin.val) := by
  let atIndex (j : ℕ) := if h : j < m then f ⟨j,h⟩ else false
  have hp : (List.finRange m).map Fin.val = List.range' 0 m := by
    apply List.ext_getElem <;> simp
  have hf : atIndex ∘ Fin.val = f := by
    funext i
    simp [atIndex]
  have h := full_band_eq m m (fun _ => false) atIndex
  simp only [Bool.not_false, List.filter_false, List.filter_true] at h
  simp only [← hp, List.map_map, hf, List.filter_map] at h
  rw [List.ofFn_eq_map, h]
  apply fund_complete
  simpa using List.length_filter_le f (List.finRange m)

private theorem stream_result (hc : 0 < c) (hc1 : c ≤ 1) (z : Seed m) :
    streamBand [] (idealDraw c z) m 0 m 0 =
      (.complete ((chosen c z).map Fin.val), requests c z) := by
  refine Prod.ext ?_ rfl
  exact (stream_drawBits (q:=1-(c:ℝ)) (by exact_mod_cast survival_nonneg hc1)
    (by exact_mod_cast survival_unit hc) [] m (m+1) m 0 (z.1 0)).trans (project_finite _)

theorem requests_le (hc : 0 < c) (hc1 : c ≤ 1) (z : Seed m) :
    requests c z ≤ (chosen c z).length + 1 := by
  have h := streamBand_cost [] (idealDraw c z) m 0 m 0
  rw [stream_result hc hc1 z] at h
  simpa using h.2

/-- Even if unused slots are ambiguous, every returned prefix of the loop
agrees with the real inverse on the reached requests. -/
private theorem tryBand_sound (d : ℕ → ℕ → Option ℕ) (e : ℕ → ℕ → ℕ)
    (hd : ∀ j s a, d j s = some a → a = e j s) (budget pos s j : ℕ)
    {out : Funded × ℕ} (h : tryBand [] d budget pos s j = some out) :
    out = streamBand [] e budget pos s j := by
  induction budget generalizing pos s j out with
  | zero =>
    by_cases hs : s = 0
    · simpa [tryBand, streamBand, hs] using h.symm
    cases hh : d j s with
    | none => simp [tryBand, hs, hh] at h
    | some a =>
      obtain rfl := hd j s a hh
      by_cases hg : e j s < s <;> simpa [tryBand, streamBand, hs, hh, hg] using h.symm
  | succ budget ih =>
    rw [tryBand] at h
    rw [streamBand]
    by_cases hs : s = 0
    · simpa [hs] using h.symm
    cases hh : d j s with
    | none => simp [hs, hh] at h
    | some a =>
      obtain rfl := hd j s a hh
      by_cases hg : e j s < s
      · cases ht : tryBand [] d budget (pos+e j s+1) (s-(e j s+1)) (j+1) with
        | none => simp [hs, hh, hg, ht] at h
        | some y =>
          rw [ih _ _ _ ht] at ht
          simpa [hs, hh, hg, ht] using h.symm
      · simpa [hs, hh, hg] using h.symm

private theorem draw_eq (hz : Coupled c z) (b s : ℕ) (j : Fin (m+1)) :
    draw c b (digits z) j.val s =
      gapStage (1-c) s b (prefixWord b (z.1 0 j)) := by
  simp only [draw, j.isLt, ↓reduceDIte, digits, readPrefix_uniform _ (hz.gap j),
    packedStage_value, packedAnswer_eq]

private theorem draw_sound (hc : 0 < c) (hc1 : c ≤ 1) (hz : Coupled c z)
    (b j s a : ℕ) (h : draw c b (digits z) j s = some a) : a = idealDraw c z j s := by
  by_cases hj : j < m+1
  · let i : Fin (m+1) := ⟨j,hj⟩
    rw [draw_eq hz b s i] at h
    have he := gapStage_sound (survival_nonneg hc1) (survival_unit hc) s b (z.1 0 i) h
    simpa [idealDraw, tapeAt, hj, unitSeed, hz.gap, i] using he
  · simp [draw, hj] at h

/-- Failure certificate for a block. The suffix may depend on all earlier
gaps. This event is uniform over its possible lengths. -/
noncomputable def badGap (c : ℚ) (m r : ℕ) : Set (Seed m) :=
  ⋃ j : Fin (m+1), {z | z.1 0 j ∈ gapAmbiguity (1-c) m (3 * addressBits m + r)}

theorem gaps_spec (hc : 0 < c) (hc1 : c ≤ 1) (hz : Coupled c z) (r : ℕ) :
    gaps c (precision m r) (digits z) = some (chosen c z, requests c z) ∨
    (gaps c (precision m r) (digits z) = none ∧ z ∈ badGap c m r) := by
  let d := draw c (precision m r) (digits z)
  let e := idealDraw c z
  have hds := draw_sound hc hc1 hz (precision m r)
  change (tryBand [] d m 0 m 0).bind (decode m) = _ ∨
    ((tryBand [] d m 0 m 0).bind (decode m) = _ ∧ _)
  cases h : tryBand [] d m 0 m 0 with
  | some out =>
    have he := tryBand_sound d e hds m 0 m 0 h
    rw [he, stream_result hc hc1 z]
    have hf : toRow m ∘ Fin.val = (some : Fin m → Option (Fin m)) := by
      funext i
      simp [toRow]
    left
    simp only [Option.bind_some, decode, List.filterMap_map, hf, List.filterMap_some]
  | none =>
    right
    refine ⟨rfl, ?_⟩
    by_contra hgood
    have forces (j : ℕ) (hj : j < m+1) (s : ℕ) (hs : s ≤ m) : d j s = some (e j s) := by
      cases hjs : d j s with
      | some a => exact congrArg some (hds j s a hjs)
      | none =>
        apply (hgood (mem_iUnion.mpr ⟨⟨j,hj⟩, s, hs, ?_⟩)).elim
        rw [← show precision m r = 2 * addressBits m + 5 + (3 * addressBits m + r) by
          unfold precision; omega, ← draw_eq hz _ _ ⟨j,hj⟩]
        exact hjs
    have he := tryBand_eq m [] d e forces m 0 m 0 (by simp)
    rw [h] at he
    contradiction

end KVReads.Li.Marks
