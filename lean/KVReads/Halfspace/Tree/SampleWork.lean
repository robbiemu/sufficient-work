module

public import KVReads.Halfspace.Tree.Live

/-!
# Pricing sample selection on actual writer inputs

Both deterministic probes are prepaid, including full rejection checks.
The random sampler is billed exactly when those probes failed. Its
instrumented execution has the same receipt as the writer's selected
draw. Publication is priced separately, even after a successful probe.
-/

@[expose] public section

namespace KVReads.Halfspace.Tree

open Geometry (Key)
open Sampling (sampleSize Tape)

variable {n d B N : ℕ} {K : Fin n → Key d} {rows : Finset (Fin n)}

theorem Live.probe (live : Live K N B rows) (hm : 0 < rows.card) (hd : d ≤ 128)
    (ids : List (Fin n)) (short : ids.length ≤ 2^27) (inside : ∀ i ∈ ids, i ∈ rows) :
    Geometry.writerPrice K rows (ids.map K) ≤ rows.card * rates.geometric B := by
  apply Geometry.writerPrice_le K rows _ hd (by rw [List.length_map]; exact short) hm
    (live.size.trans live.endpoint) live.keys
  intro u hu
  obtain ⟨i, hi, rfl⟩ := List.mem_map.mp hu
  exact live.keys i (inside i hi)

/-- Include both the endpoint and short-prefix geometric checks,
irrespective of which deterministic test actually succeeds. -/
def shortWork (K : Fin n → Key d) (rows : Finset (Fin n)) (hm : 0 < rows.card) : ℕ :=
  let nonempty := Finset.card_pos.mp hm
  let ends := [rows.min' nonempty, rows.max' nonempty]
  let front := (rows.sort (· ≤ ·)).take 8
  Geometry.writerPrice K rows (ends.map K) + Geometry.writerPrice K rows (front.map K)

theorem shortWork_le (live : Live K N B rows) (hm : 0 < rows.card) (hd : d ≤ 128) :
    shortWork K rows hm ≤ rows.card * rates.geometric B + rows.card * rates.geometric B := by
  refine Nat.add_le_add (live.probe hm hd _ (by change 2 ≤ 2^27; decide) ?_)
    (live.probe hm hd _ (by rw [List.length_take]; exact (min_le_left ..).trans (by decide)) ?_)
  · intro i hi
    simp only [List.mem_cons, List.not_mem_nil, or_false] at hi
    rcases hi with rfl | rfl
    · exact rows.min'_mem _
    · exact rows.max'_mem _
  · exact fun _ hi => (Finset.mem_sort _).mp (List.mem_of_mem_take hi)

/-- Only a missed pair of deterministic probes enters the finite-bit
algorithm. The measured call includes all attempted tuples. -/
def sampleWork (K : Fin n → Key d) (rows : Finset (Fin n)) (hm : 0 < rows.card)
    (N : ℕ) (t : Tape rows.card sampleSize) : ℕ :=
  match smallSample K rows hm with
  | some _ => 0
  | none => (Sampling.measuredDraw K rows hm N t).2

theorem sampleWork_le (live : Live K N B rows) (hm : 0 < rows.card) (hd : d ≤ 128)
    (t : Tape rows.card sampleSize) :
    let rate := Sampling.samplerRate N + rates.geometric B
    sampleWork K rows hm N t ≤ (selectSample rate K rows hm hd t).2 := by
  intro rate
  cases selected : smallSample K rows hm with
  | some accepted =>
    simp only [sampleWork, selectSample, selected, le_refl]
  | none =>
    simp only [sampleWork, selectSample, selected, Sampling.drawWithBill_eq]
    exact (Sampling.measured_draw_spec K rows hm hd live.size live.endpoint live.keys t).2

/-- Under a missed pair of probes, the metered tuple gives exactly the
original vectors handed to the writer. This includes fallback success. -/
theorem measured_keys (live : Live K N B rows) (hm : 0 < rows.card) (hd : d ≤ 128)
    (miss : smallSample K rows hm = none) (t : Tape rows.card sampleSize) :
    let rate := Sampling.samplerRate N + rates.geometric B
    (selectSample rate K rows hm hd t).1.sample =
      Sampling.gather K (Sampling.orderedRows rows) (Sampling.measuredDraw K rows hm N t).1.sample := by
  intro rate
  simp only [selectSample, miss, Sampling.drawWithBill_eq, Sampling.gather_eq,
    (Sampling.measured_draw_spec K rows hm hd live.size live.endpoint live.keys t).1]
  rfl

namespace Advice

def projected (a : Advice K rows) (i : Fin n) : Key a.mask.width := a.mask.project (K i)

def sign (a : Advice K rows) (i : Fin n) : Geometry.Label a.mask.width :=
  Geometry.signature a.header (a.projected i)

theorem sample_fits (a : Advice K rows) (live : Live K N B rows) :
    ∀ u ∈ a.header.sample, ∀ j, (u j).natAbs ≤ 2^B := by
  intro u hu
  obtain ⟨i, hi, rfl⟩ := a.source u hu
  exact (live.project a.mask).keys i hi

theorem publication (a : Advice K rows) (live : Live K N B rows)
    (hm : 0 < rows.card) (hd : d ≤ 128) :
    Geometry.writerPrice a.projected rows a.header.sample ≤ rows.card * rates.geometric B :=
  Geometry.writerPrice_le _ _ _ (a.valid.width_le.trans hd) a.cap hm
    (live.size.trans live.endpoint) (live.project a.mask).keys (a.sample_fits live)

/-- Price the heaviest actual classification and label comparison. -/
def signRate (a : Advice K rows) : ℕ :=
  rows.sup fun i => Geometry.signaturePrice a.header (a.projected i)

theorem signRate_le (a : Advice K rows) (live : Live K N B rows) (hd : d ≤ 128) :
    a.signRate ≤ rates.geometric B := by
  refine Finset.sup_le fun i hi => ?_
  rw [a.built]
  exact Geometry.signaturePrice_le _ _ (a.valid.width_le.trans hd) a.cap
    (a.sample_fits live) ((live.project a.mask).keys i hi)

end Advice

end KVReads.Halfspace.Tree
