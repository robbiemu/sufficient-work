module

public import KVReads.Halfspace.Tree.Prepare
public import KVReads.Halfspace.Sampling.Geometry

/-!
# A concrete sample source for the recursive writer

Try the first and last original positions, then a prefix of at most eight
positions. Each attempt must pass the same full pair test. If both fail,
use the capped sampler and its streaming fallback. The two small attempts
and final publication are covered in the base price. The paid sampler
returns both its chosen keys and its charge in a single call.
-/

@[expose] public section

namespace KVReads.Halfspace.Tree

open Geometry (Key PairCheck)
open Sampling (sampleSize Tape)

variable {n d : ℕ}

/-- Per-level independent node tapes. Nodes at the same depth have
disjoint nonempty row sets and hence distinct least original IDs. Only
the component for the actual representative and node size is inspected. -/
abbrev LevelTape (n : ℕ) := Fin n → (p : Fin (n + 1)) → Tape p.val sampleSize

def nodeSize (rows : Finset (Fin n)) : Fin (n + 1) :=
  ⟨rows.card, Nat.lt_succ_of_le (by simpa using Finset.card_le_univ rows)⟩

def localTape (s : LevelTape n) (rows : Finset (Fin n)) (hm : 0 < rows.card) :
    Tape rows.card sampleSize :=
  s (representative rows hm) (nodeSize rows)

structure Accepted (K : Fin n → Key d) (rows : Finset (Fin n)) where
  sample : List (Key d)
  cap : sample.length ≤ 2 ^ 27
  passed : PairCheck K rows (Geometry.publish sample)
  source : ∀ u ∈ sample, ∃ i ∈ rows, K i = u

def checkIds (K : Fin n → Key d) (rows : Finset (Fin n)) (ids : List (Fin n))
    (short : ids.length ≤ 2 ^ 27) (inside : ∀ i ∈ ids, i ∈ rows) :
    Option (Accepted K rows) :=
  if passed : PairCheck K rows (Geometry.publish (ids.map K)) then
    some ⟨ids.map K, by rw [List.length_map]; exact short, passed, by
      intro u hu
      obtain ⟨i, hi, eq⟩ := List.mem_map.mp hu
      exact ⟨i, inside i hi, eq⟩⟩
  else none

def smallSample (K : Fin n → Key d) (rows : Finset (Fin n)) (hm : 0 < rows.card) :
    Option (Accepted K rows) :=
  let nonempty := Finset.card_pos.mp hm
  let ends := [rows.min' nonempty, rows.max' nonempty]
  match checkIds K rows ends (by change 2 ≤ 2 ^ 27; decide) (by
    intro i hi
    simp only [ends, List.mem_cons, List.not_mem_nil, or_false] at hi
    rcases hi with rfl | rfl
    · exact rows.min'_mem _
    · exact rows.max'_mem _) with
  | some accepted => some accepted
  | none =>
    checkIds K rows ((rows.sort (· ≤ ·)).take 8)
      (by rw [List.length_take]; exact (min_le_left ..).trans (by decide))
      (fun _ hi => (Finset.mem_sort _).mp (List.mem_of_mem_take hi))

def selectSample (rate : ℕ) (K : Fin n → Key d) (rows : Finset (Fin n))
    (hm : 0 < rows.card) (hd : d ≤ 128) (tape : Tape rows.card sampleSize) :
    Accepted K rows × ℕ :=
  match smallSample K rows hm with
  | some accepted => (accepted, 0)
  | none =>
    let price := rows.card * rate
    let pair := Sampling.drawWithBill K rows hm hd price price tape
    let ok := Sampling.draw_spec K rows hm hd tape
    (⟨pair.1,
      by simp only [pair, Sampling.drawWithBill_eq]; exact ok.1,
      by simp only [pair, Sampling.drawWithBill_eq]; exact ok.2,
      by simp only [pair, Sampling.drawWithBill_eq]; exact Sampling.draw_keys K rows hm hd tape⟩,
      pair.2)

theorem selectSample_price (rate : ℕ) (K : Fin n → Key d) (rows : Finset (Fin n))
    (hm : 0 < rows.card) (hd : d ≤ 128) (tape : Tape rows.card sampleSize) :
    (selectSample rate K rows hm hd tape).2 ≤
      Sampling.drawBill K rows hm (rows.card * rate) (rows.card * rate) tape := by
  unfold selectSample
  split
  · exact Nat.zero_le _
  · simp only [Sampling.drawWithBill_eq, le_refl]

/-- Eagerly copy sampled keys. The published header cannot retain a
function accessing source rows or an unevaluated coordinate projection. -/
@[noinline] def copyKeys (sample : List (Key d)) : List (Vector ℤ d) :=
  sample.map Vector.ofFn

theorem copies_eq (sample : List (Key d)) : (copyKeys sample).map lookup = sample := by
  simp [copyKeys, List.map_map, Function.comp_def]

def pageSupply (K : Fin n → Key d) (hd : d ≤ 128) (rate : ℕ) :
    Supply K (LevelTape n) :=
  fun tapes rows hm =>
    let m := Geometry.Mask.build K rows (Finset.card_pos.mp hm)
    let valid := Geometry.Mask.build_valid K rows (Finset.card_pos.mp hm)
    -- Resolve the page address once. Partially applying localTape here
    -- would repeat the representative and cardinality scans on every word.
    let r := representative rows hm
    let p := nodeSize rows
    let result := selectSample rate (fun i => m.project (K i)) rows hm
      (valid.width_le.trans hd) (tapes r p)
    let keys := (copyKeys result.1.sample).map lookup
    verified K rows hd m valid keys
      (by simp only [keys, copies_eq]; exact result.1.cap)
      (by simp only [keys, copies_eq]; exact result.1.passed)
      (by simp only [keys, copies_eq]; exact result.1.source)
      result.2

end KVReads.Halfspace.Tree
