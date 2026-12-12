module

public import KVReads.Halfspace.Geometry.Existence
public import KVReads.Halfspace.Sampling.Cost
public import Mathlib.Data.Finset.Sort

/-! Instantiate the finite-tape writer with the geometric pair test. Only
sample slots need lookup in the sorted list of original IDs. The separator
test scans the original node rows, including repeated numerical keys. -/

@[expose] public section

namespace KVReads.Halfspace.Sampling

open scoped BigOperators
open Geometry (Key PairCheck publish drawKeys)

variable {n d : ℕ} (K : Fin n → Key d) (rows : Finset (Fin n))

/-- Uniform positions in this node refer to original row IDs. -/
def nodeKeys : Fin rows.card → Key d :=
  let ids := (rows.orderIsoOfFin rfl).toEquiv
  fun i => K (ids i)

def test {s : ℕ} (ω : Draw rows.card s) : Bool :=
  decide (PairCheck K rows (publish (drawKeys (nodeKeys K rows) ω)))

theorem test_iff {s : ℕ} (ω : Draw rows.card s) :
    test K rows ω = true ↔ PairCheck K rows (publish (drawKeys (nodeKeys K rows) ω)) :=
  by rw [test, decide_eq_true_eq]

theorem test_reject_lt_half (hm : 0 < rows.card) (hd : d ≤ 128) :
    chance (fun ω : Draw rows.card sampleSize => test K rows ω = false) < 1/2 := by
  refine lt_of_eq_of_lt (chance_congr ?_) (Geometry.reject_lt_half K rows hm hd
    (rows.orderIsoOfFin rfl).toEquiv)
  intro ω
  rw [← Bool.not_eq_true, test_iff]
  rfl

theorem test_has_witness (hm : 0 < rows.card) (hd : d ≤ 128) :
    ∃ ω : Draw rows.card sampleSize, test K rows ω = true := by
  obtain ⟨ω, hω⟩ := exists_passing hm (Nat.succ_pos d) (by omega)
    (Geometry.intersection (nodeKeys K rows)) (Geometry.separates (nodeKeys K rows))
  refine ⟨ω, ?_⟩
  rw [test_iff]
  exact (Geometry.pairCheck_reindex K rows (rows.orderIsoOfFin rfl).toEquiv _).mp
    ((Geometry.passes_iff_pairCheck _ _).mp hω)

def drawReceipt (hm : 0 < rows.card) (t : Tape rows.card sampleSize) : Receipt rows.card sampleSize :=
  run hm (test K rows) t

def draw (hm : 0 < rows.card) (_hd : d ≤ 128) (t : Tape rows.card sampleSize) : List (Key d) :=
  drawKeys (nodeKeys K rows) (drawReceipt K rows hm t).sample

def drawBill (hm : 0 < rows.card) (a b : ℕ) (t : Tape rows.card sampleSize) : ℕ :=
  bill a b (drawReceipt K rows hm t)

/-- Build the ordered table once, before trying any node samples.
Indexing the resulting vector is cheaper than the sequential walk in the bill. -/
@[noinline] def orderedRows : Vector (Fin n) rows.card :=
  ⟨(rows.sort (· ≤ ·)).toArray, by simp⟩

theorem orderedRows_get (i : Fin rows.card) :
    (orderedRows rows)[i] = rows.orderEmbOfFin rfl i := by
  simp [orderedRows, Finset.orderEmbOfFin_apply]

/-- Make all sample positions strict before asking for coordinates. -/
@[noinline] def selected {m s : ℕ} (ids : Vector (Fin n) m) (ω : Draw m s) :=
  List.ofFn fun j => ids[ω j]

@[noinline] def frozen (xs : List (Fin n)) : List (Vector ℤ d) :=
  xs.map fun i => Vector.ofFn (K i)

def gather {m s : ℕ} (ids : Vector (Fin n) m) (ω : Draw m s) : List (Key d) :=
  (frozen K (selected ids ω)).map fun k j => k[j]

theorem gather_eq {s : ℕ} (ω : Draw rows.card s) :
    gather K (orderedRows rows) ω = drawKeys (nodeKeys K rows) ω := by
  simp only [gather, frozen, selected, List.map_ofFn, Function.comp_def, drawKeys]
  congr 1
  funext i j
  rw [orderedRows_get]
  simp [nodeKeys]

def gatheredTest {s : ℕ} (ids : Vector (Fin n) rows.card) (ω : Draw rows.card s) :=
  decide (PairCheck K rows (publish (gather K ids ω)))

theorem gatheredTest_eq {s : ℕ} : gatheredTest K rows (s := s) (orderedRows rows) =
    test K rows := by
  funext ω
  simp only [gatheredTest, test, gather_eq]

/-- Execute the sampler once. Each test gathers its keys from the one
ordered table. The final gather reads the winning keys again for publication. -/
def drawWithBill (hm : 0 < rows.card) (_hd : d ≤ 128) (a b : ℕ)
    (t : Tape rows.card sampleSize) : List (Key d) × ℕ :=
  let ids := orderedRows rows
  let r := run hm (gatheredTest K rows ids) t
  (gather K ids r.sample, bill a b r)

theorem drawWithBill_eq (hm : 0 < rows.card) (hd : d ≤ 128) (a b : ℕ)
    (t : Tape rows.card sampleSize) :
    drawWithBill K rows hm hd a b t = (draw K rows hm hd t, drawBill K rows hm a b t) := by
  simp only [drawWithBill, gatheredTest_eq, gather_eq, draw, drawReceipt, drawBill]

/-- Every tape produces a bounded sample that passes the actual geometric
check, including tapes leading to exhaustive fallback. -/
theorem draw_spec (hm : 0 < rows.card) (hd : d ≤ 128) (t : Tape rows.card sampleSize) :
    (draw K rows hm hd t).length ≤ 2^27 ∧
    PairCheck K rows (publish (draw K rows hm hd t)) := by
  refine ⟨List.length_ofFn.le, ?_⟩
  have h := run_passes hm (test K rows) (test_has_witness K rows hm hd) t
  exact (test_iff K rows _).mp h

theorem draw_keys (hm : 0 < rows.card) (hd : d ≤ 128) (t : Tape rows.card sampleSize) :
    ∀ k ∈ draw K rows hm hd t, ∃ i ∈ rows, K i = k := by
  intro k hk
  obtain ⟨j, rfl⟩ := List.mem_ofFn.mp hk
  let i := (rows.orderIsoOfFin rfl) ((drawReceipt K rows hm t).sample j)
  exact ⟨i.val, i.property, rfl⟩

theorem drawBill_le (hm : 0 < rows.card) (a b : ℕ) (t : Tape rows.card sampleSize) :
    drawBill K rows hm a b t ≤ bitBudget rows.card sampleSize +
      roundCap rows.card sampleSize * a + rows.card^sampleSize * b :=
  bill_le hm _ a b t

theorem chance_draw_fallback (hm : 0 < rows.card) (hd : d ≤ 128) :
    chance (fun t => (drawReceipt K rows hm t).fallback = true) ≤
      1 / (rows.card:ℝ)^(sampleSize+1) :=
  chance_fallback hm le_rfl _ (test_reject_lt_half K rows hm hd).le

/-- The actual pair test, without an assumption on its success rate. -/
theorem expected_drawBill_linear (hm : 0 < rows.card) (hd : d ≤ 128) (a b : ℕ) :
    (𝔼 t, (drawBill K rows hm (rows.card*a) (rows.card*b) t : ℝ)) ≤
      ((bitBudget rows.card sampleSize +
        roundCap rows.card sampleSize * (rows.card*a) + b : ℕ) : ℝ) :=
  expected_bill_linear hm le_rfl _ (test_reject_lt_half K rows hm hd).le a b

end KVReads.Halfspace.Sampling
