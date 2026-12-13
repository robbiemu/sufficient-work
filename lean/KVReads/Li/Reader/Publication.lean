module

public import KVReads.Li.Grid
public import KVReads.Li.Index

/-! # The directory of chronological blocks

Build each block from its own chronological history. A query takes
a stored array, never a builder or construction tape. Slots are indexed
by block number, with offsets local to a block. -/

@[expose] public section

namespace KVReads.Li

open Finset
open Halfspace (lookup lookup_ofFn)

abbrev Writer (B m : ℕ) := Fin B → Halfspace.Tree.Tapes m

structure Slot (b m : ℕ) where
  keys : Fin m → Coordinates
  index : Index.Block b keys

abbrev Cache (b B m : ℕ) := Vector (Slot b m) B

variable {b B m H : ℕ}

def slot (db : Cache b B m) (j : Fin B) := db[j.val]

theorem slot_ofFn (f : Fin B → Slot b m) (j : Fin B) : slot (Vector.ofFn f) j = f j := by
  simp [slot]

def blockKeys (K : Keys B m) (j : Fin B) := fun i => K (j,i)

/-- A published slot views the materialized rational source independently of its builder. -/
def storedSlot {k : Fin m → Coordinates} (x : Index.Block b k) : Slot b m :=
  ⟨Index.indexed x.source,
    (show k = Index.indexed x.source from (funext x.original).symm) ▸ x⟩

theorem storedSlot_eq {k : Fin m → Coordinates} (x : Index.Block b k) :
    storedSlot x = ⟨k, x⟩ := by
  have repack {v : Fin m → Coordinates} (h : k = v) : Slot.mk v (h ▸ x) = ⟨k, x⟩ := by
    cases h
    rfl
  exact repack (show k = Index.indexed x.source from (funext x.original).symm)

/-- Materialize the writer's directory once. -/
def publish (b : ℕ) (K : Keys B m) (x : Writer B m) : Cache b B m :=
  Vector.ofFn fun j => storedSlot (Index.block b (blockKeys K j) (x j))

def source (db : Cache b B m) (a : Address B m) : Coordinates :=
  lookup (lookup (slot db a.1).index.source a.2)

@[simp] theorem original (b : ℕ) (K : Keys B m) (x : Writer B m) :
    source (publish b K x) = K := by
  funext a
  rw [source, (slot (publish b K x) a.1).index.original, publish, slot_ofFn, storedSlot_eq]
  rfl

/-- The chronological writer's expected work is additive. This also
applies if tapes across blocks are correlated with uniform marginals. -/
noncomputable def construction (b : ℕ) (K : Keys B m) :=
  ∑ j, Index.expectedWork b (blockKeys K j)

noncomputable def storage (db : Cache b B m) := ∑ j, (slot db j).index.storage

structure Maintained (b : ℕ) (K : Keys B m) : Prop where
  blocks : ∀ j, Index.Maintained b (blockKeys K j)
  bits : ∀ x, storage (publish b K x) ≤ B * Index.storageLimit m b
  build : construction b K ≤ B * Index.writerLimit m b

/-- For a fixed sequence of appends, from the empty cache to B full blocks. -/
theorem maintained [NeZero m] {K : Keys B m} (hk : ∀ a, Index.Fits b (K a)) :
    Maintained b K := by
  have h (j) := Index.maintained (blockKeys K j) (NeZero.pos m) (fun i => hk (j,i))
  refine ⟨h, fun x => ?_, ?_⟩
  · calc
      _ ≤ ∑ _ : Fin B, Index.storageLimit m b := by
        rw [storage]
        refine sum_le_sum fun j _ => ?_
        rw [publish, slot_ofFn, storedSlot_eq]
        exact (h j).storage (x j)
      _ = _ := by rw [sum_const, card_univ, Fintype.card_fin, smul_eq_mul]
  · calc
      _ ≤ ∑ _ : Fin B, Index.writerLimit m b := sum_le_sum fun j _ => (h j).total
      _ = _ := by rw [sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul]

abbrev Purchases (B m H : ℕ) := Vector (Index.Receipt m H) B

def purchase [NeZero m] (db : Cache b B m) (Q : Queries H) : Purchases B m H :=
  Vector.ofFn fun j => Index.read (slot db j).index Q (NeZero.pos m)

def peaks (r : Purchases B m H) (j : Fin B) := (lookup r j).peak

noncomputable def indexWork (db : Cache b B m) (Q : Queries H) (r : Purchases B m H) :=
  ∑ j, Index.work (slot db j).index Q (lookup r j)

noncomputable def indexLines (db : Cache b B m) (Q : Queries H) (r : Purchases B m H) :=
  ∑ j, Index.lines (slot db j).index Q (lookup r j)

structure Purchased (db : Cache b B m) (Q : Queries H) (r : Purchases B m H) : Prop where
  certified : ∀ j, Index.Certified (slot db j).index Q (lookup r j)
  correct : Maxima (scores (source db) Q) (peaks r)
  transfers : 1024 * indexLines db Q r ≤ indexWork db Q r
  bill : (indexWork db Q r:ℝ) ≤ B * Index.queryLimit H m b

/-- Buy a maximum at every block on the live query, including the
aligned reads and the exact rational score of the recovered row. -/
theorem purchased [NeZero m] {db : Cache b B m} {Q : Queries H}
    (hk : ∀ a, Index.Fits b (source db a)) (hq : ∀ h, Index.Fits b (Q h)) :
    Purchased db Q (purchase db Q) := by
  have h (j : Fin B) : Index.Certified (slot db j).index Q (lookup (purchase db Q) j) := by
    rw [purchase, lookup_ofFn]
    refine Index.checked_read _ _ _ (fun i => ?_) hq
    simpa only [source, (slot db j).index.original] using hk (j,i)
  refine ⟨h, ⟨?_, ?_⟩, ?_, ?_⟩
  · intro j t i
    simpa only [scores, source, (slot db j).index.original, peaks] using (h j).upper t i
  · intro j t
    refine ⟨(lookup (purchase db Q) j).row t, ?_⟩
    simpa only [scores, source, (slot db j).index.original, peaks] using (h j).attained t
  · rw [indexLines, mul_sum]
    exact sum_le_sum fun j _ => (h j).transfers
  · simpa [indexWork] using (sum_le_sum (s := univ) fun j _ => (h j).bill)

end KVReads.Li
