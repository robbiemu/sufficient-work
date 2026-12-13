module

public import KVReads.Li.Index.Tag
public import KVReads.Halfspace.Maintenance
public import KVReads.Halfspace.Transfers

/-!
# A published block and one batch of original scores

The integer directory uses zero payloads. A query buys all of its head
receipts, including the bins and conversion, even though only the peak
field is needed. The low digit of that peak determines one source fetch.
Neither the writer's tapes nor the integer backing array is a reader input.
-/

@[expose] public section

namespace KVReads.Li.Index

open Halfspace (lookup lookup_ofFn lookup_ofFn_eq)

variable {m H b : ℕ} {K : Fin m → Fin 128 → ℚ} {Q : Fin H → Fin 128 → ℚ}

/-- Pass a materialized array to the integer reader. In particular, a
coordinate lookup must not trigger a fresh pass over all source rows. -/
@[noinline] def indexed {α : Type} (a : Vector (Vector α 128) m) (i : Fin m) : Fin 128 → α :=
  lookup (lookup a i)

theorem indexed_ofFn {α : Type} (x : Fin m → Fin 128 → α) :
    indexed (Vector.ofFn fun i => Vector.ofFn (x i)) = x := by
  funext i
  rw [indexed, lookup_ofFn, lookup_ofFn_eq]

/-- The transformation of each appended row uses its own local ID. -/
@[noinline] def keyArray (b : ℕ) (K : Fin m → Fin 128 → ℚ) : Vector (Vector ℤ 128) m :=
  Vector.ofFn fun i => Vector.ofFn (key b i (K i))

@[noinline] def queryArray (b m : ℕ) (Q : Fin H → Fin 128 → ℚ) : Vector (Vector ℤ 128) H :=
  Vector.ofFn fun h => Vector.ofFn (query b m (Q h))

/-- Extensional specifications of the arrays used in the integer theorems. -/
def keys (b : ℕ) (K : Fin m → Fin 128 → ℚ) : Fin m → Fin 128 → ℤ :=
  indexed (keyArray b K)

def queries (b m : ℕ) (Q : Fin H → Fin 128 → ℚ) : Fin H → Fin 128 → ℤ :=
  indexed (queryArray b m Q)

def zeros (m : ℕ) : Fin m → Fin 128 → ℤ := fun _ _ => 0

theorem zeros_bound (m : ℕ) (i : Fin m) (j : Fin 128) :
    (zeros m i j).natAbs ≤ 255 * 2^253 := Nat.zero_le _

theorem keys_eq (b : ℕ) (K : Fin m → Fin 128 → ℚ) (i : Fin m) :
    keys b K i = key b i (K i) := by
  simp only [keys, indexed, keyArray, lookup_ofFn_eq]

theorem queries_eq (b m : ℕ) (Q : Fin H → Fin 128 → ℚ) (h : Fin H) :
    queries b m Q h = query b m (Q h) := by
  simp only [queries, indexed, queryArray, lookup_ofFn_eq]

theorem keys_width (hk : ∀ i, Fits b (K i)) :
    Halfspace.keyWidth (keys b K) ≤ packedWidth b m := by
  refine Finset.sup_le fun i _ => Finset.sup_le fun j _ => Nat.size_le.mpr ?_
  rw [keys_eq]
  exact key_lt (hk i) i j

theorem queries_width (hq : ∀ h, Fits b (Q h)) (m : ℕ) (h : Fin H) :
    Halfspace.width (queries b m Q h) ≤ packedWidth b m := by
  refine Finset.sup_le fun j _ => Nat.size_le.mpr ?_
  rw [queries_eq]
  exact query_lt (hq h) m j

theorem batch_width (hk : ∀ i, Fits b (K i)) (hq : ∀ h, Fits b (Q h)) :
    Halfspace.bitLength (keys b K) (queries b m Q) ≤ packedWidth b m :=
  max_le (by unfold packedWidth; omega)
    (max_le (keys_width hk) (Finset.sup_le fun h _ => queries_width hq m h))

/-- The proof fields and the source parameter in the type are erased. -/
structure Block (b : ℕ) (K : Fin m → Fin 128 → ℚ) where
  source : Vector (Vector ℚ 128) m
  directory : Halfspace.Directory (keys b K) (zeros m)
  original : ∀ i, lookup (lookup source i) = K i
  published : directory.forest.Published

/-- The only construction parameters are the declared width, original
data, and the random bits of the chronological integer writer. -/
def block (b : ℕ) (K : Fin m → Fin 128 → ℚ) (s : Halfspace.Tree.Tapes m) : Block b K :=
  let a := keyArray b K
  ⟨Vector.ofFn fun i => Vector.ofFn (K i),
    (Halfspace.construct (indexed a) (zeros m) le_rfl s).publish,
    fun i => by rw [lookup_ofFn, lookup_ofFn_eq],
    Halfspace.construct_published _ _ le_rfl s⟩

structure Receipt (m H : ℕ) where
  batch : Vector (Halfspace.Receipt 128) H
  answers : Vector (Fin m × ℚ) H

namespace Receipt

def integerPeak (r : Receipt m H) (h : Fin H) := (lookup r.batch h).search.peak

def row (r : Receipt m H) (h : Fin H) := (lookup r.answers h).1

def peak (r : Receipt m H) (h : Fin H) := (lookup r.answers h).2

end Receipt

/-- Stage each original query once, then reuse it both to prepare the
integer query and to score the addressed source from the paid batch. -/
def read (db : Block b K) (Q : Fin H → Fin 128 → ℚ) (hm : 0 < m) : Receipt m H :=
  let input := Vector.ofFn fun h => Vector.ofFn (Q h)
  let a := queryArray b m (indexed input)
  let batch := Halfspace.attention db.directory (indexed a)
  let answers := Vector.ofFn fun h =>
    let i := decode b hm (lookup batch h).search.peak
    (i, dot (indexed input h) (lookup (lookup db.source i)))
  ⟨batch, answers⟩

/-- K's entire certificate for the materialized integer receipts. -/
def Batch (db : Block b K) (Q : Fin H → Fin 128 → ℚ) (r : Receipt m H) : Prop :=
  Halfspace.Certified db.directory.forest (queries b m Q)
    (Halfspace.searchBits db.directory (queries b m Q))
    (fun h => Halfspace.latticeWeights (keys b K) (queries b m Q h))
    (Halfspace.unitValues (zeros m))
    (Halfspace.bitLength (keys b K) (queries b m Q)) r.batch

theorem paid_batch (db : Block b K) (Q : Fin H → Fin 128 → ℚ) (hm : 0 < m) :
    Batch db Q (read db Q hm) := by
  simp only [read, indexed_ofFn]
  exact Halfspace.certified_attention db.directory db.published hm le_rfl (zeros_bound m) _

theorem read_row (db : Block b K) (Q : Fin H → Fin 128 → ℚ) (hm : 0 < m) (h : Fin H) :
    (read db Q hm).row h = decode b hm ((read db Q hm).integerPeak h) := by
  simp only [read, Receipt.row, Receipt.integerPeak, lookup_ofFn]

theorem read_score (db : Block b K) (Q : Fin H → Fin 128 → ℚ) (hm : 0 < m) (h : Fin H) :
    dot (Q h) (K ((read db Q hm).row h)) = (read db Q hm).peak h := by
  simp only [read, indexed_ofFn, Receipt.row, Receipt.peak, lookup_ofFn, db.original]

/-- The recorded integer maximum, its digit, the exact source row and
the rational upper bound all refer to one and the same receipt. -/
structure Recovered (b : ℕ) (K : Fin m → Fin 128 → ℚ) (Q : Fin H → Fin 128 → ℚ)
    (r : Receipt m H) : Prop where
  integer : ∀ h, Halfspace.IsPeak
    (fun i => Halfspace.dot (query b m (Q h)) (key b i (K i))) (r.integerPeak h)
  address : ∀ h, r.integerPeak h % stride b m = (r.row h).val
  code : ∀ h, Halfspace.dot (query b m (Q h)) (key b (r.row h) (K (r.row h))) = r.integerPeak h
  attained : ∀ h, dot (Q h) (K (r.row h)) = r.peak h
  upper : ∀ h i, dot (Q h) (K i) ≤ r.peak h

theorem recovered (db : Block b K) (Q : Fin H → Fin 128 → ℚ) (hm : 0 < m)
    (hk : ∀ i, Fits b (K i)) (hq : ∀ h, Fits b (Q h)) :
    Recovered b K Q (read db Q hm) := by
  let r := read db Q hm
  have hp (h : Fin H) : Halfspace.IsPeak
      (fun i => Halfspace.dot (query b m (Q h)) (key b i (K i))) (r.integerPeak h) := by
    have h₀ := ((paid_batch db Q hm).head h).issued.exact.peak
    simp only [keys_eq, queries_eq] at h₀
    exact h₀
  have hc (h : Fin H) :
      Halfspace.dot (query b m (Q h)) (key b (r.row h) (K (r.row h))) = r.integerPeak h := by
    obtain ⟨i, hi⟩ := (hp h).attained
    have he : r.row h = i := by
      rw [read_row, ← hi, decode_tagged]
    rw [he]
    exact hi
  refine ⟨hp, fun h => ?_, hc, read_score db Q hm, fun h i => ?_⟩
  · rw [← hc, tag_remainder]
  · rw [← read_score]
    by_contra! lt
    have contradiction := tagged_strict (hq h) (hk (r.row h)) (hk i) (r.row h) i lt
    rw [hc] at contradiction
    exact ((hp h).upper i).not_gt contradiction

end KVReads.Li.Index
