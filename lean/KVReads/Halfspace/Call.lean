module

public import KVReads.Halfspace.Reader.Checked

/-!
# Simultaneous heads on one published index

Both entry points materialize all heads once. Queries may differ across
heads and may depend on any earlier public result. No random tape enters
the query. A single bound pays even for accesses shared by different heads
as if each were a fresh transfer.
-/

@[expose] public section

namespace KVReads.Halfspace

open Moments.Parity (FiniteBF16)
open SharedMarks.ChargedWords (values)

variable {n d H B : ℕ} {K V : Fin n → Fin d → ℤ}

/-- The current prefix width and the largest query magnitude bit length.
This is a parameter of the bound, never an extra source scan in the call. -/
def bitLength (K : Fin n → Fin d → ℤ) (Q : Fin H → Fin d → ℤ) :=
  max 1 (max (keyWidth K) (Finset.univ.sup fun h => width (Q h)))

/-- Per-head search lengths. Only the cached field and this head's words
are consulted by the reader. -/
def searchBits (db : Directory K V) (Q : Fin H → Fin d → ℤ) (h : Fin H) :=
  7 + db.bits + width (Q h)

def attention (db : Directory K V) (Q : Fin H → Fin d → ℤ) : Vector (Receipt d) H :=
  Vector.ofFn fun h => query db (Q h)

variable {keys vals : Fin n → Fin 128 → FiniteBF16}

def nativeAttention (db : Directory (rows keys) (rows vals))
    (Q : Fin H → Fin 128 → FiniteBF16) : Vector (Receipt 128) H :=
  Vector.ofFn fun h => nativeHead db.forest (Q h)

noncomputable section

/-- Exact sum of the head bills. This is a mathematical charge, so none
of the accounting functions cause additional query-time traversals. -/
def callWork (f : Forest K V 0 n) (Q : Fin H → Fin d → ℤ) (b : Fin H → ℕ)
    (r : Vector (Receipt d) H) : ℕ :=
  ∑ h, (lookup r h).work n (b h) (f.charge (Q h))

def callConstant (H : ℕ) : ℝ := H * headConstant * 572^6

def callLimit (H n B : ℕ) : ℝ :=
  callConstant H * (n:ℝ)^alpha * ((B+n.size+1 : ℕ):ℝ)^6

theorem callConstant_nonneg (H : ℕ) : 0 ≤ callConstant H := by
  have := headConstant_nonneg
  unfold callConstant
  positivity

theorem callLimit_mono {B' : ℕ} (h : B ≤ B') (H n : ℕ) :
    callLimit H n B ≤ callLimit H n B' := by
  have := callConstant_nonneg H
  unfold callLimit
  gcongr

private theorem head_uniform {b : ℕ} (hb : b ≤ 7 + 2*B) (n : ℕ) :
    headLimit n b ≤ headConstant * (n:ℝ)^alpha * (572 * ((B+n.size+1 : ℕ):ℝ))^6 := by
  have h : queryBits n b+1 ≤ 572 * (B+n.size+1) := by
    unfold queryBits precision
    omega
  unfold headLimit
  have := headConstant_nonneg
  refine mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (by positivity) ?_ 6) (by positivity)
  exact_mod_cast h

theorem call_bound {f : Forest K V 0 n} {Q : Fin H → Fin d → ℤ} {b : Fin H → ℕ}
    {r : Vector (Receipt d) H} (hb : ∀ h, b h ≤ 7 + 2*B)
    (paid : ∀ h, Billed f (Q h) (b h) (lookup r h)) :
    (callWork f Q b r : ℝ) ≤ callLimit H n B := by
  rw [callWork, Nat.cast_sum]
  calc
    _ ≤ ∑ _ : Fin H, headConstant * (n:ℝ)^alpha * (572 * ((B+n.size+1 : ℕ):ℝ))^6 :=
      Finset.sum_le_sum fun h _ => (paid h).total.trans (head_uniform (hb h) n)
    _ = _ := by
      rw [Finset.sum_const, Finset.card_fin, nsmul_eq_mul]
      unfold callLimit callConstant
      ring

/-- All conclusions refer to a single materialized vector of head receipts. -/
structure Certified (f : Forest K V 0 n) (Q : Fin H → Fin d → ℤ) (b : Fin H → ℕ)
    (w : Fin H → Fin n → ℝ) (v : Fin n → EuclideanSpace ℝ (Fin d))
    (B : ℕ) (r : Vector (Receipt d) H) : Prop where
  head : ∀ h, CheckedHead f (Q h) (b h) (lookup r h)
  output : ∀ h, Output (w h) v (lookup r h)
  bill : (callWork f Q b r : ℝ) ≤ callLimit H n B

theorem certified_attention (db : Directory K V) (ok : db.forest.Published)
    (hn : 0 < n) (hd : d ≤ 128) (hv : ∀ i j, (V i j).natAbs ≤ 255 * 2^253)
    (Q : Fin H → Fin d → ℤ) :
    Certified db.forest Q (searchBits db Q) (fun h => latticeWeights K (Q h)) (unitValues V)
      (bitLength K Q) (attention db Q) := by
  have hb (h : Fin H) : searchBits db Q h ≤ 7 + 2*bitLength K Q := by
    have hu : width (Q h) ≤ Finset.univ.sup fun t => width (Q t) :=
      Finset.le_sup (f := fun t => width (Q t)) (Finset.mem_univ h)
    rw [searchBits, db.published, bitLength]
    omega
  have hc (h : Fin H) : CheckedHead db.forest (Q h) (searchBits db Q h)
      (lookup (attention db Q) h) := by
    rw [attention, lookup_ofFn]
    exact (checked_query db ok (Q h) hn hd hv).1
  refine ⟨hc, fun h => ?_, call_bound hb (fun h => (hc h).billed)⟩
  rw [attention, lookup_ofFn]
  exact (checked_query db ok (Q h) hn hd hv).2

theorem certified_native (db : Directory (rows keys) (rows vals)) (ok : db.forest.Published)
    (hn : 0 < n) (Q : Fin H → Fin 128 → FiniteBF16) :
    Certified db.forest (fun h => toUnits (Q h)) (fun _ => 529)
      (fun h => nativeWeights keys (Q h)) (values vals) 261 (nativeAttention db Q) := by
  have hc (h : Fin H) : CheckedHead db.forest (toUnits (Q h)) 529
      (lookup (nativeAttention db Q) h) := by
    rw [nativeAttention, lookup_ofFn]
    exact (checked_native ok (Q h) hn).1
  refine ⟨hc, fun h => ?_, call_bound (fun _ => by decide) (fun h => (hc h).billed)⟩
  rw [nativeAttention, lookup_ofFn]
  exact (checked_native ok (Q h) hn).2

end
end KVReads.Halfspace
