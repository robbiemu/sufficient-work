module

public import KVReads.Halfspace.Reader.Encoding
public import KVReads.Halfspace.Reader.Bill

/-!
# One paid head

The input rows in the types below specify the result. The query consumes
only the published directory and the current query vector. `CheckedHead`
joins the operation and operand witnesses to the very receipt to which
the FP32 theorem applies.
-/

@[expose] public section

namespace KVReads.Halfspace

open Moments.Parity (FiniteBF16)
open SharedMarks.ChargedWords (values)

variable {n d b : ℕ} {K V : Fin n → Fin d → ℤ}

structure CheckedHead (f : Forest K V 0 n) (Q : Fin d → ℤ)
    (b : ℕ) (r : Receipt d) : Prop where
  issued : Issued (fun i => dot Q (K i)) V b (Forest.forestConstant * (n:ℝ)^alpha) r
  rounded : Rounded (fun i => dot Q (K i)) V r
  billed : Billed f Q b r
  records : ∀ z ∈ r.bins.occupied,
    z.bin < binCount (precision n) ∧ 0 < z.rows ∧ z.rows ≤ n ∧ z.coeff ≤ 2^precision n
  cells : ∀ j, j < binCount (precision n) →
    let p := precision n
    let x := Scan.scan (f.read Q) r.search.peak n p j
    let a := f.read Q (threshold r.search.peak (j+1))
    let c := (binRun j p).1
    Scan.Cell (queryBits n b) x.total x.seen a.count c ∧
      ∀ k, Scan.Cell (queryBits n b) (lookup x.numerator k) (lookup x.sums k) (a.sum k) c

theorem checked_head {f : Forest K V 0 n} (ok : f.Published) (Q : Fin d → ℤ)
    (hn : 0 < n) (hd : d ≤ 128) (hr : InRange (fun i => dot Q (K i)) b)
    (hk : keyWidth K ≤ b) (hq : width Q ≤ b)
    (hv : ∀ i j, (V i j).natAbs ≤ 255 * 2^253) :
    CheckedHead f Q b (forestHead f Q b) := by
  have ha : Answers (fun i => dot Q (K i)) V (f.read Q) := ⟨f.read_count Q, f.read_sum Q⟩
  have hm := findPeak_exact ha hn hr
  have h := forest_issued f Q hn hr hv
  exact ⟨h, issue_rounded hv h.exact h.output.positive, forest_bill ok Q hn hd hr hk hq hv,
    Scan.occupied_fields ha hm _ _, fun j _ => Scan.cells ha hm hv j b⟩

/-- The real softmax reference uses the original lattice inputs. -/
theorem checked_query (db : Directory K V) (ok : db.forest.Published) (Q : Fin d → ℤ)
    (hn : 0 < n) (hd : d ≤ 128) (hv : ∀ i j, (V i j).natAbs ≤ 255 * 2^253) :
    CheckedHead db.forest Q (7 + db.bits + width Q) (query db Q) ∧
      Output (latticeWeights K Q) (unitValues V) (query db Q) := by
  have hr : InRange (fun i => dot Q (K i)) (7 + db.bits + width Q) := by
    rw [db.published]
    exact input_range hd (keyWidth_covers K) (width_covers Q)
  have h := checked_head ok Q hn hd hr (by rw [db.published]; omega) (by omega) hv
  rw [← original_eq_lattice]
  exact ⟨h, h.issued.output⟩

variable {keys vals : Fin n → Fin 128 → FiniteBF16}

theorem checked_native {f : Forest (rows keys) (rows vals) 0 n} (ok : f.Published)
    (q : Fin 128 → FiniteBF16) (hn : 0 < n) :
    CheckedHead f (toUnits q) 529 (nativeHead f q) ∧
      Output (nativeWeights keys q) (values vals) (nativeHead f q) := by
  have h := checked_head ok (toUnits q) hn le_rfl (native_range keys q)
    ((native_keyWidth keys).trans (by decide)) ((native_queryWidth q).trans (by decide))
    (fun i j => native_units_bound (vals i j))
  rw [← original_eq_native, ← unitValues_units vals]
  exact ⟨h, h.issued.output⟩

end KVReads.Halfspace
