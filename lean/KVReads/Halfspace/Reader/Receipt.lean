module

public import KVReads.Halfspace.Reader.Search
public import KVReads.Halfspace.Reader.Scan
public import KVReads.Halfspace.Accuracy

/-!
# The head receipt

Store each word and its comparison trace together. The only inputs to
`issue` are the directory parameters and the paid range reader. In
particular, the original score array is absent.
-/

@[expose] public section

namespace KVReads.Halfspace

open SharedMarks.ChargedWords (Word)

variable {n d b : ℕ}

structure Receipt (d : ℕ) where
  search : Search
  bins : Scan d
  rounded : Vector (Word × ℕ) d

namespace Receipt

def tally (r : Receipt d) : Tally := r.search.tally.combine r.bins.tally

def total (r : Receipt d) := r.bins.total.toNat

def numerator (r : Receipt d) := lookup r.bins.numerator

def words (r : Receipt d) (j : Fin d) : Word := (lookup r.rounded j).1

def roundWork (r : Receipt d) : ℕ :=
  ∑ j, ((lookup r.rounded j).2 + SharedMarks.ChargedExp.schoolbook r.total (2^133) + 32)

end Receipt

/-- Single call from binary search through conversion, with no supplied maximum. -/
def issue (ask : ℤ → Reply d) (n b : ℕ) : Receipt d :=
  let search := findPeak ask b
  let p := precision n
  let bins := Scan.scan ask search.peak n p (binCount p)
  let rounded := Vector.ofFn (roundSums bins.total.toNat (lookup bins.numerator))
  ⟨search, bins, rounded⟩

def probes (n b : ℕ) := b+1 + binCount (precision n)

variable {s : Fin n → ℤ} {V : Fin n → Fin d → ℤ} {ask : ℤ → Reply d} {v : ℝ}

theorem issue_words (ask : ℤ → Reply d) (n b : ℕ) :
    let r := issue ask n b
    r.words = emitSums r.total r.numerator := by
  funext j
  simp only [issue, Receipt.words, Receipt.total, Receipt.numerator, lookup_ofFn, emitSums]

theorem issue_roundWork (ask : ℤ → Reply d) (n b : ℕ) :
    let r := issue ask n b
    r.roundWork = emitSumsWork r.total r.numerator := by
  simp only [issue, Receipt.roundWork, Receipt.total, Receipt.numerator, lookup_ofFn, emitSumsWork]

structure ProbesPaid (n b : ℕ) (v : ℝ) (r : Receipt d) : Prop where
  search : r.search.tally.calls = b+1
  bins : r.bins.tally.calls ≤ binCount (precision n)
  occupied : r.bins.occupied.length ≤ r.bins.tally.calls
  calls : r.tally.calls ≤ probes n b
  work : Tally.Within v r.tally

theorem issue_paid (hp : Paid v ask) (n b : ℕ) :
    ProbesPaid n b v (issue ask n b) := by
  obtain ⟨hc, hw⟩ := findPeak_cost hp b
  obtain ⟨hb, hw', ho⟩ := Scan.scan_cost hp (findPeak ask b).peak n
    (precision n) (binCount (precision n))
  constructor <;> simp only [issue, Receipt.tally]
  · exact hc
  · exact hb
  · exact ho
  · exact Nat.add_le_add hc.le hb
  · exact hw.combine hw'

/-- Row specifications of the computed totals, after the purchased maximum shift. -/
def rowCoeff (s : Fin n → ℤ) (a : ℤ) (i : Fin n) :=
  coefficient (deficit a (s i)) (precision n)

structure ExactTotals (s : Fin n → ℤ) (V : Fin n → Fin d → ℤ) (r : Receipt d) : Prop where
  peak : IsPeak s r.search.peak
  total : r.total = ∑ i, rowCoeff s r.search.peak i
  numerator : r.numerator = fun j => ∑ i, (rowCoeff s r.search.peak i:ℤ) * V i j

theorem issue_exact (ha : Answers s V ask) (hn : 0 < n) (hr : InRange s b) :
    ExactTotals s V (issue ask n b) := by
  have hm := findPeak_exact ha hn hr
  have hx := Scan.scan_agrees ha hm (precision n) (binCount (precision n))
  refine ⟨hm, ?_, ?_⟩
  · simp only [issue, Receipt.total, hx.total, Bin.weighted_final, mul_one, rowCoeff,
      ← Nat.cast_sum, Int.toNat_natCast]
  · funext j
    exact (hx.numerator j).trans (Bin.weighted_final _ _ _ _)

theorem rowCoeff_le (s : Fin n → ℤ) (a : ℤ) (i : Fin n) :
    rowCoeff s a i ≤ 2^precision n := coefficient_le _ _

theorem issue_roundWork_le (ha : Answers s V ask) (hn : 0 < n) (hr : InRange s b)
    (hv : ∀ i j, (V i j).natAbs ≤ 255 * 2^253) :
    (issue ask n b).roundWork ≤ d * (404 * (n.size + precision n + 564)^2) := by
  have hx := issue_exact ha hn hr
  rw [issue_roundWork, hx.total, hx.numerator]
  exact emitSumsWork_le hv (rowCoeff_le _ _)

end KVReads.Halfspace
