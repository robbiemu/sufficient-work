module

public import KVReads.Halfspace.Reader.Bins
public import KVReads.Halfspace.Coefficient.Run

/-!
# Streaming the paid cumulative replies

Only occupied bins need a coefficient. Once all rows have been counted there
are no further index calls. Both optimizations are part of the checked run.
-/

@[expose] public section

namespace KVReads.Halfspace

variable {n d : ℕ}

/-- A compact trace of the nonempty bins. -/
structure Occupied where
  bin : ℕ
  rows : ℕ
  coeff : ℕ
  deriving Repr, DecidableEq

structure Scan (d : ℕ) where
  seen : ℕ
  sums : Vector ℤ d
  total : ℤ
  numerator : Vector ℤ d
  occupied : List Occupied
  coefficientWork : ℕ
  tally : Tally

namespace Scan

def start : Scan d := ⟨0, Vector.replicate d 0, 0, Vector.replicate d 0, [], 0, .empty⟩

/-- Materialize the new signed sums once. A repeated count buys the probe
and leaves both weighted aggregates untouched. -/
def take (x : Scan d) (t : ℤ) (r : Reply d) (j p : ℕ) : Scan d :=
  let tally := x.tally.combine (.one t r)
  if x.seen = r.count then { x with tally }
  else
    let charge := binRun j p
    let c := charge.1
    let sums := Vector.ofFn r.sum
    let num := Vector.ofFn fun k =>
      lookup x.numerator k + (c:ℤ) * (lookup sums k - lookup x.sums k)
    ⟨r.count, sums, x.total + (c:ℤ) * ((r.count:ℤ) - x.seen), num,
      ⟨j, r.count - x.seen, c⟩ :: x.occupied, x.coefficientWork + charge.2, tally⟩

def scan (ask : ℤ → Reply d) (a : ℤ) (n p : ℕ) : ℕ → Scan d
  | 0 => start
  | j+1 =>
    let x := scan ask a n p j
    if x.seen = n then x else x.take (threshold a (j+1)) (ask (threshold a (j+1))) j p

open Bin

/-- Four coupled equalities. Counts and signed coordinates use the same
bin membership and coefficient, even when there are ties. -/
structure Agrees (b : Fin n → ℕ) (V : Fin n → Fin d → ℤ) (j p : ℕ) (x : Scan d) : Prop where
  count : x.seen = Bin.seen b j
  sums : ∀ k, lookup x.sums k = subtotal b j (fun i => V i k)
  total : x.total = weighted b j p (fun _ => 1)
  numerator : ∀ k, lookup x.numerator k = weighted b j p (fun i => V i k)

variable {b : Fin n → ℕ} {V : Fin n → Fin d → ℤ} {j p : ℕ} {x : Scan d}

theorem start_agrees (b : Fin n → ℕ) (V : Fin n → Fin d → ℤ) (p : ℕ) :
    Agrees b V 0 p start := by
  constructor <;> simp [start, Bin.seen, lookup, subtotal, weighted]

theorem Agrees.stable (h : Agrees b V j p x) (he : x.seen = Bin.seen b (j+1)) :
    Agrees b V (j+1) p x := by
  have heq := h.count.symm.trans he
  refine ⟨he, fun k => ?_, ?_, fun k => ?_⟩
  · rw [subtotal_same b heq, h.sums]
  · rw [weighted_same b heq, h.total]
  · rw [weighted_same b heq, h.numerator]

theorem Agrees.done (h : Agrees b V j p x) (hf : x.seen = n) : Agrees b V (j+1) p x :=
  h.stable (le_antisymm (h.count.trans_le (seen_mono b j)) ((seen_le b _).trans_eq hf.symm))

theorem Agrees.take (h : Agrees b V j p x) (t : ℤ) (r : Reply d)
    (hc : r.count = Bin.seen b (j+1))
    (hs : ∀ k, r.sum k = subtotal b (j+1) (fun i => V i k)) :
    Agrees b V (j+1) p (x.take t r j p) := by
  unfold Scan.take
  split
  · rename_i he
    have ht := h.stable (he.trans hc)
    exact ⟨ht.count, ht.sums, ht.total, ht.numerator⟩
  · refine ⟨hc, fun k => ?_, ?_, fun k => ?_⟩
    · exact (lookup_ofFn ..).trans (hs k)
    · simp only [binRun_result, weighted_step, subtotal_one, h.count, hc, h.total]
    · simp only [binRun_result, lookup_ofFn, weighted_step, h.numerator, hs, h.sums]

variable {s : Fin n → ℤ} {a : ℤ} {ask : ℤ → Reply d}

theorem scan_agrees (ha : Answers s V ask) (hm : IsPeak s a) (p j : ℕ) :
    Agrees (slot s a) V j p (scan ask a n p j) := by
  induction j with
  | zero => exact start_agrees _ _ _
  | succ j ih =>
    rw [scan]
    split
    · exact ih.done ‹_›
    · exact ih.take _ _ (count_eq ha hm _) (sum_eq ha hm _)

theorem take_tally (x : Scan d) (t : ℤ) (r : Reply d) (j p : ℕ) :
    (x.take t r j p).tally = x.tally.combine (.one t r) := by
  unfold take
  split <;> rfl

theorem scan_cost {v : ℝ} (hp : Paid v ask) (a : ℤ) (n p j : ℕ) :
    let x := scan ask a n p j
    x.tally.calls ≤ j ∧ Tally.Within v x.tally ∧ x.occupied.length ≤ x.tally.calls := by
  induction j with
  | zero => exact ⟨le_rfl, Tally.empty_within _, le_rfl⟩
  | succ j ih =>
    rw [scan]
    dsimp only
    split
    · exact ⟨Nat.le_succ_of_le ih.1, ih.2⟩
    · rw [take_tally]
      refine ⟨Nat.succ_le_succ ih.1, ih.2.1.combine (hp _), ?_⟩
      unfold take
      split
      · exact Nat.le_succ_of_le ih.2.2
      · exact Nat.succ_le_succ ih.2.2

/-- Only bins that changed the paid count reach the coefficient routine. -/
theorem coefficient_work (ask : ℤ → Reply d) (a : ℤ) (n p j : ℕ) (hj : j ≤ binCount p) :
    let r := scan ask a n p j
    r.coefficientWork ≤ r.occupied.length * Coefficient.arithmeticCap (Coefficient.frame p) := by
  induction j with
  | zero => exact Nat.zero_le _
  | succ j ih =>
    have h := ih (Nat.le_of_succ_le hj)
    rw [scan]
    split
    · exact h
    · unfold take
      split
      · exact h
      · simp only [List.length_cons, Nat.succ_mul]
        exact Nat.add_le_add h (binRun_work hj)

end Scan
end KVReads.Halfspace
