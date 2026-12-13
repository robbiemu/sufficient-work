module

public import KVReads.Li.Cost.Oracle.Ledger

/-!
# Buying the local comparisons

The tests in the sampler have one polynomial allowance per proposed row
and test. Instantiate it with the live box program, including its lookup
of the original row and its two comparisons with the same prefix.
The resulting debit replaces that allowance inside each reached attempt.
-/

@[expose] public section

namespace KVReads.Li.Cost

open Halfspace (precision)

variable {B m H : ℕ}

/-- The operation and transfer bounds hold for every possible row, test and
bit string. The bill sums over the list actually delivered, and uses only
the sampler's receipt on the same streams. -/
structure OraclePaid (K : Keys B m) (Q : Queries H) (v : Summary B H)
    (b : ℕ) (f : Policy H) : Prop where
  layout : ∀ r, Oracle.Layout B m H b (Oracle.allowance B m H b f.bits r)
  test : ∀ r j i h,
    Oracle.Test K Q v (freeze m v f) b (tariffBits B m H b f.bits) r j i h
  delivered : ∀ j x r,
    let g := freeze m v f
    let c := Grid.cap v g (precision (B*m)) j
    let t := tariffBits B m H b f.bits
    Oracle.tested (scores K Q) v g t j x r ≤
      Marks.delivered c x r * H * Marks.width m H t r ^ degree
  pass : ∀ j x r,
    let g := freeze m v f
    let c := Grid.cap v g (precision (B*m)) j
    let t := tariffBits B m H b f.bits
    Oracle.meteredWork (scores K Q) v g t j x r ≤ Marks.reachedWork c H t degree x r
  receipt : ∀ j x,
    let g := freeze m v f
    let c := Grid.cap v g (precision (B*m)) j
    let t := tariffBits B m H b f.bits
    let box := Grid.boxes (scores K Q) v g j
    Marks.Covered c t degree box x →
      ∀ fuel out, Marks.run c t degree box x fuel = some out →
        Marks.tally c box x (fun r _ => Oracle.meteredWork (scores K Q) v g t j x r) 0 fuel ≤ out.fee

theorem oracle_paid [NeZero B] [NeZero m] [NeZero H]
    {K : Keys B m} {Q : Queries H} {v : Summary B H} {b : ℕ} {f : Policy H}
    (hk : ∀ a, Index.Fits b (K a)) (hq : ∀ h, Index.Fits b (Q h))
    (hv : Sound (scores K Q) v) (hf : f.Valid) :
    OraclePaid K Q v b f := by
  have call := Oracle.test hk hq hv hf
  exact ⟨Oracle.layout B m H b f.bits, call,
    fun j x r => Oracle.tested_le (call r j) x,
    fun j x r => Oracle.metered_le (call r j) x,
    fun j x => Oracle.receipt (fun r => call r j) x⟩

end KVReads.Li.Cost
