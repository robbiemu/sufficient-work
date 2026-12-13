module

public import KVReads.Li.Cost.Oracle.Call
public import KVReads.Li.Marks

/-!
# Putting the evaluated fees in the sampler's receipt

Only the rows delivered by the gap program enter the sum. Even if a local
test fails, reserve all tests on that entire list. We substitute this sum
for the per-test allowance while leaving the gap, prefix, physical-row
and list terms of `Marks.reachedWork` intact.
-/

@[expose] public section

namespace KVReads.Li.Cost.Oracle

open Halfspace (precision)

variable {B m H b t r : ℕ} {K : Keys B m} {Q : Queries H} {s : Scores B m H}
  {v : Summary B H} {g : Grid H} {j : Fin B}

def rows (c : ℚ) (x : Marks.Bits m) (r : ℕ) : List (Fin m) :=
  match Marks.gaps c (Marks.precision m r) x with
  | none => []
  | some (ids,_) => ids

theorem rows_length (c : ℚ) (x : Marks.Bits m) (r : ℕ) :
    (rows c x r).length = Marks.delivered c x r := by
  unfold rows Marks.delivered
  cases Marks.gaps c (Marks.precision m r) x <;> rfl

/-- A mathematical charge on the executed data, with no extra bit reads. -/
def tested (s : Scores B m H) (v : Summary B H) (g : Grid H) (t : ℕ)
    (j : Fin B) (x : Marks.Bits m) (r : ℕ) : ℕ :=
  let c := Grid.cap v g (precision (B*m)) j
  ((rows c x r).map fun i => ∑ h, fee s v g t r j i h).sum

/-- Count the exact test order of `Marks.row`, including the checks
materialized before a local failure is noticed. -/
theorem tested_list (s : Scores B m H) (v : Summary B H) (g : Grid H) (t : ℕ)
    (j : Fin B) (x : Marks.Bits m) (r : ℕ) :
    let c := Grid.cap v g (precision (B*m)) j
    tested s v g t j x r =
      ((rows c x r).map fun i => ((List.finRange H).map (fee s v g t r j i)).sum).sum := by
  simp only [tested, ← List.sum_toFinset _ (List.nodup_finRange H), List.toFinset_finRange]

theorem tested_le (ok : ∀ i h, Test K Q v g b t r j i h) (x : Marks.Bits m) :
    let c := Grid.cap v g (precision (B*m)) j
    tested (scores K Q) v g t j x r ≤ Marks.delivered c x r * H * Marks.width m H t r ^ degree := by
  let c := Grid.cap v g (precision (B*m)) j
  let a := Marks.width m H t r ^ degree
  calc
    _ ≤ ((rows c x r).map fun _ => ∑ _ : Fin H, a).sum :=
      List.sum_le_sum fun i _ => Finset.sum_le_sum fun h _ => (ok i h).bill
    _ = _ := by simp [List.map_const', rows_length, Nat.mul_assoc, c, a]

def meteredWork (s : Scores B m H) (v : Summary B H) (g : Grid H) (t : ℕ)
    (j : Fin B) (x : Marks.Bits m) (r : ℕ) :=
  let c := Grid.cap v g (precision (B*m)) j
  let a := Marks.width m H t r ^ degree
  let u := (Marks.slots c x r).length
  let n := Marks.delivered c x r
  ((Marks.slots c x r).map (Marks.slotWork c x r)).sum + (u+n) * (4*(Marks.precision m r+1)^3) +
    (n*a + tested s v g t j x r) + 32 * (H+1) * (1+u+n+n*n) * a

theorem metered_le (ok : ∀ i h, Test K Q v g b t r j i h) (x : Marks.Bits m) :
    let c := Grid.cap v g (precision (B*m)) j
    meteredWork (scores K Q) v g t j x r ≤ Marks.reachedWork c H t degree x r := by
  refine Nat.add_le_add (Nat.add_le_add le_rfl ?_) le_rfl
  exact (Nat.add_le_add le_rfl (tested_le ok x)).trans_eq (by ring)

/-- Every terminating observation pays for all the earlier retries.
`Covered` is the sampler's certificate on the same addressed streams. -/
theorem receipt (ok : ∀ r i h, Test K Q v g b t r j i h) (x : Marks.Bits m) :
    let c := Grid.cap v g (precision (B*m)) j
    let box := Grid.boxes (scores K Q) v g j
    Marks.Covered c t degree box x →
      ∀ fuel out, Marks.run c t degree box x fuel = some out →
        Marks.tally c box x (fun r _ => meteredWork (scores K Q) v g t j x r) 0 fuel ≤ out.fee := by
  intro c box covered fuel out issued
  apply le_trans _ (covered.receipt fuel out issued).2
  exact Marks.tally_mono _ _ _ (fun r => metered_le (ok r) x) _ _

end KVReads.Li.Cost.Oracle
