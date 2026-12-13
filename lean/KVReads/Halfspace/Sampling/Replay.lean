module

public import KVReads.Halfspace.Sampling.Work
public import KVReads.Halfspace.Geometry.Example
meta import KVReads.Halfspace.Sampling.Work
meta import KVReads.Halfspace.Geometry.Example
import all Lean.Shell

/-!
# Small writer replay

Run `lake env lean --run KVReads/Halfspace/Sampling/Replay.lean`.
The two-slot geometric example uses the Section 5 data and the full
28-group per-slot cap. It exercises the general sampler with s=2.
The theorem about s=2^27 is checked by proof, not exhaustive replay.
-/

public section

namespace KVReads.Halfspace.Sampling.Replay

/-- Exhaust the 16 two-group, two-bit tapes when there are three rows.
The first group accepts three of its four words. -/
def tiny (z : ℕ) : Option (Fin 3) :=
  firstResult (cell 3) (fun i : Fin 2 => BitVec.ofNat _ (z / 4^i.val))

def six : Finset (Fin 6) := Finset.univ

theorem hm : 0 < six.card := by simp [six]

def endpoints : Draw six.card 2 :=
  fun i => ⟨if i.val = 0 then 0 else 5, by simp [six]; split <;> decide⟩

/-- Each slot rejects the first group, then returns its endpoint. -/
def ordinary : Tape six.card 2 := fun _ i j =>
  BitVec.ofNat _ (if j.val = 0 then 7 else (endpoints i).val)

/-- The first slot exhausts all 28 words on every round. -/
def misses : Tape six.card 2 := fun _ _ _ => BitVec.ofNat _ 7

/-- Run the same strict gather as the chronological writer. -/
def pair (ω : Draw six.card 2) : Bool :=
  gatheredTest Geometry.Example.rows six (orderedRows six) ω

def trial (t : Tape six.card 2) : Bool × ℕ × List ℕ × ℕ :=
  let ids := orderedRows six
  let r := run hm (gatheredTest Geometry.Example.rows six ids) t
  (r.fallback, r.fallbackTests, List.ofFn fun i => (r.sample i).val, bill 10 100 r)

/-- A synthetic 11-bit charge per *completed* pair test isolates the
sampler's variable control costs from the separate geometry tariff. -/
def meter (t : Tape six.card 2) : ℕ :=
  (Meter.execute 6 hm (test Geometry.Example.rows six) (fun _ => 11) t).2

def zeroPair (ω : Draw 3 2) : Bool := decide (∀ i, ω i = 0)

def lastOnly : Tape 3 2 := fun round _ word =>
  BitVec.ofNat _ (if round.val = 23 ∧ word.val = 27 then 0 else 3)

def check : IO Unit := do
  Lean.Internal.setExitOnPanic true
  let outcomes := (List.range 16).map tiny
  unless outcomes.count none = 1 ∧ (List.ofFn fun i : Fin 3 => outcomes.count (some i)) = [5,5,5] do
    throw (IO.userError "unequal finite rejection fibers")
  IO.println "Two-group tapes returned [5, 5, 5] successes and one failure."
  unless pair endpoints && !gatheredTest Geometry.Example.changed six (orderedRows six) endpoints do
    throw (IO.userError "geometric endpoint test failed")
  let passing := (List.range 36).filter fun i => pair (tuple hm 2 i)
  unless passing = [3,4,5,9,10,11,18,19,24,25,30,31] do
    throw (IO.userError "wrong ordered pairs")
  unless trial ordinary = (false, 0, [0,5], 6408) ∧ trial misses = (true, 5, [1,5], 6908) do
    throw (IO.userError "wrong first accepted pair or reservation")
  -- Ordinary uses four comparisons. The other tape uses 36*28, then
  -- pays for counters 35 down to 31 including five geometric checks.
  unless meter ordinary = 6135 + 108 * wordPrice 6 ∧ meter misses = 26039 + 9944 * wordPrice 6 do
    throw (IO.userError "unexpected sampler work")
  IO.println "Six rows passed 12 of 36 pairs. Ordinary [0,5] and fallback [1,5] matched both bills."
  let late := run (by decide) zeroPair lastOnly
  let worst := run (by decide) zeroPair (fun _ _ _ => 1)
  unless late.fallback = false ∧ late.fallbackTests = 0 ∧ zeroPair late.sample do
    throw (IO.userError "lost the last eligible round or word")
  unless worst.fallback = true ∧ worst.fallbackTests = 9 ∧ zeroPair worst.sample do
    throw (IO.userError "failed to reach the last fallback counter")
  let singleton := run (m := 1) (s := 2) (by decide) (fun _ => true) (fun _ _ _ => 0)
  unless bitBudget 1 2 = 0 ∧ singleton.fallback = true ∧ singleton.fallbackTests = 1 do
    throw (IO.userError "invalid zero-bit case")
  IO.println "Final-word success, all nine fallback tests, and the singleton zero-bit tape passed."

end KVReads.Halfspace.Sampling.Replay

def main : IO Unit := KVReads.Halfspace.Sampling.Replay.check
