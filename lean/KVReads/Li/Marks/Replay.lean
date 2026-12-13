module

public import KVReads.Li.Marks
meta import KVReads.Li.Marks
import all Lean.Shell

/-!
# Exact block replay

From `lean/`, run `lake env lean --run KVReads/Li/Marks/Replay.lean`.
The test compares sparse answers to direct scans of explicitly supplied
rational tapes. It also checks equality, empty suffixes, full caps, both
kinds of retry, and the charge at an insufficient observation limit.
-/

public section

namespace KVReads.Li.Marks.Replay

private def verify {m H : ℕ} (tag : String) (c : ℚ) (x : Bits m)
    (u : Fin m → ℚ) (threshold : Fin H → ℚ) (L expectedGaps : ℕ)
    (r retryBits : ℕ := 0) : IO Unit := do
  let dense := List.finRange m
  let proposed := dense.filter (fun i => u i ≤ c)
  let exact := List.ofFn fun h => dense.filter (fun i => u i ≤ threshold h)
  let boxes : Boxes m H := fun _ i h =>
    if i ∈ proposed then (threshold h / c, threshold h / c)
    else panic! "local test at an unproposed address"
  let some (_,gaps) := attempt c boxes x r
    | throw (IO.userError s!"{tag} failed at the decisive precision")
  unless gaps = expectedGaps do
    throw (IO.userError s!"{tag} used {gaps} gap draws")
  let W := 12 + 12*L + H + 29
  let failed := ((List.range r).map fun j => 2048 * (H+1) * (W+j)^4 * (1+m*m)).sum
  let short := observe c 12 4 boxes x 0 r
  unless short.1.isNone && short.2 = failed do
    throw (IO.userError s!"{tag} dropped a failed pass or issued too early")
  let fee := failed + 2048 * (H+1) * (W+r)^4 * (1+m*proposed.length)
  let reserved := ((List.range r).map fun j => (2*m+1) * (5*L+5+j)).sum +
    (gaps+proposed.length) * (5*L+5+r)
  let reached := retryBits + (gaps+proposed.length) * (5*L+5+r)
  for fuel in [r+1, r+4] do
    let some a := run c 12 4 boxes x fuel
      | throw (IO.userError s!"{tag} failed at fuel {fuel}")
    let ids := List.ofFn fun h => (a.ids h).sort
    unless a.proposals.sort = proposed && ids = exact do
      throw (IO.userError s!"{tag} disagrees with dense scan")
    let bits := tally c boxes x (fun j k => k.fairBits m j) 0 fuel
    let work := tally c boxes x (fun j k => k.budget m H 12 4 j) 0 fuel
    let spent := tally c boxes x (fun j _ => prefixReads c x j) 0 fuel
    let measured := tally c boxes x (fun j _ => reachedWork c H 12 4 x j) 0 fuel
    unless spent = reached && spent ≤ measured && measured ≤ work do
      throw (IO.userError s!"{tag} bad reached debit {measured} at fuel {fuel}")
    unless bits = reserved && bits ≤ work && work ≤ a.fee && a.fee = fee do
      throw (IO.userError s!"{tag} bad debit {a.fee} at fuel {fuel}")
  IO.println s!"{tag} proposals {proposed}, lists {exact}, gaps {gaps}, bits {reached}/{reserved}, fee {fee}"

/-- Dyadic upper-endpoint bit convention. Three eighths is 0.010111... . -/
private def mixed : IO Unit := do
  let x : Bits 5 := {
    gap := fun j b => if j.val < 2 then decide (b = 1 ∨ b ≥ 3) else decide (b ≥ 2)
    mark := fun i b => decide ((i.val = 3 ∧ b = 0) ∨ b ≥ 2) }
  -- Gap uniforms (3/8,3/8,1/4) give skips (1,1,1); the last skip is terminal.
  -- The middle and final thresholds both exercise equality at inclusion.
  verify "mixed" (H:=3) (1/2) x ![7/8,1/8,3/4,3/8,1] ![1/16,1/8,3/8] 3 3

private def retryCases : IO Unit := do
  -- At b=10 the lower prefix edge equals 1/2. At b=11 it is strictly larger.
  let near := fun b : ℕ => decide (b = 0 ∨ b ≥ 10)
  let localRetry : Bits 1 := ⟨fun _ _ => true, fun _ => near⟩
  let gapRetry : Bits 1 := ⟨fun _ => near, fun _ _ => true⟩
  verify "mark retry" (H:=1) (1/2) localRetry ![1/4+1/2048] ![1/4] 1 1 1 20
  verify "gap retry" (H:=1) (1/2) gapRetry ![1/2] ![1/2] 1 1 1 10
  -- At the terminal boundary G = 1-c, neither pass can deliver a row.
  let skip : Bits 1 := ⟨fun _ b => decide (b = 0 ∨ b ≥ 11),
    fun _ _ => panic! "mark requested in skipped block"⟩
  verify "terminal retry" (H:=2) (1023/2048) skip ![3/4] ![1/4,1/3] 1 1 1 10
  -- The shared mark wins the tie on test 0 and just misses test 1.
  -- The first four passes use two prefixes each, of lengths 10 through 13.
  let shared : Bits 1 := ⟨fun _ _ => true, fun _ b => decide (b = 0 ∨ b ≥ 13)⟩
  verify "shared equality" (H:=3) 1 shared ![4097/8192] ![4097/8192,1/2,3/4] 1 1 4 92

def check : IO Unit := do
  Lean.Internal.setExitOnPanic true
  mixed
  retryCases
  verify "terminal" (m:=5) (H:=1) (1/2)
    ⟨fun _ b => decide (b ≥ 6), fun _ _ => true⟩ (fun _ => 1) ![1/2] 3 1
  verify "full" (m:=2) (H:=3) 1
    ⟨fun _ _ => true, fun _ _ => true⟩ (fun _ => 1) ![1/2,1,2] 2 2
  verify "empty" (m:=0) (H:=1) (1/2)
    ⟨fun _ _ => true, fun _ _ => true⟩ (fun _ => 1) ![1/2] 0 0

end KVReads.Li.Marks.Replay

def main : IO Unit := KVReads.Li.Marks.Replay.check
