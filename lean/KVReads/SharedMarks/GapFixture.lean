module

public import KVReads.SharedMarks.Gaps
meta import KVReads.SharedMarks.Gaps
public import Mathlib.Algebra.Field.Rat

/-! Exact address and mass checks for a single expansion from `s = 1/4`.
The independent histogram enumerates row decisions and groups them by the
position of the first true bit. -/

@[expose] public section

namespace KVReads.SharedMarks.GapFixture

open KVReads.SharedMarks.Gaps

structure Observation where
  complement : List ℕ
  trace : Trace
  emitted : List ℕ
  mass : ℚ
  deriving DecidableEq

def observe (marks : List ℚ) (t : ℚ) : Observation :=
  let s : ℚ := 1 / 4
  let unseen := marks.zipIdx.filter fun (mark, _) => decide (s < mark)
  let trace := encode (unseen.map fun (mark, _) => decide (mark ≤ t))
  let p := (t - s) / (1 - s)
  ⟨unseen.map Prod.snd, trace, (trace.select unseen).map Prod.snd, trace.mass p (1 - p)⟩

def marks : List ℚ := [1, 1/8, 1/2, 3/4, 1/16, 3/8, 1/4, 7/8]

/-- Row 6 is already exposed by equality at the old threshold. Row 2
enters by equality at the new threshold in the last case. -/
def cases : List (String × Observation × Observation) := [
  ("empty complement", observe [1/8, 1/4] (1/2),
    ⟨[], .done 0, [], 1⟩),
  ("empty band", observe marks (1/4),
    ⟨[0, 2, 3, 5, 7], .done 5, [], 1⟩),
  ("fully exposed", observe marks 1,
    ⟨[0, 2, 3, 5, 7], .hit 0 (.hit 0 (.hit 0 (.hit 0 (.hit 0 (.done 0))))), [0, 2, 3, 5, 7], 1⟩),
  ("skipped old addresses", observe marks (1/2),
    ⟨[0, 2, 3, 5, 7], .hit 1 (.hit 1 (.done 1)), [2, 5], 8/243⟩)]

def masks : ℕ → List (List Bool)
  | 0 => [[]]
  | m + 1 =>
    let tails := masks m
    tails.map (false :: ·) ++ tails.map (true :: ·)

/-- Dense reference calculated from counts of successes and failures. -/
def denseFirstMasses (m : ℕ) (p : ℚ) : List ℚ :=
  (List.range (m + 1)).map fun g =>
    let group := (masks m).filter fun bs => (bs.takeWhile (!·)).length == g
    (group.map fun bs => p ^ bs.count true * (1 - p) ^ bs.count false).sum

def gapFirstMasses (m : ℕ) (p : ℚ) : List ℚ :=
  ((List.range m).map fun g => (1 - p) ^ g * p) ++ [(1 - p) ^ m]

def checks : Bool :=
  cases.all (fun (_, actual, expected) => decide (actual = expected)) &&
    [0, 1/3, 1].all (fun p => decide (denseFirstMasses 5 p = gapFirstMasses 5 p)) &&
    decide (denseFirstMasses 5 (1/3) = [1/3, 2/9, 4/27, 8/81, 16/243, 32/243])

theorem checks_pass : checks = true := by decide +kernel

def showTrace : Trace → String
  | .done m => s!"done({m})"
  | .hit g rest => s!"hit({g}) {showTrace rest}"

end KVReads.SharedMarks.GapFixture

open KVReads.SharedMarks.GapFixture

def main : IO Unit := do
  for (name, actual, _) in cases do
    IO.println (s!"{name} | complement={actual.complement} | {showTrace actual.trace}" ++
      s!" | emitted={actual.emitted} | mass={actual.mass}")
  for p in ([0, 1/3, 1] : List ℚ) do
    IO.println s!"first gap on 5 rows | p={p} | dense={denseFirstMasses 5 p} | gap={gapFirstMasses 5 p}"
  unless checks do
    throw (IO.userError "Gap fixture failed")
