module

public import KVReads.SharedMarks.FiniteTrace

/-! Exact enumeration of a three-row, four-word adaptive reader. -/

@[expose] public section

namespace KVReads.SharedMarks.AdaptiveFixture

abbrev Row := Fin 3
abbrev Word := Fin 4

def region (i : Row) : Bool := decide (i = 2)

/-- First request level one everywhere. If only the first row has been
paid among rows 0 and 1, advance their region to level two. -/
def pilot : Controller Row Bool Word ℕ ℕ := fun past cur =>
  if past.isEmpty then (7, some (fun g => max (cur.cut g) 1))
  else if (cur.seen 0).isSome && (cur.seen 1).isNone then
    (9, some (fun g => if g then cur.cut g else max (cur.cut g) 2))
  else (11, none)

def run := finiteTrace region pilot (fun _ => 0) 5

def tape (a b c : Word) (i : Row) : Word :=
  if i = 0 then a else if i = 1 then b else c

def allTapes : List (Row → Word) := do
  let a ← List.finRange 4
  let b ← List.finRange 4
  let c ← List.finRange 4
  pure (tape a b c)

def record (v : Snapshot Row Bool Word ℕ) :=
  ((v.cut false, v.cut true), (v.seen 0, v.seen 1, v.seen 2))

def encode (r : Transcript Row Bool Word ℕ ℕ) :=
  (r.past.map (fun p => (record p.1, p.2)), record r.last, r.stopped)

def refTrace := run (tape 0 1 3)

/-- Compare every paid snapshot, every reply, and the explicit stop. -/
def fiber := allTapes.filter (fun u => encode (run u) == encode refTrace)

theorem population_size : allTapes.length = 64 := by decide
theorem recorded_replies : (refTrace.past.map Prod.snd, refTrace.stopped) = ([9, 7], some 11) := by decide
theorem paid_at_stop : record refTrace.last = ((2, 1), (some 0, some 1, none)) := by decide
theorem fiber_size : fiber.length = 3 := by decide
theorem residual_words : fiber.map (fun u => u 2) = [1, 2, 3] := by decide

/-- Raising the remaining region from 1 to 3 hits on positive codes 2 and 3. -/
theorem next_band_count : (fiber.filter (fun u => finiteBandMask region refTrace.last.cut
    (fun g => if g then 3 else 2) u 2)).length = 2 := by decide

/-- A change in a paid word changes the transcript and its stopping time. -/
theorem early_stopping_boundary : ((run (tape 0 0 3)).past.map Prod.snd, (run (tape 0 0 3)).stopped) =
    ([7], some 11) := by decide

end KVReads.SharedMarks.AdaptiveFixture
