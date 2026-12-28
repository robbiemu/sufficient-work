module

public import CalibrationInformation.Normal.Service
public import Mathlib.Data.Nat.Choose.Sum

/-! Counts and first moments of the gain words in a single translated cube.
On positive shifts the new face consists of words that hit the top digit.
The initial cube uses an unconditional private bound, so its minimum statistic
is assigned zero. -/

@[expose] public section

namespace CalibrationInformation.Normal.Upper

open Finset

abbrev Word (top : ℕ) := Tile → Fin (top + 1)

noncomputable def wordSet (sorted face : Bool) (top : ℕ) : Finset (Word top) := by
  classical
  exact univ.filter fun w ↦ (sorted = true → Monotone w) ∧
    (face = true → ∃ i, (w i).val = top)

def digitSum {top : ℕ} (w : Word top) : ℕ := ∑ i, (w i).val

def digitMin {top : ℕ} (w : Word top) : ℕ := univ.inf' univ_nonempty fun i ↦ (w i).val

structure Moments where
  count : ℕ
  digits : ℕ
  minima : ℕ
  deriving DecidableEq, Repr

noncomputable def wordMoments (sorted face : Bool) (top : ℕ) : Moments :=
  let ws := wordSet sorted face top
  ⟨ws.card, ∑ w ∈ ws, digitSum w, if face then ∑ w ∈ ws, digitMin w else 0⟩

def labelledMoments (face : Bool) (top : ℕ) : Moments :=
  let full := (top + 1)^76
  let inner := top^76
  if face then
    ⟨full-inner, 76*(top*full-(top-1)*inner)/2, inner⟩
  else
    ⟨full, 76*top*full/2, 0⟩

def orderedMoments (face : Bool) (top : ℕ) : Moments :=
  let free := if face then 75 else 76
  let count := (top + free).choose free
  ⟨count, free*top*count/2 + (if face then top*count else 0),
    if face then (top+free).choose (free+1) else 0⟩

def expectedMoments (sorted face : Bool) (top : ℕ) : Moments :=
  if sorted then orderedMoments face top else labelledMoments face top

/-- The sole combinatorial input to the affine-mass count for each ordering. -/
def MomentFormula (sorted : Bool) : Prop :=
  ∀ face top, wordMoments sorted face top = expectedMoments sorted face top

end CalibrationInformation.Normal.Upper
