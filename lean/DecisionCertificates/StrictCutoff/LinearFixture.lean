module

public import DecisionCertificates.StrictCutoff.Linear

/-! Exact boundary cases for the scalar read count. -/

@[expose] public section

namespace DecisionCertificates.StrictCutoff.Linear.Fixture

open Prefix.Coefficients

def pair (a b : Rat) : Vec 2 := fun i => if i = 0 then a else b

def signs (x : Vec 2) (i : Fin 2) : Bool := decide (0 < x i)

/-- Opposite orientations. The two tested signs are independent. -/
theorem opposite : Flips (pair 1 (-1)) signs (pair (-1) 1) (fun _ => 2) := by
  intro i
  refine ⟨?_, show (0 : Rat) < 2 by decide, ?_⟩
  · unfold pair
    split <;> simp
  · intro v _ hv
    simp only [signs, hv, pair]
    split <;> decide +kernel

theorem exactly_two : Reads (pair 1 (-1)) 2 signs ∧ ¬ Reads (pair 1 (-1)) 1 signs := by
  refine ⟨sharp _ _, ?_⟩
  intro reads
  have impossible := solve opposite reads (fun _ h => h)
  omega

/-- One sum has the same value at the two heads, though both answers flip. -/
theorem sum_collision :
    dot (pair 1 1) (pair 1 (-1)) = dot (pair 1 1) (pair (-1) 1) ∧
    signs (pair 1 (-1)) 0 ≠ signs (pair (-1) 1) 0 ∧
    signs (pair 1 (-1)) 1 ≠ signs (pair (-1) 1) 1 := by decide +kernel

def shared (x : Vec 2) (_ : Fin 2) : Bool := decide (0 < dot (pair 1 1) x)

/-- Axis-only flips are too weak. Either unit increase changes its own
answer, yet one scalar sum suffices. A compensating decrease cancels it. -/
theorem axis_only :
    shared (pair 1 0) 0 ≠ shared (pair 0 0) 0 ∧
    shared (pair 0 1) 1 ≠ shared (pair 0 0) 1 ∧
    shared (pair 1 (-1)) 0 = shared (pair 0 0) 0 ∧
    Reads (pair 0 0) 1 shared ∧
    ¬ Flips (pair 0 0) shared (pair 1 1) (pair 1 1) := by
  have reads : Reads (pair 0 0) 1 shared :=
    .step (pair 1 1) (fun a _ _ => decide (0 < a)) (.stop _)
  refine ⟨by decide +kernel, by decide +kernel, by decide +kernel, reads, ?_⟩
  intro flips
  have impossible := solve flips reads (fun _ h => h)
  omega

end DecisionCertificates.StrictCutoff.Linear.Fixture
