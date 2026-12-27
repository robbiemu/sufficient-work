import AngleGate

open AngleGate
set_option autoImplicit false

namespace Review

-- (2,6,6 | 1) against (1,0,0 | u). The prefix admits u = 1/2.
theorem fractional :
    reject 16 77 ⟨2,1,1⟩ = false ∧
    Aligned ⟨2,1,1⟩ ⟨2,1,1⟩ ∧ answer 16 77 ⟨2,1,1⟩ ⟨2,1,1⟩ = true := by
  unfold Aligned Compatible
  decide

theorem integerTail (u : Int) : AngleGate.exact 16 77 (2+u) (1+u*u) = false := by
  simp only [AngleGate.exact, decide_eq_false_iff_not]
  by_cases h : u ≤ 0
  · have := square u
    grind
  · have := square (u-1)
    grind

-- A zero hidden query still allows a nonzero hidden candidate in a real line.
theorem zeroQueryTail :
    answer 16 16 ⟨4,1,0⟩ ⟨1,0,0⟩ = true ∧
    Aligned ⟨4,1,0⟩ ⟨1,0,256⟩ ∧ answer 16 16 ⟨4,1,0⟩ ⟨1,0,256⟩ = false := by
  unfold Aligned Compatible
  decide

-- Dropping Measured permits an incorrect first stop.
theorem inconsistent :
    AngleGate.exact 16 16 4 1 = true ∧
    (scan 16 16 (fun _ => true) [fun _ => some ⟨0,1,0⟩]).accept = false ∧
    ¬ Compatible ⟨0,1,0⟩ ⟨1,4,0⟩ := by
  unfold Compatible
  decide

end Review

#print axioms Review.fractional
#print axioms Review.integerTail
#print axioms Review.zeroQueryTail
#print axioms Review.inconsistent
