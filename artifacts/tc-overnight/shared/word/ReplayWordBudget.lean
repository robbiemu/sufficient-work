import WordBudget.Proof
import WordBudget.Probability

open WordBudget

example : Challenge Rat := solution

#print axioms WordBudget.third
#print axioms WordBudget.other
#print axioms WordBudget.four_nonnegative
#print axioms WordBudget.four_zero
#print axioms WordBudget.first_zero
#print axioms WordBudget.second_zero
#print axioms WordBudget.double
#print axioms WordBudget.three_centers
#print axioms WordBudget.zero_weight
#print axioms WordBudget.two_weights
#print axioms WordBudget.separate_first
#print axioms WordBudget.joint_first
#print axioms WordBudget.fit_first
#print axioms WordBudget.lost_low
#print axioms WordBudget.second_weights
#print axioms WordBudget.joint_second
#print axioms WordBudget.separate_second
#print axioms WordBudget.pure_bounds
#print axioms WordBudget.average_le
#print axioms WordBudget.average_zero
#print axioms WordBudget.Bounds.mix
#print axioms WordBudget.sums_bounds
#print axioms WordBudget.exact_code
#print axioms WordBudget.small_code
#print axioms WordBudget.separate_zero
#print axioms WordBudget.separate_cut
#print axioms WordBudget.joint_zero
#print axioms WordBudget.joint_cut
#print axioms WordBudget.approach
#print axioms WordBudget.from_table
#print axioms WordBudget.exact_zero
#print axioms WordBudget.exact_cut
#print axioms WordBudget.frontier
#print axioms WordBudget.solution
#print axioms WordBudget.no_minimum

private def check (title : String) (b : Books Rat) (e : Encoding) : IO Unit :=
  IO.println s!"{title}\t{firstSum b e / 4}\t{secondSum b e / 4}"

def main : IO Unit := do
  check "separate-z" ⟨pair 0 4, pair 2 4, pair 1 2⟩ approachEncoding
  check "separate-c" ⟨pair 0 1, pair 8 4, pair 2 8⟩
    ⟨⟨false,true,true,true⟩, ⟨false,true,false,false⟩, ⟨false,false,false,true⟩⟩
  check "joint-z" ⟨pair 1 2, pair (10/3) 8, pair 0 4⟩
    ⟨⟨false,false,false,true⟩, ⟨false,false,true,false⟩, ⟨false,false,true,true⟩⟩
  check "joint-c" ⟨pair 1 2, pair 0 4, pair (4/3) 4⟩
    ⟨⟨false,false,true,true⟩, ⟨false,true,true,true⟩, ⟨false,false,false,true⟩⟩
  for j in [0:9] do
    let t : Rat := 1 / (2^j : Nat)
    check s!"approach-{j}" (approachBooks t) approachEncoding
