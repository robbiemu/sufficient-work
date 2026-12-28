import Positive.Proof

open Positive

example : Challenge Rat := solution

#print axioms Positive.source
#print axioms Positive.local_allowed
#print axioms Positive.local_row
#print axioms Positive.distSq_nonnegative
#print axioms Positive.distSq_zero
#print axioms Positive.sum_nonnegative
#print axioms Positive.first_zero
#print axioms Positive.six_layouts
#print axioms Positive.exact_layouts
#print axioms Positive.det_compose
#print axioms Positive.change_basis
#print axioms Positive.transfer
#print axioms Positive.least_squares
#print axioms Positive.same_prediction
#print axioms Positive.mixed
#print axioms Positive.Price.swap
#print axioms Positive.pure_price
#print axioms Positive.mixed₁
#print axioms Positive.mixed₂
#print axioms Positive.mixed₃
#print axioms Positive.mixed₄
#print axioms Positive.exact_first
#print axioms Positive.deterministic_bound
#print axioms Positive.table_bounds
#print axioms Positive.bounds
#print axioms Positive.deterministic
#print axioms Positive.product_valid
#print axioms Positive.product_sum
#print axioms Positive.covers_kernels
#print axioms Positive.local_endpoint
#print axioms Positive.joint_endpoint
#print axioms Positive.fits
#print axioms Positive.approach_losses
#print axioms Positive.positive_family
#print axioms Positive.small_positive
#print axioms Positive.approach
#print axioms Positive.frontier
#print axioms Positive.solution
#print axioms Positive.kernel_threshold
#print axioms Positive.no_zero_pair
#print axioms Positive.no_minimum

private def draw (name : String) (d : Draw) : IO Unit := do
  let p : Mat Rat := weight d
  let a := p.mul (input₁ d)
  let b := p.mul (input₂ d)
  IO.println s!"{name}\t{p.det}\t{a.x}\t{a.y}\t{b.x}\t{b.y}\t{(Mat.mk a b).det}"

private def losses (name : String) (b : Books Rat) (e : Encoding) : IO Unit :=
  IO.println s!"{name}\t{firstSum b e / 4}\t{secondSum b e / 4}"

private def fixture (d : Draw) : Law Rat Message :=
  [(1/3,localBits d), (2/3,jointBits d), (0,⟨false,true,true⟩)]

def main : IO Unit := do
  draw "L1" .l₁
  draw "L2" .l₂
  draw "H1" .h₁
  draw "H2" .h₂
  losses "separate" localBooks localBits
  losses "joint" jointBooks jointBits
  for a in ([16,17,32,64,128,512,1024] : List Rat) do
    losses s!"cap-{a}" (approachBooks a (1/a)) localBits
  let b : Books Rat := jointBooks
  let t := productTable fixture
  let x := kernelSum fixture (out₁ b) first / 4
  let y := kernelSum fixture (out₂ b) second / 4
  IO.println s!"kernel\t{x}\t{y}"
  IO.println s!"table\t{t.length}\t{mass t}\t{total (firstSum b) t / 4}\t{total (secondSum b) t / 4}"
