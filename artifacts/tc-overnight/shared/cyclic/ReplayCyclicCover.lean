module

import CyclicCover.Examples
meta import CyclicCover.Examples

#print axioms CyclicCover.inside_iff
#print axioms CyclicCover.visit_count
#print axioms CyclicCover.total.average
#print axioms CyclicCover.fiber_bound
#print axioms CyclicCover.necessary
#print axioms CyclicCover.project_hit
#print axioms CyclicCover.grid_selects
#print axioms CyclicCover.vertical
#print axioms CyclicCover.skip_lt
#print axioms CyclicCover.horizontal
#print axioms CyclicCover.step_selects
#print axioms CyclicCover.rows_spec
#print axioms CyclicCover.sufficient
#print axioms CyclicCover.Selects.covers
#print axioms CyclicCover.cover_iff
#print axioms CyclicCover.solve
#print axioms CyclicCover.feasible_iff
#print axioms CyclicCover.Examples.five_bit
#print axioms CyclicCover.Examples.joint
#print axioms CyclicCover.Examples.area_fails
#print axioms CyclicCover.Examples.drop
#print axioms CyclicCover.Examples.rounded_grid
#print axioms CyclicCover.Examples.rounded_step
#print axioms CyclicCover.Examples.empty

public section

open CyclicCover

private def emit (d m a b : Nat) : IO Unit := do
  let key := s!"{d}\t{m}\t{a}\t{b}"
  if feasible d m a b then
    let starts := (List.range m).map (design d m b)
    let picks := (List.range d).flatMap fun x => (List.range d).map (locate d m b x)
    IO.println s!"{key}\t{starts}\t{picks}"
  else
    IO.println s!"{key}\tnone"

def main : IO Unit := do
  for d in [1:5] do
    for m in [0:6] do
      for a in [0:d+2] do
        for b in [0:d+2] do
          emit d m a b
  for (d, m, a, b) in [(8, 8, 3, 3), (16, 32, 3, 3), (24, 8, 8, 9),
      (24, 8, 9, 8), (32, 8, 16, 11), (32, 8, 15, 11), (5, 4, 3, 3),
      (7, 5, 5, 3), (8, 0, 8, 8), (8, 8, 8, 0)] do
    emit d m a b
