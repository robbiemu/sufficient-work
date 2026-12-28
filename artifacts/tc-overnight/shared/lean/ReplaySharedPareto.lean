module

import SharedPareto.Examples
meta import SharedPareto.Examples

#print axioms SharedPareto.prune_represents
#print axioms SharedPareto.prune_ordered
#print axioms SharedPareto.valid_cons
#print axioms SharedPareto.extend_noWorse
#print axioms SharedPareto.frontier_represents
#print axioms SharedPareto.frontier_exact
#print axioms SharedPareto.solve
#print axioms SharedPareto.rational
#print axioms SharedPareto.infeasible_iff
#print axioms SharedPareto.optimal
#print axioms SharedPareto.breakpoint
#print axioms SharedPareto.Examples.all_four
#print axioms SharedPareto.Examples.unsupported
#print axioms SharedPareto.Examples.thresholds
#print axioms SharedPareto.Examples.dominance
#print axioms SharedPareto.Examples.boundary

public section

open SharedPareto SharedPareto.Examples

private def showPoint (p : Point) : String :=
  s!"{p.cost.first}\t{p.cost.second}\t{p.choices}"

def main : IO Unit := do
  let xs := frontier conflict
  for p in xs do
    IO.println s!"conflict\t{showPoint p}"
  for b in budgets do
    let result := ((query xs b).map showPoint).getD "infeasible"
    IO.println s!"budget\t{b}\t{result}"
  for p in frontier ties do
    IO.println s!"ties\t{showPoint p}"
