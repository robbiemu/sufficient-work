import CutOrder.Examples

open CutOrder

example (n : Nat) : Challenge (prepare (R := Rat) (n := n)) plan := solution

#print axioms CutOrder.Key.total
#print axioms CutOrder.Key.trans
#print axioms CutOrder.Key.earlier
#print axioms CutOrder.Row.test_key
#print axioms CutOrder.prepare_order
#print axioms CutOrder.prepare_permutation
#print axioms CutOrder.prepare_negative
#print axioms CutOrder.prepare_sorted
#print axioms CutOrder.prepare_test
#print axioms CutOrder.prepare_monotone
#print axioms CutOrder.Cache.idAt_surjective
#print axioms CutOrder.Cache.idAt_injective
#print axioms CutOrder.orient_twice
#print axioms CutOrder.Cache.write_correct
#print axioms CutOrder.Cache.fold_correct
#print axioms CutOrder.Cache.decode_correct
#print axioms CutOrder.Window.mid_mem
#print axioms CutOrder.Window.halves
#print axioms CutOrder.Window.shrinks
#print axioms CutOrder.Window.start
#print axioms CutOrder.Window.advance
#print axioms CutOrder.Window.finish
#print axioms CutOrder.budget_iff
#print axioms CutOrder.budget_64
#print axioms CutOrder.search_step
#print axioms CutOrder.search_answer
#print axioms CutOrder.plan_correct
#print axioms CutOrder.Tree.recorded
#print axioms CutOrder.Tree.run_eq_of_agree
#print axioms CutOrder.Trace.empty
#print axioms CutOrder.Trace.step
#print axioms CutOrder.search_trace
#print axioms CutOrder.plan_cost
#print axioms CutOrder.solution
#print axioms CutOrder.upper
#print axioms CutOrder.certified
#print axioms CutOrder.upper_64
#print axioms CutOrder.tied_sorted
#print axioms CutOrder.tied_run
#print axioms CutOrder.reversed_tie

/-- Prepare once, then feed the executable exact raw comparisons. -/
private def emit {n : Nat} (tag : String) (rows : Vector (Row Rat) n) (ts : List Rat) :
    IO Unit := do
  let cache := prepare rows.get
  let tree := plan cache
  let ids := cache.order.toList.map Fin.val
  let flips := cache.negative.toList.map Bool.toNat
  let input := rows.toList.map fun r => ((r.a.num, r.a.den), (r.b.num, r.b.den))
  for t in ts do
    let raw := fun i => decide (0 < (rows.get i).score t)
    let r := tree.run raw
    let changed := tree.run fun i =>
      if r.probes.any (fun e => e.1 == i) then raw i else !raw i
    unless changed.probes == r.probes && changed.answer.cut == r.answer.cut &&
        changed.answer.bits == r.answer.bits do
      throw (IO.userError s!"Unvisited replies affected the run on {tag}")
    let bits := r.answer.bits.toList.map Bool.toNat
    let probes := r.probes.map fun (i, bit) => (i.val, bit.toNat)
    IO.println s!"{tag}\t{input}\t{(t.num, t.den)}\t{ids}\t{flips}\t{r.answer.cut}\t{bits}\t{probes}"

private def grid : List (Row Rat) :=
  let small : List Rat := [-1, 0, 1]
  (small.flatMap fun a => small.map fun b => (⟨a, b⟩ : Row Rat)) ++ [⟨1, -2⟩, ⟨-1, 2⟩]

private def mixed : Vector (Row Rat) 12 :=
  #v[⟨0, 1⟩, ⟨1, -1⟩, ⟨0, 0⟩, ⟨1/3, -2/3⟩, ⟨0, -1⟩, ⟨-1, 1⟩,
     ⟨3, 1⟩, ⟨-2, 1⟩, ⟨1, 0⟩, ⟨-1, 0⟩, ⟨-2/5, 4/5⟩, ⟨-1/3, 2/3⟩]

private def sixtyFour : Vector (Row Rat) 64 :=
  Vector.ofFn fun i =>
    let rank := (17 * i.val + 9) % 64
    let sign : Rat := if i.val % 3 = 1 then -1 else 1
    ⟨-sign * ((2 * rank + 1 : Nat) : Rat), sign * 128⟩

def main : IO Unit := do
  emit "empty" #v[] [1/2]
  for row in grid do
    emit "single" #v[row] [0, 1/2, 1]
  for a in grid do
    for b in grid do
      for c in grid do
        emit "triple" #v[a, b, c] [0, 1/4, 1/2, 3/4, 1]
  emit "mixed" mixed [-3, -1, 0, 1/3, 1/2, 2/3, 1, 2, 3]
  emit "large" sixtyFour ((List.range 129).map fun i : Nat => (i : Rat) / 128)
