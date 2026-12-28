module

import Pilot.Examples
meta import Pilot.Examples

#print axioms Pilot.choose_zero
#print axioms Pilot.zero_choose_succ
#print axioms Pilot.pascal
#print axioms Pilot.selected_count
#print axioms Pilot.choose_pos
#print axioms Pilot.samples_zero
#print axioms Pilot.mem_samples
#print axioms Pilot.samples_nodup
#print axioms Pilot.recover
#print axioms Pilot.samples_length
#print axioms Pilot.marked_law
#print axioms Pilot.total_nil
#print axioms Pilot.total_cons
#print axioms Pilot.total_congr
#print axioms Pilot.total_mono
#print axioms Pilot.total_const
#print axioms Pilot.total_mul
#print axioms Pilot.split_total
#print axioms Pilot.group_by_value
#print axioms Pilot.pilots_one
#print axioms Pilot.draws_pos
#print axioms Pilot.pilots_mono
#print axioms Pilot.pilots_congr
#print axioms Pilot.marked_sum
#print axioms Pilot.product_law
#print axioms Pilot.indicator_anti
#print axioms Pilot.indicator_mono
#print axioms Pilot.passes_mono
#print axioms Pilot.panel_of_order
#print axioms Pilot.Panel.to_order
#print axioms Pilot.Panel.balance
#print axioms Pilot.mark
#print axioms Pilot.rectangle_lower
#print axioms Pilot.area_le_inversions
#print axioms Pilot.gate_iff
#print axioms Pilot.inversions_eq
#print axioms Pilot.worst_panel
#print axioms Pilot.worst_misses
#print axioms Pilot.worst_cross
#print axioms Pilot.area_between
#print axioms Pilot.inversions_between
#print axioms Pilot.Panel.mark_bad
#print axioms Pilot.upper
#print axioms Pilot.worst_draw
#print axioms Pilot.worst_distribution
#print axioms Pilot.sharp
#print axioms Pilot.gate_count
#print axioms Pilot.Panel.possible
#print axioms Pilot.below_target
#print axioms Pilot.Panel.automatic
#print axioms Pilot.lowerTail_mono
#print axioms Pilot.calibrated
#print axioms Pilot.mem_orders
#print axioms Pilot.orders_nodup
#print axioms Pilot.orders_pos
#print axioms Pilot.mem_canonical
#print axioms Pilot.canonical_perm
#print axioms Pilot.canonical_sample
#print axioms Pilot.picked_map
#print axioms Pilot.canonical_map
#print axioms Pilot.relabel
#print axioms Pilot.mem_fiber
#print axioms Pilot.uniform_pairs
#print axioms Pilot.shuffle_law
#print axioms Pilot.inversions_perm
#print axioms Pilot.shuffle_counts
#print axioms Pilot.Registered.bad_iff
#print axioms Pilot.Registered.counts
#print axioms Pilot.Registered.cutoff
#print axioms Pilot.Registered.gate
#print axioms Pilot.Registered.assurance_count
#print axioms Pilot.Registered.risk
#print axioms Pilot.Registered.attained
#print axioms Pilot.Registered.shuffle_risk
#print axioms Pilot.Registered.shuffle_attained
#print axioms Pilot.perfect_head
#print axioms Pilot.one_miss
#print axioms Pilot.Examples.tiny
#print axioms Pilot.Examples.different_at_two
#print axioms Pilot.Examples.four_blocks
#print axioms Pilot.Examples.false_assurance
#print axioms Pilot.Examples.no_gate
#print axioms Pilot.Examples.larger

public section

open Pilot

private def small (k m s t : Nat) : IO Unit := do
  let all := List.range (k+m)
  for is in samples all k do
    let os := all.filter (fun i => !is.contains i)
    let h := misses k is
    let key := s!"{k}\t{m}\t{s}\t{t}\t{is}"
    let thresholds := List.range (s*t+1)
    let score := fun u v => (area u v, inversions u v)
    let trace := (samples is s).flatMap fun u => (samples os t).map (score u)
    let ac := thresholds.map (passes area is os s t)
    let pc := thresholds.map (passes inversions is os s t)
    let tail := thresholds.map (lowerTail k m h s t)
    IO.println s!"panel\t{key}\t{h}\t{trace}\t{ac}\t{pc}\t{tail}"
    if k+m ≤ 5 then
      let freq := (samples is s).flatMap fun u =>
        (samples os t).map fun v => (fiber is os s t u v).length
      let passed := thresholds.map (approved is os s t)
      IO.println s!"shuffle\t{key}\t{freq}\t{passed}"

private def numeric (k m h s t a : Nat) : IO Unit := do
  let tail := (List.range (a+1)).map (lowerTail k m h s t)
  IO.println s!"law\t{k}\t{m}\t{h}\t{s}\t{t}\t{draws k m s t}\t{tail}"

/-- Two tied full-score groups, smaller ID first within each group. -/
private def tied (r : Nat) : IO Unit := do
  let is := worstIn 16 5
  let os := worstOut 16 48 5
  let first := [11] ++ (List.range 9).reverse ++ (List.range' 21 (22-r)).reverse ++
    (List.range' 16 r).reverse
  let ids := first ++ (List.range 64).filter (fun i => !first.contains i)
  let w := ids.map fun i => (is ++ os)[i]!
  let u := picked is 10 w
  let v := picked os 22 w
  IO.println s!"tie\t{r}\t{u}\t{v}\t{area u (byRank v)}\t{inversions u v}"

def main : IO Unit := do
  for (k, m, s, t) in [(0, 0, 0, 0), (2, 2, 0, 1), (2, 2, 1, 1),
                        (2, 3, 1, 2), (3, 5, 2, 3), (4, 6, 2, 4)] do
    small k m s t
  numeric 8 24 3 5 11 1
  for h in [0:17] do
    numeric 16 48 h 10 22 2
  numeric 32 96 9 17 47 8
  for r in [0, 1, 2, 5] do
    tied r
