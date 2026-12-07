module

import all KVReads.Moments.Minimax
import all KVReads.Moments.Alternation.Witness
import all KVReads.Moments.Alternation
import all KVReads.Moments.Alternation.NodalWeights
import all KVReads.Moments.Replication
import all KVReads.Research.ScoreFeatures
import all KVReads.Research.ScoreFeatures.GridWitness
meta import Lean.Elab.Command
meta import Lean.Util.FoldConsts

open Lean Elab Command

meta def projectProofClosure (env : Environment) (first : Name) : NameSet := Id.run do
  let mut seen : NameSet := {}
  let mut remaining := #[first]
  let project : Name := `KVReads
  while !remaining.isEmpty do
    let curr := remaining.back!
    remaining := remaining.pop
    unless seen.contains curr do
      seen := seen.insert curr
      if let some info := env.find? curr then
        for next in info.getUsedConstantsAsSet.toArray do
          if project.isPrefixOf next then remaining := remaining.push next
  return seen

run_cmd do
  let env ← getEnv
  for result in #[`KVReads.Moments.sharpMinimax_isLeast, `KVReads.Moments.expected_lower_bound] do
    let depends := projectProofClosure env result
    for required in #[`KVReads.Moments.exists_separator_of_no_alternation,
        `KVReads.Moments.exists_smaller_residual, `KVReads.Moments.signedNodalWeight_spec,
        `KVReads.Moments.indistinguishable_pair_of_weights] do
      unless depends.contains required do
        throwError m!"{result} does not trace to {required} ({depends.toArray.size} project constants)"
    logInfo m!"{result} traces through the separator, perturbation, nodal identity, and replication"
  for result in #[`KVReads.Research.ScoreFeatures.sharpMinimax_isLeast,
      `KVReads.Research.ScoreFeatures.expected_lower_bound] do
    let depends := projectProofClosure env result
    for required in #[`KVReads.Research.ScoreFeatures.finite_dual_witness,
        `KVReads.Research.ScoreFeatures.exists_grid_weights, `KVReads.Moments.indistinguishable_pair_of_weights] do
      unless depends.contains required do
        throwError m!"{result} does not trace to {required} ({depends.toArray.size} project constants)"
    logInfo m!"{result} traces through finite duality, grid weights, and replication"
