module

import KVReads.AttentionRefinement
import KVReads.RefineKV
meta import Lean.Elab.Command

open Lean Elab Command

run_cmd do
  let env ← getEnv
  let imports := env.allImportedModuleNames
  let research : Name := `KVReads.Research
  if imports.any (research.isPrefixOf ·) then
    throwError "A paper target imported the research proof"
  for n in #[`KVReads.Moments.Alternation.Separator, `KVReads.Moments.Alternation.NodalWeights,
      `KVReads.Moments.Alternation.Witness, `KVReads.Moments.Replication,
      `KVReads.RefineKV.ReadBudget.Example.Ranking] do
    unless imports.contains n do
      throwError m!"Missing paper dependency {n}"
  logInfo "The paper targets load alternation, the nodal witness, and replication independently of ScoreFeatures"
