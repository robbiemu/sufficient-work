module

import KVReads.Research.ScoreFeatures
meta import Lean.Elab.Command

open Lean Elab Command

run_cmd do
  let env ← getEnv
  let imports := env.allImportedModuleNames
  for paperPrefix in #[`KVReads.AttentionRefinement, `KVReads.RefineKV, `KVReads.Moments.Alternation,
      `KVReads.Moments.Minimax] do
    if imports.any (paperPrefix.isPrefixOf ·) then
      throwError m!"The research proof imported the paper dependency {paperPrefix}"
  for n in #[`KVReads.Research.ScoreFeatures.FiniteDuality, `KVReads.Research.ScoreFeatures.GridWitness,
      `KVReads.Moments.Replication] do
    unless imports.contains n do
      throwError m!"Missing research dependency {n}"
  logInfo "The research target loads finite duality and replication independently of both papers and alternation"
