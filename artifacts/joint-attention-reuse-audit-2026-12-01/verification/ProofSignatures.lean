module

import KVReads.Moments.Minimax
import KVReads.Research.ScoreFeatures
meta import Lean.Elab.Command
meta import Lean.Meta.Basic

open Lean Meta Elab Command

run_cmd liftTermElabM do
  for (paperName, researchName) in #[
      (`KVReads.Moments.sharpMinimax_isLeast, `KVReads.Research.ScoreFeatures.sharpMinimax_isLeast),
      (`KVReads.Moments.expected_lower_bound, `KVReads.Research.ScoreFeatures.expected_lower_bound)] do
    let paperType ← inferType (← mkConstWithFreshMVarLevels paperName)
    let researchType ← inferType (← mkConstWithFreshMVarLevels researchName)
    unless ← isDefEq paperType researchType do
      throwError m!"Different statement for {paperName} and {researchName}"
    logInfo m!"The paper and research statements are definitionally equal for {paperName}"

open KVReads.Moments

example {r : ℕ} {a b t : ℝ} {E : Type*} [NormedAddCommGroup E]
    [NormedSpace ℝ E] (e : E) (he : ‖e‖ = 1) (ht : 0 ≤ t) (htE : t < bestError r a b) :
    ∃ H : History a b E, (∀ j : Fin (r + 1), H.moment j = 0) ∧
      H.opposite.observe r = H.observe r ∧ 0 < H.scale ∧ t < ‖H.output‖ / H.scale :=
  KVReads.Research.ScoreFeatures.indistinguishable_pair
    (E := E) (r := r) (a := a) (b := b) (t := t) e he ht htE
