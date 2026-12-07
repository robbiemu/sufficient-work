module

public import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Ring

/-! The difference between ordinary query bills with common exact-key and suffix
reads. Alignment, compression and directory selection supply the measured input
extents. The signed byte difference is an integer. -/

@[expose] public section

open scoped BigOperators

namespace KVReads.RollingValue

variable {P : Type*} [Fintype P]

def rollingQueryBytes (key suffix directory certificate : ℤ)
    (prefixBytes refinement : P → ℤ) (skipRefinement : P → Bool) : ℤ :=
  key + suffix + directory + certificate +
    ∑ tile, (prefixBytes tile + if skipRefinement tile then 0 else refinement tile)

def completeQueryBytes (key suffix directory : ℤ) (complete : P → ℤ) : ℤ :=
  key + suffix + directory + ∑ tile, complete tile

/-- The common accesses cancel. Savings depend on the omitted refinement extents
and the complete comparator's actual per-tile prices. -/
theorem ordinaryQuery_difference (key suffix rollingDir completeDir certificate : ℤ)
    (prefixBytes refinement complete : P → ℤ) (skipRefinement : P → Bool) :
    rollingQueryBytes key suffix rollingDir certificate prefixBytes refinement skipRefinement -
      completeQueryBytes key suffix completeDir complete =
    (rollingDir - completeDir) + certificate +
      (∑ tile, (prefixBytes tile + refinement tile - complete tile)) -
      ∑ tile, (if skipRefinement tile then refinement tile else 0) := by
  have split (tile : P) :
      (if skipRefinement tile then 0 else refinement tile) =
        refinement tile - (if skipRefinement tile then refinement tile else 0) := by
    cases skipRefinement tile <;> simp
  simp only [rollingQueryBytes, completeQueryBytes, split, Finset.sum_add_distrib,
    Finset.sum_sub_distrib]
  ring

end KVReads.RollingValue
