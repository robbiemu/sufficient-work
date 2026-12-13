module

public import KVReads.Halfspace.Tree.Measured
public import KVReads.Halfspace.Tree.Reprice
public import KVReads.Halfspace.Tree.WriterBound

/-!
# The writer's measured operations and its reported charge

The instrumented version assigns the detailed meter to each installation
on the same writer tape. Every historical charge is retained through the
same binary carries. The published state is exactly the one on which all
range calls will run. The receipt bounds the detailed work on every tape,
and the expected bound then follows by monotonicity.
-/

@[expose] public section

namespace KVReads.Halfspace.Tree

open scoped BigOperators Sampling KVReads.Halfspace.Tree

variable {n d B : ℕ}

noncomputable section

def measuredBuilder (K V : Fin n → Fin d → ℤ) (hd : d ≤ 128) (s : Tapes n) :
    Forest.Builder K V :=
  fun a p positive room =>
    let installed := builder K V hd rates (geometryFees d) s a p positive room
    ⟨installed.block, measuredInterval K hd a p positive room (intervalTapes s a p room)⟩

theorem builder_covers (K V : Fin n → Fin d → ℤ) (hd : d ≤ 128) (s : Tapes n) :
    Forest.Covers (builder K V hd rates (geometryFees d) s) (measuredBuilder K V hd s) :=
  fun a p hp room => ⟨rfl, by
    simp only [measuredBuilder, builder_eq]
    exact interval_measured_le K hd a p hp room _⟩

def measuredBuild (K V : Fin n → Fin d → ℤ) (hd : d ≤ 128) (s : Tapes n) :
    Forest.Built K V 0 n :=
  Forest.grow (measuredBuilder K V hd s) n le_rfl

/-- Every prefix has identical installed trees and structural counters
with or without the detailed price on geometric preparation. -/
theorem prefix_covered (K V : Fin n → Fin d → ℤ) (hd : d ≤ 128)
    (s : Tapes n) (m : ℕ) (room : m ≤ n) :
    (Forest.grow (measuredBuilder K V hd s) m room).Covered
      (Forest.grow (builder K V hd rates (geometryFees d) s) m room) :=
  (builder_covers K V hd s).after_appends m room

/-- The metered execution gives the exact published state and fits the
writer's own bit bill on every tape, including all fallback tapes. -/
theorem measured_build_spec (K V : Fin n → Fin d → ℤ) (hd : d ≤ 128) (s : Tapes n) :
    (measuredBuild K V hd s).state = (build K V hd s).state ∧
    (measuredBuild K V hd s).writerWork ≤ (build K V hd s).writerWork := by
  have covered := prefix_covered K V hd s n le_rfl
  exact ⟨covered.1, covered.writerWork⟩

theorem measured_writer_bound (K V : Fin n → Fin d → ℤ) (hd : d ≤ 128) (hn : n ≤ 2^B)
    (hk : ∀ i j, (K i j).natAbs ≤ 2^B) (hv : ∀ i j, (V i j).natAbs ≤ 255 * 2^253) :
    (𝔼 s : Tapes n, ((measuredBuild K V hd s).writerWork : ℝ)) ≤
      ((n * writerConstant * (B+1)^writerExponent : ℕ) : ℝ) := by
  apply le_trans _ (writer_bound K V hd hn hk hv)
  exact Finset.expect_le_expect fun s _ => Nat.cast_le.mpr (measured_build_spec K V hd s).2

end

end KVReads.Halfspace.Tree
