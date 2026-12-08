module

public import KVReads.RollingValue.DirectedSnapshot
public import KVReads.RollingValue.SnapshotTraffic

/-! The directed reader's ordinary traffic uses its actual shared modes. Wire
framing supplies the aligned record extents, as in the analytic snapshot. -/

@[expose] public section

open scoped BigOperators

namespace KVReads.RollingValue.DirectedSnapshot

variable {α D Head : Type*} [Fintype D] [DecidableEq D] [Fintype Head]
variable {cache : Cache α} {value : α → EuclideanSpace ℝ D}
variable {codes : SealedValues cache value} {query : SnapshotQuery cache Head}
variable (input : DirectedSnapshot codes query) (arithmetic : RollingArithmetic) (η : ℝ)

/-- Derive omission from the same mode that chooses the represented rows. -/
noncomputable def skips (j : cache.Tile) : Bool := decide (input.mode arithmetic η j = .coarse)

theorem refinementRead_eq (j : cache.Tile) :
    (input.mode arithmetic η j).refinementRead (codes.refinementBytes j) =
      if input.skips arithmetic η j then 0 else codes.refinementBytes j := by
  cases h : input.mode arithmetic η j <;> simp [skips, h, TileMode.refinementRead]

noncomputable def ordinaryRollingBytes (key suffix : ℕ) (prefixBytes : cache.Tile → ℕ) : ℤ :=
  rollingQueryBytes key suffix (splitDirectoryBytes cache.sealed.length)
    (spectralCertificateBytes cache.sealed.length) (fun j ↦ prefixBytes j)
    (fun j ↦ codes.refinementBytes j) (input.skips arithmetic η)

theorem ordinaryDirected_difference (key suffix : ℕ) (prefixBytes interleaved joined : cache.Tile → ℕ) :
    input.ordinaryRollingBytes arithmetic η key suffix prefixBytes -
      codes.ordinaryCompleteBytes key suffix prefixBytes interleaved joined =
    ((splitDirectoryBytes cache.sealed.length : ℤ) - completeDirectoryBytes cache.sealed.length) +
      spectralCertificateBytes cache.sealed.length +
      (∑ j, ((prefixBytes j : ℤ) + codes.refinementBytes j -
        bestCompleteBytes (interleaved j) (prefixBytes j) (codes.refinementBytes j) (joined j))) -
      ∑ j, (if input.skips arithmetic η j then (codes.refinementBytes j : ℤ) else 0) :=
  ordinaryQuery_difference _ _ _ _ _ _ _ _ _

end KVReads.RollingValue.DirectedSnapshot
