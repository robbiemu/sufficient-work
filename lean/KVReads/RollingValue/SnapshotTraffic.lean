module

public import KVReads.RollingValue.Snapshot
public import KVReads.RollingValue.Traffic

/-! Account for ordinary queries using the same decisions as the snapshot reader.
The encoded aligned extents are supplied by the layout; retries are separate. -/

@[expose] public section

open scoped BigOperators

namespace KVReads.RollingValue

def align128 (bytes : ℕ) : ℕ := 128 * ((bytes + 127) / 128)

def splitDirectoryBytes (tiles : ℕ) : ℕ := align128 (32 + 16 * (tiles + 1))

def completeDirectoryBytes (tiles : ℕ) : ℕ := align128 (32 + 8 * (tiles + 1))

def spectralCertificateBytes (tiles : ℕ) : ℕ := align128 (784 * tiles)

/-- Each argument is an aligned extent after selecting raw or compressed framing. -/
def bestCompleteBytes (interleaved prefixBytes refinement joined : ℕ) : ℕ :=
  min interleaved (min (prefixBytes + refinement) joined)

namespace SealedValues

variable {α D Head : Type*} [Fintype D] [DecidableEq D] [Fintype Head]
variable {cache : Cache α} {value : α → EuclideanSpace ℝ D}
variable (codes : SealedValues cache value) (query : SnapshotQuery cache Head)
variable (arithmetic : RollingArithmetic) (η : ℝ)

noncomputable def skips (j : cache.Tile) : Bool := decide (codes.mode query arithmetic η j = .coarse)

theorem refinementRead_eq (j : cache.Tile) :
    (codes.mode query arithmetic η j).refinementRead (codes.refinementBytes j) =
      if codes.skips query arithmetic η j then 0 else codes.refinementBytes j := by
  cases h : codes.mode query arithmetic η j <;> simp [skips, h, TileMode.refinementRead]

/-- Rolling bytes are charged from the computed scan, once per sealed tile. -/
noncomputable def ordinaryRollingBytes (key suffix : ℕ) (prefixBytes : cache.Tile → ℕ) : ℤ :=
  rollingQueryBytes key suffix (splitDirectoryBytes cache.sealed.length)
    (spectralCertificateBytes cache.sealed.length) (fun j ↦ prefixBytes j)
    (fun j ↦ codes.refinementBytes j) (codes.skips query arithmetic η)

/-- The identical key and suffix reads are charged on the complete path. -/
def ordinaryCompleteBytes (key suffix : ℕ) (prefixBytes interleaved joined : cache.Tile → ℕ) : ℤ :=
  completeQueryBytes key suffix (completeDirectoryBytes cache.sealed.length)
    (fun j ↦ bestCompleteBytes (interleaved j) (prefixBytes j) (codes.refinementBytes j) (joined j))

/-- The signed difference uses precisely the modes that selected the reconstructed
rows, together with the smallest supplied complete framing on each tile. -/
theorem ordinarySnapshot_difference (key suffix : ℕ) (prefixBytes interleaved joined : cache.Tile → ℕ) :
    codes.ordinaryRollingBytes query arithmetic η key suffix prefixBytes -
      codes.ordinaryCompleteBytes key suffix prefixBytes interleaved joined =
    ((splitDirectoryBytes cache.sealed.length : ℤ) - completeDirectoryBytes cache.sealed.length) +
      spectralCertificateBytes cache.sealed.length +
      (∑ j, ((prefixBytes j : ℤ) + codes.refinementBytes j -
        bestCompleteBytes (interleaved j) (prefixBytes j) (codes.refinementBytes j) (joined j))) -
      ∑ j, (if codes.skips query arithmetic η j then (codes.refinementBytes j : ℤ) else 0) :=
  ordinaryQuery_difference _ _ _ _ _ _ _ _ _

end SealedValues

end KVReads.RollingValue
