module

public import KVReads.SharedMarks.ChargedGapAgreement
public import KVReads.SharedMarks.ChargedBitsMachine

/-!
# One cap, one block, all tests

The cap and rational box program are fixed before drawing the bits. A box
at precision `b` encloses the *local* comparison threshold `cut / c`.
The real quantities specify what the program must compute.
-/

@[expose] public section

open MeasureTheory
open scoped ENNReal

namespace KVReads.Li.Marks

open SharedMarks ChargedBits ChargedRefinement ChargedGapLaw

variable {m H : ℕ}

abbrev Boxes (m H : ℕ) := ℕ → Fin m → Fin H → ℚ × ℚ

structure Valid (c : ℚ) (p : ℕ) (cut : Fin m → Fin H → ℝ) (box : Boxes m H) : Prop where
  positive : 0 < c
  unit : c ≤ 1
  num : (1-c).num.natAbs ≤ 2^p
  den : (1-c).den ≤ 2^p
  cap : ∀ i h, min 1 (cut i h) ≤ (c : ℝ)
  lower : ∀ b i h, ((box b i h).1 : ℝ) ≤ cut i h / c
  upper : ∀ b i h, cut i h / c ≤ ((box b i h).2 : ℝ)
  width : ∀ b i h, (box b i h).2 - (box b i h).1 ≤ 1 / (2:ℚ)^b

/-- There is no random-access real input to the executable. A gap stream
is indexed by request number and a local stream by original row ID. -/
structure Bits (m : ℕ) where
  gap : Fin (m + 1) → ℕ → Bool
  mark : Fin m → ℕ → Bool

/-- A stage that succeeds has a sparse list of original IDs and one subset
of that list for each test. -/
structure Report (m H : ℕ) where
  ids : Fin H → Finset (Fin m)
  proposals : Finset (Fin m)

structure Receipt (m H : ℕ) extends Report m H where
  fee : ℕ

structure Correct (c : ℚ) (cut : Fin m → Fin H → ℝ) (u : Fin m → ℝ)
    (r : Receipt m H) : Prop where
  ids : ∀ h i, i ∈ r.ids h ↔ u i ≤ cut i h
  proposals : ∀ i, i ∈ r.proposals ↔ u i ≤ (c : ℝ)
  charged : 1 + m * r.proposals.card ≤ r.fee
  subset : ∀ h, r.ids h ⊆ r.proposals

/-- A single band needs one gap array and two local arrays. The second
local array only fills in the mathematical tape for skipped rows. -/
abbrev Seed (m : ℕ) :=
  (Fin 1 → Fin (m+1) → ℝ) × (Fin 2 → Fin m → ℝ)

noncomputable def source (m : ℕ) : Measure (Seed m) :=
  (gapSeedsLaw m [0]).prod (localSeedsLaw m [0])

instance source_probability (m : ℕ) : IsProbabilityMeasure (source m) := by
  unfold source
  infer_instance

noncomputable def digits (z : Seed m) : Bits m :=
  ⟨fun j => uniformBit (z.1 0 j), fun i => uniformBit (z.2 0 i)⟩

noncomputable def tape (c : ℚ) (z : Seed m) : Fin m → ℝ :=
  rawMarks 0 [c] (RelEmbedding.refl (α := Fin m) (· ≤ ·)) z.1 z.2

def precision (m r : ℕ) := 5 * addressBits m + 5 + r

/-- Width with one spare unit for the next attempt. -/
def base (m H p : ℕ) := p + 12 * addressBits m + H + 30

noncomputable def limit (m H p d : ℕ) (c : ℚ) : ℝ :=
  2048 * (H+1:ℝ) * (base m H p:ℝ)^d *
    (1 + (m:ℝ)^2*c + 2*(H+1:ℝ)*geometricMoment d)

end KVReads.Li.Marks
