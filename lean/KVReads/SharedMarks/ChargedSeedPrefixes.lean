module

public import KVReads.SharedMarks.ChargedOperational
public import KVReads.SharedMarks.ChargedBitsFair

/-! Joint fair law of all finite prefixes supplied by the two independent source arrays. -/

@[expose] public section

open MeasureTheory Set
open scoped ENNReal

namespace KVReads.SharedMarks.ChargedSeedCall

open ChargedReader ChargedBits ChargedRefinement

noncomputable section

private theorem array_prefix_mass {I J : Type*} [Fintype I] [Fintype J] (width : I → J → ℕ)
    (bits : (i : I) → (j : J) → Fin (width i j) → Bool) :
    (Measure.pi fun _ : I => Measure.pi fun _ : J => intervalLaw 0 1)
      {w | ∀ i j, (fun b : Fin (width i j) => uniformBit (w i j) b.val) = bits i j} =
        ∏ i, ∏ j, ENNReal.ofReal (1/(2:ℝ)^(width i j)) := by
  let events (i : I) := {w : J → ℝ | ∀ j,
    (fun b : Fin (width i j) => uniformBit (w j) b.val) = bits i j}
  have he : {w | ∀ i j, (fun b : Fin (width i j) => uniformBit (w i j) b.val) = bits i j} =
      Set.univ.pi events := by
    ext z
    simp [events]
  rw [he, Measure.pi_pi]
  exact Finset.prod_congr rfl fun i _ => independent_prefix_mass (width i) (bits i)

theorem seed_fair_prefix_mass {H : Type*} [Fintype H] (p : Parameters H) (n k : ℕ)
    (g : Fin (cutoffs p n k).length → Fin (n+1) → ℕ)
    (l : Fin ((cutoffs p n k).length+1) → Fin n → ℕ)
    (gb : ∀ i j, Fin (g i j) → Bool) (lb : ∀ i j, Fin (l i j) → Bool) :
    seedMeasure p n k {z |
      (∀ i j, (fun b : Fin (g i j) => uniformBit (z.1 i j) b.val) = gb i j) ∧
      (∀ i j, (fun b : Fin (l i j) => uniformBit (z.2 i j) b.val) = lb i j)} =
    (∏ i, ∏ j, ENNReal.ofReal (1/(2:ℝ)^(g i j))) *
    (∏ i, ∏ j, ENNReal.ofReal (1/(2:ℝ)^(l i j))) := by
  let A := {w : ChargedGapLaw.GapSeeds n (cutoffs p n k) | ∀ i j,
    (fun b : Fin (g i j) => uniformBit (w i j) b.val) = gb i j}
  let B := {w : ChargedGapLaw.LocalSeeds n (cutoffs p n k) | ∀ i j,
    (fun b : Fin (l i j) => uniformBit (w i j) b.val) = lb i j}
  change seedMeasure p n k (A ×ˢ B) = _
  rw [Measure.prod_prod]
  exact congrArg₂ (· * ·) (array_prefix_mass g gb) (array_prefix_mass l lb)

/-- Arbitrary finite prefixes, including different widths on different source
coordinates, have their joint independent fair-bit probabilities. -/
def FairPrefixLaw {H : Type*} [Fintype H] (p : Parameters H) (n k : ℕ) : Prop :=
  ∀ (g : Fin (cutoffs p n k).length → Fin (n+1) → ℕ)
    (l : Fin ((cutoffs p n k).length+1) → Fin n → ℕ)
    (gb : ∀ i j, Fin (g i j) → Bool) (lb : ∀ i j, Fin (l i j) → Bool),
    seedMeasure p n k {z |
      (∀ i j, (fun b : Fin (g i j) => uniformBit (z.1 i j) b.val) = gb i j) ∧
      (∀ i j, (fun b : Fin (l i j) => uniformBit (z.2 i j) b.val) = lb i j)} =
    (∏ i, ∏ j, ENNReal.ofReal (1/(2:ℝ)^(g i j))) *
    (∏ i, ∏ j, ENNReal.ofReal (1/(2:ℝ)^(l i j)))

theorem seed_prefixes_fair {H : Type*} [Fintype H] (p : Parameters H) (n k : ℕ) : FairPrefixLaw p n k :=
  seed_fair_prefix_mass p n k

end
end KVReads.SharedMarks.ChargedSeedCall
