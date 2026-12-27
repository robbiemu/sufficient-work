module

public import CalibrationInformation.AlignedSites
public import CalibrationInformation.Packets
public import Mathlib.Data.Nat.Factorial.Basic

/-! Integer certificate from the corrected count in `interfaces/value-bit`.
The BF16 construction supplies the aligned sites and the mean width in the hypotheses. -/

@[expose] public section

namespace CalibrationInformation.NormalBankCount

open GainWords

def scale : ℕ := 52 * 1024 * 2 ^ 83
def trim : ℕ := scale / 65536

/-- The weights in the private linear form have denominator 4096. -/
def privateSites : ℕ :=
  2 ^ 77 + 2 * scale * 347 * (1 + 32 + 4096 + 4 * 63 * 64 + 12 * 127 * 64) / (832 * 4096)

def ordinary : ℕ := privateSites - 1 - 2 * trim

/-- `2 H S`, with the three contributions to `H` expressed in units of 1/4096. -/
def shifts : ℕ := 2 * scale * (8 * (15533 - 4) + 4 * 63 * 967 + 12 * 127 * 7) / 4096

def widthPerRow : ℕ := 1199 + (7057383 + 251730) / 1000 - 27
def meanSites : ℕ := widthPerRow * (52 * 76) * 2 ^ 80
def singleTaskCount : ℕ := shifts * 76 * ordinary ^ 75 * meanSites

theorem count_parameters :
    shifts = 95197434278540832467208290435072 ∧
    ordinary = 12353444604390949208781653803007 ∧ widthPerRow = 8481 := by decide +kernel

/-- The quotients are the archived downward-rounded trillionths. The second comparison
is the numerical ingredient for the value-only counting proof in the written report. -/
theorem count_comparisons :
    2 ^ 15927 < singleTaskCount ^ 2 ∧
    singleTaskCount ^ 2 * 10 ^ 12 / 2 ^ 15927 = 1576430579281 ∧
    Nat.factorial 76 * 2 ^ 15558 < singleTaskCount ^ 2 ∧
    singleTaskCount ^ 2 * 10 ^ 12 / (Nat.factorial 76 * 2 ^ 15558) = 1005351509378 := by
  decide +kernel

abbrev Family := AlignedSites shifts ordinary 75

/-- The baseline coverage proved by the four-square seed, path and endpoint averages.
The width may vary with the gain vector. -/
def CoversMean (f : Family) : Prop :=
  Fintype.card (Word shifts ordinary 75) * meanSites ≤ ∑ w, f.count w

theorem singleTaskCount_le (f : Family) (hf : CoversMean f) :
    singleTaskCount ≤ Fintype.card f.Input := by
  simpa only [CoversMean, card_words, singleTaskCount, AlignedSites.card_inputs] using hf

theorem count_pairs (f g : Family) (hf : CoversMean f) (hg : CoversMean g) :
    2 ^ 15927 < Fintype.card (f.Input × g.Input) := by
  rw [Fintype.card_prod]
  have prod := Nat.mul_le_mul (singleTaskCount_le f hf) (singleTaskCount_le g hg)
  exact count_comparisons.1.trans_le (by simpa only [pow_two] using prod)

private theorem bits_needed {last bits count : ℕ} (large : 2 ^ last < count)
    (cap : count ≤ 2 ^ bits) : last + 1 ≤ bits := by
  by_contra! h
  have hp := Nat.pow_le_pow_right (n := 2) (i := bits) (j := last) (by decide) (Nat.le_of_lt_succ h)
  exact large.not_ge (cap.trans hp)

/-- For a pair of the written aligned-site families, a fixed-length exact priced
witness needs at least 15,928 bits. Public data are the same on every input. -/
theorem fixed_length_lower (f g : Family) (hf : CoversMean f) (hg : CoversMean g)
    (separated : ∀ x, CountSeparated (f.paired g x)) (bits : ℕ)
    (encode : f.Input × g.Input → Fin (2 ^ bits)) (reader : Fin (2 ^ bits) → Reader (Fin 76))
    (correct : ∀ x, Serves (f.paired g x) (reader (encode x))) : 15928 ≤ bits := by
  apply bits_needed (count_pairs f g hf hg)
  simpa only [Fintype.card_fin] using
    pricedPacket_card_le (f.paired g) (f.paired_injective g) separated encode reader correct

theorem prefix_free_lower (f g : Family) (hf : CoversMean f) (hg : CoversMean g)
    (separated : ∀ x, CountSeparated (f.paired g x)) (bits : ℕ)
    (encode : f.Input × g.Input → List Bool) (reader : List Bool → Reader (Fin 76))
    (correct : ∀ x, Serves (f.paired g x) (reader (encode x)))
    (cap : ∀ x, (encode x).length ≤ bits)
    (prefixFree : InformationTheory.IsPrefixFree (Set.range encode)) : 15928 ≤ bits :=
  bits_needed (count_pairs f g hf hg)
    (pricedPacket_prefixFree_bound bits (f.paired g) (f.paired_injective g) separated
      encode reader correct cap prefixFree)

end CalibrationInformation.NormalBankCount
