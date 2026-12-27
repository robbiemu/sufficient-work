module

public import CalibrationInformation.CountSeparation
public import Mathlib.Data.Rat.Floor
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! The public spread controls every subset's deviation from count times mean.
The strict half-mean gap makes nearest-integer decoding unambiguous. -/

@[expose] public section

namespace CalibrationInformation.Value

open Finset

variable {n : ℕ}

def mean (z : Fin n → ℚ) : ℚ := (∑ i, z i) / n

/-- A containing interval may replace the actual minimum and maximum. -/
def SpreadGap (z : Fin n → ℚ) : Prop :=
  ∃ lo width : ℚ, 0 ≤ width ∧ (∀ i, lo ≤ z i ∧ z i ≤ lo + width) ∧
    (n : ℚ) / 4 * width < mean z / 2

def PublicBounds (z : Fin n → ℚ) : Prop :=
  ∃ lo : ℚ, 80192465 ≤ lo ∧ ∀ i, lo ≤ z i ∧ z i ≤ lo + 1277318

private theorem sum_bounds (z : Fin n → ℚ) (lo width : ℚ)
    (bounds : ∀ i, lo ≤ z i ∧ z i ≤ lo + width) (s : Finset (Fin n)) :
    (s.card : ℚ) * lo ≤ ∑ i ∈ s, z i ∧ ∑ i ∈ s, z i ≤ (s.card : ℚ) * (lo + width) := by
  constructor
  · simpa only [nsmul_eq_mul] using card_nsmul_le_sum s z lo (fun i _ ↦ (bounds i).1)
  · simpa only [nsmul_eq_mul] using sum_le_card_nsmul s z (lo + width) (fun i _ ↦ (bounds i).2)

theorem spreadGap_of_publicBounds (hn : 0 < n) (hsize : n ≤ 76) {z : Fin n → ℚ}
    (h : PublicBounds z) : SpreadGap z := by
  obtain ⟨lo, hlo, bounds⟩ := h
  have hn' : (0 : ℚ) < n := by exact_mod_cast hn
  have hsize' : (n : ℚ) ≤ 76 := by exact_mod_cast hsize
  have hmean : lo ≤ mean z := by
    apply (le_div_iff₀ hn').mpr
    simpa only [card_univ, Fintype.card_fin, mul_comm lo] using (sum_bounds z _ _ bounds univ).1
  exact ⟨lo, 1277318, by decide, bounds, by linarith⟩

/-- Split the total into the mask and its complement. Their cross-multiplied
deviation is at most the product of the two cardinalities times the width. -/
theorem subset_deviation (hn : 0 < n) (z : Fin n → ℚ) (lo width : ℚ)
    (hw : 0 ≤ width) (bounds : ∀ i, lo ≤ z i ∧ z i ≤ lo + width) (s : Finset (Fin n)) :
    |(∑ i ∈ s, z i) - s.card * mean z| ≤ (n : ℚ) / 4 * width := by
  let k : ℚ := s.card
  let c : ℚ := sᶜ.card
  let inside := ∑ i ∈ s, z i
  let outside := ∑ i ∈ sᶜ, z i
  have hk : 0 ≤ k := Nat.cast_nonneg _
  have hc : 0 ≤ c := Nat.cast_nonneg _
  have hn' : (0 : ℚ) < n := by exact_mod_cast hn
  have hcards : k + c = n := by
    dsimp only [k, c]
    exact_mod_cast (s.card_add_card_compl.trans (Fintype.card_fin n))
  have htotal : inside + outside = ∑ i, z i := s.sum_add_sum_compl z
  obtain ⟨hinLo, hinHi⟩ : k * lo ≤ inside ∧ inside ≤ k * (lo + width) :=
    sum_bounds z lo width bounds s
  obtain ⟨houtLo, houtHi⟩ : c * lo ≤ outside ∧ outside ≤ c * (lo + width) :=
    sum_bounds z lo width bounds sᶜ
  have hcross : |c * inside - k * outside| ≤ k * c * width := by
    apply abs_le.mpr
    constructor
    · linarith only [mul_le_mul_of_nonneg_left hinLo hc, mul_le_mul_of_nonneg_left houtHi hk]
    · linarith only [mul_le_mul_of_nonneg_left hinHi hc, mul_le_mul_of_nonneg_left houtLo hk]
  have hid : (inside - k * mean z) * n = c * inside - k * outside := by
    calc
      _ = inside * n - k * (inside + outside) := by rw [mean, ← htotal]; field_simp
      _ = _ := by rw [← hcards]; ring
  have hquad : 4 * k * c ≤ (n : ℚ) ^ 2 := by rw [← hcards]; nlinarith only [sq_nonneg (k - c)]
  apply (le_of_mul_le_mul_right · hn')
  calc
    |inside - k * mean z| * n = |c * inside - k * outside| := by rw [← hid, abs_mul, abs_of_pos hn']
    _ ≤ k * c * width := hcross
    _ ≤ ((n : ℚ) / 4 * width) * n := by linarith only [mul_le_mul_of_nonneg_right hquad hw]

theorem SpreadGap.normalized (hn : 0 < n) {z : Fin n → ℚ} (gap : SpreadGap z)
    (s : Finset (Fin n)) :
    (s.card : ℚ) - 1 / 2 < (∑ i ∈ s, z i) / mean z ∧
      (∑ i ∈ s, z i) / mean z < (s.card : ℚ) + 1 / 2 := by
  obtain ⟨lo, width, hw, bounds, hgap⟩ := gap
  have hmean : 0 < mean z := by
    have hnonneg : 0 ≤ (n : ℚ) / 4 * width := by positivity
    linarith
  obtain ⟨lower, upper⟩ := abs_lt.mp ((subset_deviation hn z lo width hw bounds s).trans_lt hgap)
  exact ⟨(lt_div_iff₀ hmean).mpr (by linarith), (div_lt_iff₀ hmean).mpr (by linarith)⟩

theorem SpreadGap.rounds (hn : 0 < n) {z : Fin n → ℚ} (gap : SpreadGap z)
    (s : Finset (Fin n)) : round ((∑ i ∈ s, z i) / mean z) = s.card := by
  obtain ⟨lower, upper⟩ := gap.normalized hn s
  apply round_eq_iff.mpr
  simpa only [Set.mem_Ico, Int.cast_natCast] using And.intro lower.le upper

theorem SpreadGap.sum_lt (hn : 0 < n) {z : Fin n → ℚ} (gap : SpreadGap z)
    {s t : Finset (Fin n)} (h : s.card < t.card) : ∑ i ∈ s, z i < ∑ i ∈ t, z i := by
  have hk : (s.card : ℚ) + 1 ≤ t.card := by exact_mod_cast h
  have hdiv : (∑ i ∈ s, z i) / mean z < (∑ i ∈ t, z i) / mean z := by
    linarith only [(gap.normalized hn s).2, (gap.normalized hn t).1, hk]
  obtain ⟨_, width, hw, _, hgap⟩ := gap
  have hnonneg : 0 ≤ (n : ℚ) / 4 * width := by positivity
  exact (div_lt_div_iff_of_pos_right (by linarith : 0 < mean z)).mp hdiv

/-- The two values at the empty and full masks determine the mean first gain. -/
def meanGain (d : Table (Fin n)) : ℚ := (d.first ∅ - d.first univ) / n

structure CountRecovery (d : Table (Fin n)) : Prop where
  separated : CountSeparated d
  rounds : ∀ s, round ((d.first ∅ - d.first s) / meanGain d) = s.card

theorem countRecovery_of_spread (hn : 0 < n) (f b : ℚ) (gain price : Fin n → ℚ)
    (hg : SpreadGap gain) (hp : SpreadGap price) :
    CountRecovery (Table.ofGainPrice f b gain price) := by
  constructor
  · intro s t h
    simp only [Table.second, Table.first, Table.ofGainPrice_losses, ofLex_toLex]
    exact ⟨by linarith only [hp.sum_lt hn h], by linarith only [hg.sum_lt hn h]⟩
  · intro s
    simpa [meanGain, mean, Table.first, Table.ofGainPrice_losses] using hg.rounds hn s

theorem countRecovery_of_publicBounds (hn : 0 < n) (hsize : n ≤ 76) (f b : ℚ)
    (gain price : Fin n → ℚ) (hg : PublicBounds gain) (hp : PublicBounds price) :
    CountRecovery (Table.ofGainPrice f b gain price) :=
  countRecovery_of_spread hn f b gain price (spreadGap_of_publicBounds hn hsize hg)
    (spreadGap_of_publicBounds hn hsize hp)

end CalibrationInformation.Value
