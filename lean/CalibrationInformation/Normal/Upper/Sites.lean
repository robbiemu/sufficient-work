module

public import CalibrationInformation.Normal.Upper.Numerics
public import Mathlib.Data.Int.Interval
import Mathlib.Tactic.Ring

/-! At fixed gains, align the baseline to its one allowed residue modulo 256.
The integer interval of aligned sites fits into the word's rational mass. -/

@[expose] public section

namespace CalibrationInformation.Normal.Upper

open Finset

def residue (t : Bool) (s : ℕ) (w : Digits) : ℤ :=
  (∑ k, decodedSquares false t k)-gainSum t s w

theorem residue_grid {t : Bool} {x : Batch} (hx : Consistent t x) (s : ℕ) (w : Digits)
    (hg : (∑ i, gain t x i) = gainSum t s w) : 256 ∣ (snapshot t x).1 - residue t s w := by
  convert total_baseline_grid t hx using 1
  unfold snapshot residue
  rw [← hg]
  simp only [gain,sum_sub_distrib]
  ring

/-- The first and last integer indices for a grid of spacing 256, given
bounds on the negative and positive scaled baseline. -/
def aligned (negative positive off : ℤ) : Finset ℤ :=
  Icc (-((1024*off+negative)/tick)) ((positive-1024*off)/tick)

theorem aligned_mem {z negative positive off : ℤ}
    (hlo : -negative ≤ 1024*(off+256*z)) (hhi : 1024*(off+256*z) ≤ positive) :
    z ∈ aligned negative positive off := by
  unfold aligned
  rw [mem_Icc]
  norm_num [tick] at *
  omega

theorem aligned_card (negative positive off : ℤ) (hm : 0 ≤ tick+positive+negative) :
    tick*((aligned negative positive off).card : ℤ) ≤ tick+positive+negative := by
  rw [aligned, Int.card_Icc]
  norm_num [tick] at *
  omega

def sites (t : Bool) (b : Bin) (s : ℕ) (w : Digits) : Finset ℤ :=
  aligned ((selected false t b).atWord s w) ((selected true t b).atWord s w) (residue t s w)

def wordBook (t : Bool) (b : Bin) (s : ℕ) (w : Digits) : Finset Snapshot :=
  (sites t b s w).image fun j ↦ (residue t s w+256*j,gainVector t s w)

theorem fits_word {t : Bool} {x : Batch} (hx : Consistent t x) (π : Equiv.Perm Tile)
    (b : Bin) (s : ℕ) (w : Digits) (hw : gain t x ∘ π = gainVector t s w)
    (hp : privateFloor t (face b) w ≤ (∑ i, privateGain t x i) ∧
      (∑ i, privateGain t x i) ≤ privateHigh t (face b) w) :
    relabel (snapshot t x) π ∈ wordBook t b s w := by
  have hg : (∑ i, gain t x i) = gainSum t s w := by
    calc
      _ = ∑ i, (gain t x ∘ π) i := (Equiv.sum_comp π (gain t x)).symm
      _ = _ := by rw [hw,gain_sum]
  obtain ⟨lo,hi⟩ := selected_bounds hx b s w hg hp
  obtain ⟨j,hj⟩ := residue_grid hx s w hg
  have eqn : residue t s w+256*j = (snapshot t x).1 := by omega
  refine mem_image.mpr ⟨j,?_,Prod.ext eqn hw.symm⟩
  exact aligned_mem (eqn ▸ lo) (eqn ▸ hi)

theorem word_card (t : Bool) (b : Bin) {s : ℕ} (hl : left b ≤ s) (hr : s ≤ right b)
    (w : Digits) :
    tick*((wordBook t b s w).card : ℤ) ≤ (allocation t b).atWord s w := by
  have mass := (nonnegative_bins t b).trans (least_mass_le t b hl hr w)
  unfold allocation at mass ⊢
  rw [combined_mass] at mass ⊢
  exact (mul_le_mul_of_nonneg_left (Int.ofNat_le.mpr card_image_le) (by decide : 0 ≤ tick)).trans
    (aligned_card _ _ (residue t s w) mass)

/-- The block between consecutive cumulative floors has room for every
aligned site, for any preceding integer mass measured in units of 1/tick. -/
theorem prefix_room (t : Bool) (b : Bin) {s : ℕ} (hl : left b ≤ s) (hr : s ≤ right b)
    (w : Digits) (earlier : ℤ) :
    ((wordBook t b s w).card : ℤ) ≤
      (earlier+(allocation t b).atWord s w)/tick-earlier/tick := by
  have h := word_card t b hl hr w
  norm_num [tick] at h ⊢
  omega

end CalibrationInformation.Normal.Upper
