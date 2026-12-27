module

public import CalibrationInformation.Normal.Bank.Physical
import Mathlib.Tactic.Ring

/-! Split the exact /8 minus /7 gain into its constant, common and local
parts. The signed information is on the 32-unit grid once the constant is
removed. The /8 baseline is on the 256-unit grid after its decoded squares
are removed. -/

@[expose] public section

namespace CalibrationInformation.Normal

open Finset

theorem gain_expansion (t : Bool) (x : Batch) (i : Tile) :
    gain t x i = ∑ r, (rowCopies i r : ℤ) * ∑ c,
      (2*(q true t r c - q false t r c)*target x i r c + (q false t r c)^2 - (q true t r c)^2) := by
  unfold gain tileLoss
  rw [← sum_sub_distrib]
  apply sum_congr rfl
  intro r _
  rw [← mul_sub, ← sum_sub_distrib]
  apply congrArg (fun z : ℤ ↦ (rowCopies i r : ℤ)*z)
  apply sum_congr rfl
  intro c _
  ring

theorem rowCopies_mul (i : Tile) (r : Row) (f : Row → ℤ) (h : f 13 = 0) :
    (rowCopies i r : ℤ)*f r = (copies r : ℤ)*f r := by
  unfold rowCopies
  split_ifs with ha
  · have hr : r = 13 := Fin.ext ha.1
    rw [hr,h]
    simp
  · rfl

def diff (t : Bool) (r : Row) (c : Col) : ℤ := q true t r c - q false t r c

def knownGain (t : Bool) : ℤ :=
  ∑ r, (copies r : ℤ) * ∑ c, ((q false t r c)^2 - (q true t r c)^2)

/-- Weights from all output rows are combined before applying cell extrema. -/
def commonCoeff (t : Bool) (c : Col) (p : Common) : ℤ :=
  ∑ r, (copies r : ℤ) * (2*diff t r c) * wCommon r p

def privateCoeff (t : Bool) (c : Col) (f : Field) : ℤ :=
  ∑ r, (copies r : ℤ) * (2*diff t r c) * wPrivate r f

def commonGain (t : Bool) (x : Batch) : ℤ :=
  ∑ c, ∑ p, commonCoeff t c p * x c (commonAddr p)

def privateGain (t : Bool) (x : Batch) (i : Tile) : ℤ :=
  ∑ c, ∑ f, privateCoeff t c f * x c (fieldAddr i f)

private theorem weighted_dot {I J K : Type*} [Fintype I] [Fintype J] [Fintype K]
    (m : I → ℤ) (d : I → J → ℤ) (w : I → K → ℤ) (x : J → K → ℤ) :
    (∑ i, m i * ∑ j, d i j * ∑ k, w i k * x j k) =
    ∑ j, ∑ k, (∑ i, m i*d i j*w i k) * x j k := by
  simp only [mul_sum,sum_mul]
  rw [sum_comm]
  apply sum_congr rfl
  intro j _
  rw [sum_comm]
  apply sum_congr rfl
  intro k _
  apply sum_congr rfl
  intro i _
  ring

theorem gain_decomposition (t : Bool) (x : Batch) (i : Tile) :
    gain t x i = knownGain t + commonGain t x + privateGain t x i := by
  let entry (r : Row) (c : Col) :=
    2 * diff t r c * target x i r c + (q false t r c)^2 - (q true t r c)^2
  have offset : (∑ c, entry 13 c) = 0 := by simp [entry, diff, offset_decoded_zero]
  have unfoldEntry (r : Row) (c : Col) : entry r c =
      (q false t r c)^2 - (q true t r c)^2 +
      (2*diff t r c)*commonProduct x r c + (2*diff t r c)*privateProduct x i r c := by
    simp only [entry, target]
    ring
  rw [gain_expansion]
  change (∑ r, (rowCopies i r : ℤ) * ∑ c, entry r c) = _
  simp_rw [rowCopies_mul i _ (fun r ↦ ∑ c, entry r c) offset, unfoldEntry]
  simp only [sum_add_distrib, mul_add, knownGain, commonProduct, privateProduct,
    commonGain, privateGain, commonCoeff, privateCoeff, weighted_dot]

theorem mask_loss_eq (t : Bool) (x : Batch) (s : Finset Tile) :
    maskLoss t x s = (∑ i, tileLoss false t x i) - ∑ i ∈ s, gain t x i := by
  unfold maskLoss
  calc
    _ = ∑ i, (tileLoss false t x i - if i ∈ s then gain t x i else 0) := by
      apply sum_congr rfl
      intro i _
      by_cases h : i ∈ s <;> simp [h,gain]
    _ = _ := by rw [sum_sub_distrib, sum_ite_mem, univ_inter]

theorem allowed_even {z : ℤ} (h : Allowed z) : 2 ∣ z := by
  rcases h with rfl | ⟨e,f,h⟩
  · exact dvd_zero _
  · have hm : magnitude e f = 2 * ((128+f.val)*2^e.val) := by unfold magnitude; rw [pow_succ]; ring
    rcases Int.natAbs_eq z with hs | hs <;> omega

private theorem product_grid {w a : ℤ} (hw : 8 ∣ w) (ha : 2 ∣ a) : 16 ∣ w*a := by
  obtain ⟨w,rfl⟩ := hw
  obtain ⟨a,rfl⟩ := ha
  exact ⟨w*a, by ring⟩

theorem target_grid (t : Bool) {x : Batch} (h : Consistent t x) (i : Tile) (r : Row) (c : Col) :
    16 ∣ target x i r c := by
  apply dvd_add
  · apply dvd_sum
    intro p _
    exact product_grid (eight_dvd_wCommon _ _) (allowed_even (h.1 _ _))
  · apply dvd_sum
    intro f _
    exact product_grid (eight_dvd_wPrivate _ _) (allowed_even (h.1 _ _))

theorem gain_grid (t : Bool) {x : Batch} (h : Consistent t x) (i : Tile) :
    32 ∣ gain t x i - knownGain t := by
  let tailEntry (r : Row) (c : Col) := (q false t r c)^2 - (q true t r c)^2
  have offset : (∑ c, tailEntry 13 c) = 0 := by simp [tailEntry, offset_decoded_zero]
  have hk : knownGain t = ∑ r, (rowCopies i r : ℤ)*∑ c, tailEntry r c := by
    unfold knownGain
    apply sum_congr rfl
    intro r _
    exact (rowCopies_mul i r (fun j ↦ ∑ c, tailEntry j c) offset).symm
  rw [gain_expansion,hk,← sum_sub_distrib]
  apply dvd_sum
  intro r _
  rw [← mul_sub, ← sum_sub_distrib]
  apply dvd_mul_of_dvd_right
  apply dvd_sum
  intro c _
  obtain ⟨y,hy⟩ := target_grid t h i r c
  exact ⟨(q true t r c-q false t r c)*y, by rw [hy]; unfold tailEntry; ring⟩

def decodedSquares (seven t : Bool) (i : Tile) : ℤ :=
  ∑ r, (rowCopies i r : ℤ) * ∑ c, (q seven t r c)^2

theorem baseline_grid (t : Bool) {x : Batch} (h : Consistent t x) (i : Tile) :
    256 ∣ tileLoss false t x i - decodedSquares false t i := by
  unfold tileLoss decodedSquares
  rw [← sum_sub_distrib]
  apply dvd_sum
  intro r _
  rw [← mul_sub, ← sum_sub_distrib]
  apply dvd_mul_of_dvd_right
  apply dvd_sum
  intro c _
  obtain ⟨y,hy⟩ := target_grid t h i r c
  obtain ⟨b,hb⟩ := q8_multiple_eight t r c
  exact ⟨y^2-y*b, by rw [hy,hb]; ring⟩

theorem total_baseline_grid (t : Bool) {x : Batch} (h : Consistent t x) :
    256 ∣ (∑ i, tileLoss false t x i) - ∑ i, decodedSquares false t i := by
  rw [← sum_sub_distrib]
  exact dvd_sum (fun i _ ↦ baseline_grid t h i)

end CalibrationInformation.Normal
