module

public import CalibrationInformation.Normal.Lower.Jumps
public import CalibrationInformation.Normal.Lower.WordMean

/-! At an endpoint there are two private fields outside the free allocation.
Their low-end coefficients vanish and their high-end contribution costs less
than 14 per repeated row. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset
open scoped BigOperators

def reserveScore (c : Vector) (v : Selection) : ℚ :=
  c 0*(91/(52*4096))*(v.signed (0,3) : ℚ) + c 1*(91/(52*4096))*(v.signed (1,3) : ℚ)

theorem point_split (c : Vector) (v : Tile → Selection) (i : Tile) :
    dot c (privateMean (fun i j k ↦ (v i).signed (j,k)) i) =
      freeScore c (v i)+reserveScore c (v i) := by
  let weight (p : InputField) : ℚ := (fieldWeight p.2 : ℚ)/(52*4096)
  have split : ∀ p : InputField, weight p = freeFactor p +
      (if p = (0,3) then 91/(52*4096) else 0) + (if p = (1,3) then 91/(52*4096) else 0) := by
    unfold weight
    decide +kernel
  calc
    _ = ∑ p : InputField, c p.1*weight p*((v i).signed p : ℚ) := by
      rw [Fintype.sum_prod_type]
      unfold dot privateMean
      apply sum_congr rfl
      intro j _
      simp only [div_eq_mul_inv,sum_mul,mul_sum,weight]
      exact sum_congr rfl (fun k _ ↦ by ring)
    _ = _ := by
      simp only [split,mul_add,add_mul,sum_add_distrib,mul_ite,ite_mul,mul_zero,zero_mul,
        sum_ite_eq',mem_univ,↓reduceIte]
      unfold freeScore reserveScore
      ring

theorem eval_split (c : Vector) (w : Word) {v : Vector} {u : HighCol → Shared}
    (hu : Rounded w.1 v u) (o : Order) :
    linearEval c (chosenOrigin w hu o) = freeTerm c o w u +
      tileMean (fun i ↦ reserveScore c (selections o w u i)) := by
  unfold linearEval chosenOrigin
  simp_rw [point_split,tileMean_add]
  rfl

private theorem small_reserve {x : ℚ} {v : Vector} (h : Fits x v) (s : Selection) :
    |reserveScore (linear v) s| ≤ 14 := by
  have coeff (j : HighCol) (hj : j.val < 2) : |linear v j| ≤ 2*peak := by
    have a := h.2 j
    unfold linear bias
    simp only [show j.val < 3 by omega, ↓reduceIte,zero_add,abs_mul,abs_of_pos (by norm_num : (0:ℚ)<2)]
    simpa only [limit,hj,↓reduceIte] using mul_le_mul_of_nonneg_left a (by norm_num : (0:ℚ)≤2)
  have c₀ := coeff 0 (by decide)
  have c₁ := coeff 1 (by decide)
  have one (j : HighCol) (c : |linear v j| ≤ 2*peak) :
      |linear v j*(91/(52*4096))*(s.signed (j,3) : ℚ)| ≤ 2*peak*(91/(52*4096))*256 := by
    rw [abs_mul,abs_mul,abs_of_pos (by norm_num : (0:ℚ)<91/(52*4096))]
    apply mul_le_mul _ (by exact_mod_cast s.bounded (j,3)) (abs_nonneg _) (by norm_num [peak])
    exact mul_le_mul_of_nonneg_right c (by norm_num)
  unfold reserveScore
  apply (abs_add_le _ _).trans
  have h' := add_le_add (one 0 c₀) (one 1 c₁)
  exact h'.trans (by norm_num [peak])

theorem endpoint_high_linear (w : Word) {v : Vector} {u : HighCol → Shared}
    (hv : Fits (shiftValue w.1) v) (hu : Rounded w.1 v u) (o : Order) :
    freeTerm (linear v) o w u - 14 ≤ linearEval (linear v) (chosenOrigin w hu o) := by
  rw [eval_split]
  have b := (abs_le.mp (abs_tileMean _ _ (fun i ↦ small_reserve hv (selections o w u i)))).1
  linarith

theorem endpoint_low_linear (w : Word) {v : Vector} {u : HighCol → Shared}
    (zero : ∀ j : HighCol, j.val < 2 → v j = 0) (hu : Rounded w.1 v u) (o : Order) :
    linearEval (linear v) (chosenOrigin w hu o) = freeTerm (linear v) o w u := by
  rw [eval_split]
  have l₀ : linear v 0 = 0 := by simp [linear,bias,zero 0 (by decide)]
  have l₁ : linear v 1 = 0 := by norm_num [linear,bias,zero 1 (by decide)]
  simp [reserveScore,l₀,l₁,tileMean_const]

theorem endpoint_energy (t : Bool) (w : Word) {lo hi : Vector} {uLo uHi : HighCol → Shared}
    (fl : Fits (shiftValue w.1) lo) (fh : Fits (shiftValue w.1) hi)
    (zero : ∀ j : HighCol, j.val < 2 → lo j = 0)
    (hl : Rounded w.1 lo uLo) (hh : Rounded w.1 hi uHi) (a b : Order) :
    quadratic hi-quadratic lo + (freeTerm (linear hi) b w uHi - freeTerm (linear lo) a w uLo) - 23 ≤
      energy t (chosenOrigin w hh b) - energy t (chosenOrigin w hl a) := by
  let x := chosenOrigin w hl a
  let y := chosenOrigin w hh b
  have er₁ := abs_le.mp (mixed_rounding x fl hl)
  have er₂ := abs_le.mp (mixed_rounding y fh hh)
  have low : linearEval (linear lo) x = freeTerm (linear lo) a w uLo := endpoint_low_linear w zero hl a
  have high : freeTerm (linear hi) b w uHi-14 ≤ linearEval (linear hi) y := endpoint_high_linear w fh hh b
  have sx := (squares_interval x).2
  have sy := (squares_interval y).1
  have rest := (abs_le.mp (remainder_difference t x y)).1
  change _ ≤ energy t y-energy t x
  unfold energy mixed at *
  linarith [er₁.2,er₂.1]

theorem endpoint_energy_mean (t : Bool) (s : Shift) {lo hi : Vector} {uLo uHi : HighCol → Shared}
    (fl : Fits (shiftValue s) lo) (fh : Fits (shiftValue s) hi)
    (zero : ∀ j : HighCol, j.val < 2 → lo j = 0)
    (hl : Rounded s lo uLo) (hh : Rounded s hi uHi) :
    quadratic hi-quadratic lo+endpointPrivate lo hi - 27 ≤
      𝔼 q : Shape, (energy t (chosenOrigin (s,q) hh (descending (linear hi))) -
        energy t (chosenOrigin (s,q) hl (descending (negative (linear lo))))) := by
  have h := expect_le_expect (s := (univ : Finset Shape)) (fun q _ ↦
    endpoint_energy t (s,q) fl fh zero hl hh (descending (negative (linear lo))) (descending (linear hi)))
  have p := endpoints_free s lo hi fl fh hl hh
  rw [expect_sub_distrib, expect_add_distrib, Fintype.expect_const, Fintype.expect_const] at h
  linarith

end CalibrationInformation.Normal.Lower
