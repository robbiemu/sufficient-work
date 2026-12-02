module

public import FixedGridQuantization.Scalar.Copies
public import FixedGridQuantization.Scalar.UniformIndices
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The matched five-channel example on signed unit-step grids with 2L+1 levels. -/

@[expose] public section

namespace FixedGridQuantization.Scalar

open Matrix

noncomputable abbrev multilevelEdge (k : ℝ) := 1/2+1/(10*k)
noncomputable abbrev multilevelCompensation (k : ℝ) := (1-2/(5*k))*multilevelEdge k
def multilevelSign (plus : Bool) : ℤ := if plus then 1 else -1

noncomputable def multilevelLeft (L : ℤ) (ε : ℝ) : Vec 5 :=
  let d := (1+ε)/3
  ![(L : ℝ)-2/5, L, d, d, d]

noncomputable def multilevelRight (L : ℤ) (plus : Bool) : Vec 5 :=
  let k : ℝ := L
  let s : ℝ := multilevelSign plus
  ![s*multilevelEdge k, -s*multilevelCompensation k, k, k, k]

/-- Any nearest tie rule on the unit-step grid agrees strictly within half a
step of a grid point, including at the endpoints. -/
theorem nearest_unit_cell {C : Codebook} {L : ℤ} (Q : Nearest C) (hC : IsSignedUniform C 1 L)
    {j : ℤ} (hj : |j| ≤ L) {x : ℝ} (hx : |x - (j : ℝ)| < 1/2) : Q.round x = j := by
  obtain ⟨r, _, he⟩ := (hC _).mp (Q.mem x)
  simp only [one_mul] at he
  have hn := Q.nearest x j ((hC _).mpr ⟨j, hj, one_mul _⟩)
  rw [← he, abs_sub_comm (j : ℝ) x] at hn
  have hlt : |(r : ℝ) - j| < 1 := by linarith only [abs_sub_le (r : ℝ) x (j : ℝ), hn, hx]
  have hint : |r-j| < 1 := by exact_mod_cast hlt
  obtain ⟨lo, hi⟩ := abs_lt.mp hint
  rw [← he, show r = j by omega]

private theorem unit_cell_neg {C : Codebook} {L : ℤ} (Q : Nearest C) (hC : IsSignedUniform C 1 L)
    {j : ℤ} (hj : |j| ≤ L) {x : ℝ} (hx : |x - (j : ℝ)| < 1/2) :
    Q.round (-x) = -Q.round x := by
  have hneg : |-x - ((-j : ℤ) : ℝ)| < 1/2 := by
    simpa only [Int.cast_neg, neg_sub_neg, abs_sub_comm] using hx
  rw [nearest_unit_cell Q hC (j := -j) (by simpa using hj) hneg,
    nearest_unit_cell Q hC hj hx, Int.cast_neg]

private theorem edge_bounds {k : ℝ} (hk : 1 ≤ k) :
    1/2 < multilevelEdge k ∧ multilevelEdge k < 1 ∧
      0 < multilevelCompensation k ∧ multilevelCompensation k < 1/2 := by
  have hkpos : 0 < k := by linarith
  have hfrac : 1/(10*k) ≤ 1/10 := (div_le_iff₀ (by positivity)).mpr (by linarith)
  have hu : 1/2 < multilevelEdge k := lt_add_of_pos_right _ (by positivity)
  have hw : 0 < multilevelCompensation k := by
    apply mul_pos _ ((by norm_num : (0:ℝ) < 1/2).trans hu)
    exact sub_pos.mpr ((div_lt_one (by positivity)).mpr (by linarith))
  have heq : multilevelCompensation k = 1/2 - 1/(10*k) - 1/(25*k^2) := by
    dsimp [multilevelCompensation, multilevelEdge]
    field_simp
    ring
  exact ⟨hu, by dsimp [multilevelEdge]; linarith only [hfrac], hw,
    by rw [heq]; linarith [show 0 < 1/(25*k^2) by positivity, show 0 < 1/(10*k) by positivity]⟩

theorem multilevel_magnitudes (L : ℤ) (i : Fin 5) :
    |multilevelRight L true i| = |multilevelRight L false i| := by
  have hs : |(multilevelSign true : ℝ)| = |(multilevelSign false : ℝ)| := by norm_num [multilevelSign]
  fin_cases i
  · change |(multilevelSign true : ℝ) * _| = |(multilevelSign false : ℝ) * _|
    rw [abs_mul, abs_mul, hs]
  · change |-(multilevelSign true : ℝ) * _| = |-(multilevelSign false : ℝ) * _|
    simp only [abs_mul, abs_neg, hs]
  all_goals rfl

theorem matched_multilevel_geometry (L : ℤ) :
    MatchedColumnGeometry (multilevelRight L true) (multilevelRight L false) :=
  matchedColumnGeometry_of_magnitudes _ _ (multilevel_magnitudes L)

/-- At the supplied factors, all nearest rules on the stated grid give the
two exact squared losses. The two factors have the prescribed absmax and the
same unrounded first-column contraction for either sign choice. -/
theorem matched_absmax_multilevel {A B : Codebook} {L : ℤ} (hL : 1 ≤ L)
    (QA : Nearest A) (QB : Nearest B) (hA : IsSignedUniform A 1 L) (hB : IsSignedUniform B 1 L)
    {ε : ℝ} (hε : 0 ≤ ε) (hhalf : ε < 1/2) (plus : Bool) :
    let a := multilevelLeft L ε
    let b := multilevelRight L plus
    HasAbsmax a L ∧ HasAbsmax b L ∧ dotProduct a b = (L : ℝ)*(1+ε) ∧
      pairedLoss QA.round QB.round a b 1 =
        if plus then 2*(L : ℝ)^2*ε^2 else 2*(L : ℝ)^2*(2+ε)^2 := by
  let k : ℝ := L
  let a := multilevelLeft L ε
  let b := multilevelRight L plus
  let s : ℤ := multilevelSign plus
  let u := multilevelEdge k
  let w := multilevelCompensation k
  let d := (1+ε)/3
  have hk : 1 ≤ k := by dsimp [k]; exact_mod_cast hL
  have hkpos : 0 < k := by linarith
  obtain ⟨hu, hu', hw, hw'⟩ := edge_bounds hk
  change 1/2 < u at hu
  change u < 1 at hu'
  change 0 < w at hw
  change w < 1/2 at hw'
  have hu0 : 0 < u := by linarith
  have hd : 0 < d := by dsimp [d]; linarith
  have hd' : d < 1/2 := by dsimp [d]; linarith
  have ha : a = ![k-2/5,k,d,d,d] := rfl
  have hb : b = ![(s:ℝ)*u, -(s:ℝ)*w, k, k, k] := rfl
  have hs : s = 1 ∨ s = -1 := by cases plus <;> simp [s, multilevelSign]
  have hL' : |L| ≤ L := (abs_of_nonneg (by omega)).le
  have h0 : |(0 : ℤ)| ≤ L := by simp; omega
  have hsL : |s| ≤ L := by rcases hs with hs' | hs' <;> simpa [hs'] using hL
  have hwk : k*w = (k-2/5)*u := by
    change k*((1-2/(5*k))*u) = _
    field_simp
  have target : dotProduct a b = k*(1+ε) := by
    rw [ha,hb]
    simp [dotProduct, Fin.sum_univ_succ, d]
    linear_combination -(s:ℝ)*hwk
  have ranges : HasAbsmax a k ∧ HasAbsmax b k := by
    refine ⟨⟨fun i ↦ ?_, 1, ?_⟩, ⟨fun i ↦ ?_, 2, ?_⟩⟩
    · rw [ha, abs_le]
      fin_cases i <;> norm_num <;> (try constructor) <;> linarith
    · rw [ha]
      exact abs_of_pos hkpos
    · rw [hb, abs_le]
      fin_cases i <;> rcases hs with h | h <;> norm_num [h] <;> (try constructor) <;> linarith
    · rw [hb]
      exact abs_of_pos hkpos
  let leftCodes : Fin 5 → ℤ := ![L,L,0,0,0]
  let rightCodes : Fin 5 → ℤ := ![s,0,L,L,L]
  have endpointCell : |k - (L : ℝ)| < 1/2 := by dsimp [k]; norm_num
  have smallCell : |d - ((0 : ℤ) : ℝ)| < 1/2 := by simpa only [Int.cast_zero, sub_zero, abs_of_pos hd] using hd'
  have signAbs : |(s : ℝ)| = 1 := by rcases hs with h | h <;> norm_num [h]
  have edgeCell : |(s : ℝ)*u - s| < 1/2 := by
    rw [show (s : ℝ)*u-s = s*(u-1) by ring, abs_mul, signAbs, one_mul, abs_lt]
    constructor <;> linarith only [hu, hu']
  have compCell : |-(s : ℝ)*w - ((0 : ℤ) : ℝ)| < 1/2 := by
    simpa only [Int.cast_zero, sub_zero, abs_mul, abs_neg, signAbs, one_mul, abs_of_pos hw] using hw'
  have leftCells (i : Fin 5) : |leftCodes i| ≤ L ∧ |a i - (leftCodes i : ℝ)| < 1/2 := by
    rw [ha]
    fin_cases i
    · refine ⟨hL', ?_⟩
      change |k-2/5-k| < 1/2
      norm_num
    · exact ⟨hL', endpointCell⟩
    all_goals exact ⟨h0, smallCell⟩
  have rightCells (i : Fin 5) : |rightCodes i| ≤ L ∧ |b i - (rightCodes i : ℝ)| < 1/2 := by
    rw [hb]
    fin_cases i
    · exact ⟨hsL, edgeCell⟩
    · exact ⟨h0, compCell⟩
    all_goals exact ⟨hL', endpointCell⟩
  have leftRound (i : Fin 5) : QA.round (a i) = leftCodes i :=
    nearest_unit_cell QA hA (leftCells i).1 (leftCells i).2
  have rightRound (i : Fin 5) : QB.round (b i) = rightCodes i :=
    nearest_unit_cell QB hB (rightCells i).1 (rightCells i).2
  have hneg (i : Fin 5) : QB.round (-(b i)) = -QB.round (b i) :=
    unit_cell_neg QB hB (rightCells i).1 (rightCells i).2
  have rounded : dotProduct (QA.round ∘ a) (QB.round ∘ b) = k*(s:ℝ) := by
    simp [dotProduct, leftRound, rightRound, leftCodes, rightCodes, Fin.sum_univ_succ, k]
  refine ⟨ranges.1, ranges.2, target, ?_⟩
  change pairedLoss QA.round QB.round a b 1 = _
  rw [pairedLoss_eq QA.round QB.round a b 1 (by simpa using hneg)]
  simp only [inv_one, Units.val_one, vecMul_one, one_mulVec, target, rounded]
  cases plus <;> dsimp [s, multilevelSign, k] <;> ring

end FixedGridQuantization.Scalar
