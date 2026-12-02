module

public import GaugeFloors.Atlas.Data
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum.RealSqrt

/-! A rational Farkas certificate for each rounding condition on every closed cell.
An upper bound on each coefficient of a site comparison gives a valid relaxed half-space
because m,d are nonnegative. A positive combination of relaxed half-spaces proves a lower
bound on the desired entry margin. The comparisons use exact rational enclosures. -/

@[expose] public section

namespace GaugeFloors.Atlas

open Real Matrix FixedGridQuantization

private theorem sqrt2_lo : (14142135623/10000000000 : ℝ) ≤ √2 :=
  Real.le_sqrt_of_sq_le (by norm_num)

private theorem sqrt2_hi : √2 ≤ (14142135624/10000000000 : ℝ) :=
  (Real.sqrt_le_left (by norm_num)).mpr (by norm_num)

private theorem sqrt5_lo : (22360679774/10000000000 : ℝ) ≤ √5 :=
  Real.le_sqrt_of_sq_le (by norm_num)

private theorem sqrt5_hi : √5 ≤ (22360679775/10000000000 : ℝ) :=
  (Real.sqrt_le_left (by norm_num)).mpr (by norm_num)

private theorem sqrt10_lo : (31622776601/10000000000 : ℝ) ≤ √10 :=
  Real.le_sqrt_of_sq_le (by norm_num)

private theorem sqrt10_hi : √10 ≤ (31622776602/10000000000 : ℝ) :=
  (Real.sqrt_le_left (by norm_num)).mpr (by norm_num)


local macro "enclose" : tactic =>
  `(tactic| (norm_num [majorValue, minorValue, profile] <;>
    linarith only [sqrt2_lo, sqrt2_hi, sqrt5_lo, sqrt5_hi, sqrt10_lo, sqrt10_hi]))

private theorem cell_upper {m d A B c : ℝ} {i : Row} (hc : OnReducedCell m d (profile i))
    (j : Row) (hm : 0 ≤ m) (hd : 0 ≤ d)
    (ha : 2*(majorValue i - majorValue j) ≤ A) (hb : 2*(minorValue i - minorValue j) ≤ B)
    (he : ((profile j).1 : ℝ) - (profile i).1 = c) : 0 ≤ A*m + B*d + c := by
  linarith only [cell_halfspace hc j, mul_le_mul_of_nonneg_right ha hm,
    mul_le_mul_of_nonneg_right hb hd, he]

private theorem margin {m d a b A B c : ℝ} (hm : 0 ≤ m) (hd : 0 ≤ d)
    (ha : a ≤ A) (hb : b ≤ B) (h : 0 ≤ a*m + b*d + c) : 0 ≤ A*m + B*d + c := by
  linarith only [h, mul_le_mul_of_nonneg_right ha hm, mul_le_mul_of_nonneg_right hb hd]

/-- Appendix A leaves a gap of at least 1/10 to either rounding threshold. -/
inductive EntryMargin (x : ℝ) : ℝ → Prop where
  | neg (h : x ≤ -(3/5)) : EntryMargin x (-1)
  | zero (lo : -(2/5) ≤ x) (hi : x ≤ 2/5) : EntryMargin x 0
  | pos (h : 3/5 ≤ x) : EntryMargin x 1

theorem EntryMargin.round_eq {x c : ℝ} (h : EntryMargin x c) : ternary x = c := by
  cases h with
  | neg h => exact (ternary_eq_neg_one_iff _).mpr (by linarith)
  | zero lo hi => exact (ternary_eq_zero_iff _).mpr ⟨by linarith, by linarith⟩
  | pos h => exact (ternary_eq_one_iff _).mpr (by linarith)

theorem left_margin (i : Row) (u v : Fin 2) :
    EntryMargin (left i u v) (roundMatrix (left i) u v) := by
  cases i <;> fin_cases u <;> fin_cases v <;> norm_num [left, ternary] <;>
    first | exact .zero (by norm_num) (by norm_num) | exact .pos (by norm_num) | exact .neg (by norm_num)

private theorem round_p0_0 {m d : ℝ} (hd : 0 ≤ d) (ho : d ≤ m)
    (hc : OnReducedCell m d (profile .p0_0)) :
    ∀ u v, EntryMargin (right .p0_0 m d u v) (rightCode .p0_0 u v) := by
  have hm := hd.trans ho
  have ord := sub_nonneg.mpr ho
  have unit : (0 : ℝ) ≤ 1 := by norm_num
  have hp1_0 : 0 ≤ (-2)*m + (0)*d + (1) :=
    cell_upper hc .p1_0 hm hd (by enclose) (by enclose) (by enclose)
  have e0lo : 0 ≤ (1/2)*m + (0)*d + (2/5) := by
    apply margin (a := (1/2)) (b := (0)) hm hd (by enclose) (by enclose)
    linear_combination (1/2) * ord + (1/2) * hd + (2/5) * unit
  have e0hi : 0 ≤ (-1/2)*m + (0)*d + (2/5) := by
    apply margin (a := (-1/2)) (b := (0)) hm hd (by enclose) (by enclose)
    linear_combination (3/20) * unit + (1/4) * hp1_0
  have e1lo : 0 ≤ (0)*m + (0)*d + (2/5) := by
    apply margin (a := (0)) (b := (0)) hm hd (by enclose) (by enclose)
    linear_combination (2/5) * unit
  have e3lo : 0 ≤ (0)*m + (1/2)*d + (2/5) := by
    apply margin (a := (0)) (b := (1/2)) hm hd (by enclose) (by enclose)
    linear_combination (1/2) * hd + (2/5) * unit
  have e3hi : 0 ≤ (0)*m + (-1/2)*d + (2/5) := by
    apply margin (a := (0)) (b := (-1/2)) hm hd (by enclose) (by enclose)
    linear_combination (1/2) * ord + (3/20) * unit + (1/4) * hp1_0
  intro u v
  fin_cases u <;> fin_cases v
  · change EntryMargin ((1/2)*m) (0)
    apply EntryMargin.zero <;> linarith only [e0lo, e0hi]
  · change EntryMargin (0) (0)
    apply EntryMargin.zero <;> linarith only [e1lo]
  · change EntryMargin (0) (0)
    apply EntryMargin.zero <;> linarith only [e1lo]
  · change EntryMargin ((1/2)*d) (0)
    apply EntryMargin.zero <;> linarith only [e3lo, e3hi]

private theorem round_p1_0 {m d : ℝ} (hd : 0 ≤ d) (ho : d ≤ m)
    (hc : OnReducedCell m d (profile .p1_0)) :
    ∀ u v, EntryMargin (right .p1_0 m d u v) (rightCode .p1_0 u v) := by
  have hm := hd.trans ho
  have unit : (0 : ℝ) ≤ 1 := by norm_num
  have hp0_0 : 0 ≤ (2)*m + (0)*d + (-1) :=
    cell_upper hc .p0_0 hm hd (by enclose) (by enclose) (by enclose)
  have hp2_1 : 0 ≤ (0)*m + (-2)*d + (1) :=
    cell_upper hc .p2_1 hm hd (by enclose) (by enclose) (by enclose)
  have e0 : 0 ≤ (4/3)*m + (0)*d + (-3/5) := by
    apply margin (a := (4/3)) (b := (0)) hm hd (by enclose) (by enclose)
    linear_combination (1/15) * unit + (2/3) * hp0_0
  have e1lo : 0 ≤ (0)*m + (0)*d + (2/5) := by
    apply margin (a := (0)) (b := (0)) hm hd (by enclose) (by enclose)
    linear_combination (2/5) * unit
  have e3lo : 0 ≤ (0)*m + (2/3)*d + (2/5) := by
    apply margin (a := (0)) (b := (2/3)) hm hd (by enclose) (by enclose)
    linear_combination (2/3) * hd + (2/5) * unit
  have e3hi : 0 ≤ (0)*m + (-2/3)*d + (2/5) := by
    apply margin (a := (0)) (b := (-2/3)) hm hd (by enclose) (by enclose)
    linear_combination (1/15) * unit + (1/3) * hp2_1
  intro u v
  fin_cases u <;> fin_cases v
  · change EntryMargin ((4/3)*m) (1)
    apply EntryMargin.pos; linarith only [e0]
  · change EntryMargin (0) (0)
    apply EntryMargin.zero <;> linarith only [e1lo]
  · change EntryMargin (0) (0)
    apply EntryMargin.zero <;> linarith only [e1lo]
  · change EntryMargin ((2/3)*d) (0)
    apply EntryMargin.zero <;> linarith only [e3lo, e3hi]

private theorem round_p2_0 {m d : ℝ} (hd : 0 ≤ d) (ho : d ≤ m)
    (hc : OnReducedCell m d (profile .p2_0)) :
    ∀ u v, EntryMargin (right .p2_0 m d u v) (rightCode .p2_0 u v) := by
  have hm := hd.trans ho
  have ord := sub_nonneg.mpr ho
  have unit : (0 : ℝ) ≤ 1 := by norm_num
  have hp0_0 : 0 ≤ (5657/2000)*m + (0)*d + (-2) :=
    cell_upper hc .p0_0 hm hd (by enclose) (by enclose) (by enclose)
  have hp1_0 : 0 ≤ (1657/2000)*m + (0)*d + (-1) :=
    cell_upper hc .p1_0 hm hd (by enclose) (by enclose) (by enclose)
  have hp2_1 : 0 ≤ (1657/2000)*m + (-2)*d + (0) :=
    cell_upper hc .p2_1 hm hd (by enclose) (by enclose) (by enclose)
  have hp3_1 : 0 ≤ (-1019/2500)*m + (-309/250)*d + (1) :=
    cell_upper hc .p3_1 hm hd (by enclose) (by enclose) (by enclose)
  have e0 : 0 ≤ (√2/2)*m + (0)*d + (-3/5) := by
    apply margin (a := (7071/10000)) (b := (0)) hm hd (by enclose) (by enclose)
    linear_combination (140/781) * hp0_0 + (943/3905) * hp1_0
  have e2lo : 0 ≤ (0)*m + (-√2/2)*d + (2/5) := by
    apply margin (a := (0)) (b := (-442/625)) hm hd (by enclose) (by enclose)
    linear_combination (187219/1464375) * ord + (2488/58575) * hp2_1 + (2/5) * hp3_1
  have e2hi : 0 ≤ (0)*m + (√2/2)*d + (2/5) := by
    apply margin (a := (0)) (b := (7071/10000)) hm hd (by enclose) (by enclose)
    linear_combination (7071/10000) * hd + (2/5) * unit
  intro u v
  fin_cases u <;> fin_cases v
  · change EntryMargin ((√2/2)*m) (1)
    apply EntryMargin.pos; linarith only [e0]
  · change EntryMargin ((√2/2)*m) (1)
    apply EntryMargin.pos; linarith only [e0]
  · change EntryMargin ((-√2/2)*d) (0)
    apply EntryMargin.zero <;> linarith only [e2lo, e2hi]
  · change EntryMargin ((√2/2)*d) (0)
    apply EntryMargin.zero <;> linarith only [e2hi, e2lo]

private theorem round_p2_1 {m d : ℝ} (hd : 0 ≤ d) (ho : d ≤ m)
    (hc : OnReducedCell m d (profile .p2_1)) :
    ∀ u v, EntryMargin (right .p2_1 m d u v) (rightCode .p2_1 u v) := by
  have hm := hd.trans ho
  have ord := sub_nonneg.mpr ho
  have unit : (0 : ℝ) ≤ 1 := by norm_num
  have hp0_0 : 0 ≤ (2)*m + (2)*d + (-2) :=
    cell_upper hc .p0_0 hm hd (by enclose) (by enclose) (by enclose)
  have hp1_0 : 0 ≤ (0)*m + (2)*d + (-1) :=
    cell_upper hc .p1_0 hm hd (by enclose) (by enclose) (by enclose)
  have e0 : 0 ≤ (4/3)*m + (0)*d + (-3/5) := by
    apply margin (a := (4/3)) (b := (0)) hm hd (by enclose) (by enclose)
    linear_combination (2/3) * ord + (1/15) * unit + (1/3) * hp0_0
  have e1lo : 0 ≤ (0)*m + (0)*d + (2/5) := by
    apply margin (a := (0)) (b := (0)) hm hd (by enclose) (by enclose)
    linear_combination (2/5) * unit
  have e3 : 0 ≤ (0)*m + (4/3)*d + (-3/5) := by
    apply margin (a := (0)) (b := (4/3)) hm hd (by enclose) (by enclose)
    linear_combination (1/15) * unit + (2/3) * hp1_0
  intro u v
  fin_cases u <;> fin_cases v
  · change EntryMargin ((4/3)*m) (1)
    apply EntryMargin.pos; linarith only [e0]
  · change EntryMargin (0) (0)
    apply EntryMargin.zero <;> linarith only [e1lo]
  · change EntryMargin (0) (0)
    apply EntryMargin.zero <;> linarith only [e1lo]
  · change EntryMargin ((4/3)*d) (1)
    apply EntryMargin.pos; linarith only [e3]

private theorem round_p3_1 {m d : ℝ} (hd : 0 ≤ d) (ho : d ≤ m)
    (hc : OnReducedCell m d (profile .p3_1)) :
    ∀ u v, EntryMargin (right .p3_1 m d u v) (rightCode .p3_1 u v) := by
  have hm := hd.trans ho
  have unit : (0 : ℝ) ≤ 1 := by norm_num
  have hp0_0 : 0 ≤ (32361/10000)*m + (12361/10000)*d + (-3) :=
    cell_upper hc .p0_0 hm hd (by enclose) (by enclose) (by enclose)
  have hp1_0 : 0 ≤ (12361/10000)*m + (12361/10000)*d + (-2) :=
    cell_upper hc .p1_0 hm hd (by enclose) (by enclose) (by enclose)
  have hp2_1 : 0 ≤ (12361/10000)*m + (-7639/10000)*d + (-1) :=
    cell_upper hc .p2_1 hm hd (by enclose) (by enclose) (by enclose)
  have hp4_0 : 0 ≤ (-7639/10000)*m + (12361/10000)*d + (1) :=
    cell_upper hc .p4_0 hm hd (by enclose) (by enclose) (by enclose)
  have hp4_2 : 0 ≤ (4077/10000)*m + (-15923/10000)*d + (1) :=
    cell_upper hc .p4_2 hm hd (by enclose) (by enclose) (by enclose)
  have e0 : 0 ≤ (1/2 + √5/10)*m + (-1/2 + √5/10)*d + (-3/5) := by
    apply margin (a := (1809/2500)) (b := (-691/2500)) hm hd (by enclose) (by enclose)
    linear_combination (1/20) * hp0_0 + (1817/3935) * hp2_1 + (37/3148) * hp4_0
  have e1 : 0 ≤ (√5/5)*m + (√5/5)*d + (-3/5) := by
    apply margin (a := (559/1250)) (b := (559/1250)) hm hd (by enclose) (by enclose)
    linear_combination (7637/61805) * unit + (4472/12361) * hp1_0
  have e3lo : 0 ≤ (1/2 - √5/10)*m + (-1/2 - √5/10)*d + (2/5) := by
    apply margin (a := (2763/10000)) (b := (-7237/10000)) hm hd (by enclose) (by enclose)
    linear_combination (2129/123610) * unit + (1449/24722) * hp1_0 + (1/2) * hp4_2
  have e3hi : 0 ≤ (-1/2 + √5/10)*m + (1/2 + √5/10)*d + (2/5) := by
    apply margin (a := (-691/2500)) (b := (1809/2500)) hm hd (by enclose) (by enclose)
    linear_combination (1/5) * hd + (243/3935) * hp2_1 + (1817/3935) * hp4_0
  intro u v
  fin_cases u <;> fin_cases v
  · change EntryMargin ((1/2 + √5/10)*m + (-1/2 + √5/10)*d) (1)
    apply EntryMargin.pos; linarith only [e0]
  · change EntryMargin ((√5/5)*m + (√5/5)*d) (1)
    apply EntryMargin.pos; linarith only [e1]
  · change EntryMargin ((√5/5)*m + (√5/5)*d) (1)
    apply EntryMargin.pos; linarith only [e1]
  · change EntryMargin ((1/2 - √5/10)*m + (-1/2 - √5/10)*d) (0)
    apply EntryMargin.zero <;> linarith only [e3lo, e3hi]

private theorem round_p4_0 {m d : ℝ} (hd : 0 ≤ d) (ho : d ≤ m)
    (hc : OnReducedCell m d (profile .p4_0)) :
    ∀ u v, EntryMargin (right .p4_0 m d u v) (rightCode .p4_0 u v) := by
  have hm := hd.trans ho
  have ord := sub_nonneg.mpr ho
  have hp1_0 : 0 ≤ (2)*m + (0)*d + (-3) :=
    cell_upper hc .p1_0 hm hd (by enclose) (by enclose) (by enclose)
  have hp2_1 : 0 ≤ (2)*m + (-2)*d + (-2) :=
    cell_upper hc .p2_1 hm hd (by enclose) (by enclose) (by enclose)
  have hp3_1 : 0 ≤ (191/250)*m + (-309/250)*d + (-1) :=
    cell_upper hc .p3_1 hm hd (by enclose) (by enclose) (by enclose)
  have e0 : 0 ≤ (1/2)*m + (1/2)*d + (-3/5) := by
    apply margin (a := (1/2)) (b := (1/2)) hm hd (by enclose) (by enclose)
    linear_combination (1/10) * ord + (3/5) * hd + (1/5) * hp1_0
  have e1 : 0 ≤ (1/2)*m + (-1/2)*d + (-3/5) := by
    apply margin (a := (1/2)) (b := (-1/2)) hm hd (by enclose) (by enclose)
    linear_combination (1/5) * hd + (26/295) * hp2_1 + (25/59) * hp3_1
  intro u v
  fin_cases u <;> fin_cases v
  · change EntryMargin ((1/2)*m + (1/2)*d) (1)
    apply EntryMargin.pos; linarith only [e0]
  · change EntryMargin ((1/2)*m + (-1/2)*d) (1)
    apply EntryMargin.pos; linarith only [e1]
  · change EntryMargin ((1/2)*m + (-1/2)*d) (1)
    apply EntryMargin.pos; linarith only [e1]
  · change EntryMargin ((1/2)*m + (1/2)*d) (1)
    apply EntryMargin.pos; linarith only [e0]

private theorem round_p4_2 {m d : ℝ} (hd : 0 ≤ d) (ho : d ≤ m)
    (hc : OnReducedCell m d (profile .p4_2)) :
    ∀ u v, EntryMargin (right .p4_2 m d u v) (rightCode .p4_2 u v) := by
  have hm := hd.trans ho
  have ord := sub_nonneg.mpr ho
  have hp2_1 : 0 ≤ (1657/2000)*m + (1657/2000)*d + (-2) :=
    cell_upper hc .p2_1 hm hd (by enclose) (by enclose) (by enclose)
  have hp3_1 : 0 ≤ (-1019/2500)*m + (3981/2500)*d + (-1) :=
    cell_upper hc .p3_1 hm hd (by enclose) (by enclose) (by enclose)
  have e0 : 0 ≤ (√2/2)*m + (0)*d + (-3/5) := by
    apply margin (a := (7071/10000)) (b := (0)) hm hd (by enclose) (by enclose)
    linear_combination (9171/20000) * ord + (21/100) * hd + (3/10) * hp2_1
  have e1 : 0 ≤ (0)*m + (√2/2)*d + (-3/5) := by
    apply margin (a := (0)) (b := (7071/10000)) hm hd (by enclose) (by enclose)
    linear_combination (2400861/10180000) * ord + (27/5090) * hp2_1 + (300/509) * hp3_1
  intro u v
  fin_cases u <;> fin_cases v
  · change EntryMargin ((√2/2)*m) (1)
    apply EntryMargin.pos; linarith only [e0]
  · change EntryMargin ((√2/2)*d) (1)
    apply EntryMargin.pos; linarith only [e1]
  · change EntryMargin ((√2/2)*m) (1)
    apply EntryMargin.pos; linarith only [e0]
  · change EntryMargin ((-√2/2)*d) (-1)
    apply EntryMargin.neg; linarith only [e1]

private theorem round_p5_0 {m d : ℝ} (hd : 0 ≤ d) (ho : d ≤ m)
    (hc : OnReducedCell m d (profile .p5_0)) :
    ∀ u v, EntryMargin (right .p5_0 m d u v) (rightCode .p5_0 u v) := by
  have hm := hd.trans ho
  have unit : (0 : ℝ) ≤ 1 := by norm_num
  have hp4_0 : 0 ≤ (2361/5000)*m + (0)*d + (-1) :=
    cell_upper hc .p4_0 hm hd (by enclose) (by enclose) (by enclose)
  have hp6_1 : 0 ≤ (-1781/5000)*m + (-2071/2500)*d + (1) :=
    cell_upper hc .p6_1 hm hd (by enclose) (by enclose) (by enclose)
  have e0 : 0 ≤ (√5/5)*m + (0)*d + (-3/5) := by
    apply margin (a := (559/1250)) (b := (0)) hm hd (by enclose) (by enclose)
    linear_combination (4097/11805) * unit + (2236/2361) * hp4_0
  have e1lo : 0 ≤ (0)*m + (-3/5*√5)*d + (2/5) := by
    apply margin (a := (0)) (b := (-13417/10000)) hm hd (by enclose) (by enclose)
    linear_combination (51937/7250000) * hd + (1781/1450) * hp4_0 + (2361/1450) * hp6_1
  have e1hi : 0 ≤ (0)*m + (3/5*√5)*d + (2/5) := by
    apply margin (a := (0)) (b := (1677/1250)) hm hd (by enclose) (by enclose)
    linear_combination (1677/1250) * hd + (2/5) * unit
  have e3lo : 0 ≤ (0)*m + (2/5*√5)*d + (2/5) := by
    apply margin (a := (0)) (b := (559/625)) hm hd (by enclose) (by enclose)
    linear_combination (559/625) * hd + (2/5) * unit
  have e3hi : 0 ≤ (0)*m + (-2/5*√5)*d + (2/5) := by
    apply margin (a := (0)) (b := (-1789/2000)) hm hd (by enclose) (by enclose)
    linear_combination (3294137/7250000) * hd + (1781/1450) * hp4_0 + (2361/1450) * hp6_1
  intro u v
  fin_cases u <;> fin_cases v
  · change EntryMargin ((√5/5)*m) (1)
    apply EntryMargin.pos; linarith only [e0]
  · change EntryMargin ((-3/5*√5)*d) (0)
    apply EntryMargin.zero <;> linarith only [e1lo, e1hi]
  · change EntryMargin ((√5/5)*m) (1)
    apply EntryMargin.pos; linarith only [e0]
  · change EntryMargin ((2/5*√5)*d) (0)
    apply EntryMargin.zero <;> linarith only [e3lo, e3hi]

private theorem round_p6_1 {m d : ℝ} (hd : 0 ≤ d) (ho : d ≤ m)
    (hc : OnReducedCell m d (profile .p6_1)) :
    ∀ u v, EntryMargin (right .p6_1 m d u v) (rightCode .p6_1 u v) := by
  have hm := hd.trans ho
  have ord := sub_nonneg.mpr ho
  have unit : (0 : ℝ) ≤ 1 := by norm_num
  have hp2_0 : 0 ≤ (2)*m + (1657/2000)*d + (-4) :=
    cell_upper hc .p2_0 hm hd (by enclose) (by enclose) (by enclose)
  have hp4_0 : 0 ≤ (1657/2000)*m + (1657/2000)*d + (-2) :=
    cell_upper hc .p4_0 hm hd (by enclose) (by enclose) (by enclose)
  have hp5_0 : 0 ≤ (3563/10000)*m + (1657/2000)*d + (-1) :=
    cell_upper hc .p5_0 hm hd (by enclose) (by enclose) (by enclose)
  have hp6_2 : 0 ≤ (63/250)*m + (-2299/2500)*d + (0) :=
    cell_upper hc .p6_2 hm hd (by enclose) (by enclose) (by enclose)
  have hp7_1 : 0 ≤ (-1019/2500)*m + (129/2000)*d + (1) :=
    cell_upper hc .p7_1 hm hd (by enclose) (by enclose) (by enclose)
  have hp10_0 : 0 ≤ (-14961/10000)*m + (1657/2000)*d + (4) :=
    cell_upper hc .p10_0 hm hd (by enclose) (by enclose) (by enclose)
  have e0 : 0 ≤ (√2/4)*m + (√2/4)*d + (-3/5) := by
    apply margin (a := (707/2000)) (b := (707/2000)) hm hd (by enclose) (by enclose)
    linear_combination (2099/8285) * unit + (707/1657) * hp4_0
  have e1lo : 0 ≤ (1/2 - √2/4)*m + (-1/2 - √2/4)*d + (2/5) := by
    apply margin (a := (183/1250)) (b := (-1067/1250)) hm hd (by enclose) (by enclose)
    linear_combination (1967257/7875000) * hd + (1934/1575) * hp6_2 + (2/5) * hp7_1
  have e1hi : 0 ≤ (-1/2 + √2/4)*m + (1/2 + √2/4)*d + (2/5) := by
    apply margin (a := (-293/2000)) (b := (1707/2000)) hm hd (by enclose) (by enclose)
    linear_combination (311/100000) * ord + (2418/3125) * hd + (1/10) * hp10_0
  have e2 : 0 ≤ (1/2)*m + (-1/2)*d + (-3/5) := by
    apply margin (a := (1/2)) (b := (-1/2)) hm hd (by enclose) (by enclose)
    linear_combination (266027/2520000) * hd + (3/20) * hp2_0 + (50/63) * hp6_2
  have e3 : 0 ≤ (-1/2 + √2/2)*m + (1/2 + √2/2)*d + (-3/5) := by
    apply margin (a := (2071/10000)) (b := (12071/10000)) hm hd (by enclose) (by enclose)
    linear_combination (10019/16875) * hd + (1873/2565) * hp5_0 + (334/2565) * hp7_1
  intro u v
  fin_cases u <;> fin_cases v
  · change EntryMargin ((√2/4)*m + (√2/4)*d) (1)
    apply EntryMargin.pos; linarith only [e0]
  · change EntryMargin ((1/2 - √2/4)*m + (-1/2 - √2/4)*d) (0)
    apply EntryMargin.zero <;> linarith only [e1lo, e1hi]
  · change EntryMargin ((1/2)*m + (-1/2)*d) (1)
    apply EntryMargin.pos; linarith only [e2]
  · change EntryMargin ((-1/2 + √2/2)*m + (1/2 + √2/2)*d) (1)
    apply EntryMargin.pos; linarith only [e3]

private theorem round_p6_2 {m d : ℝ} (hd : 0 ≤ d) (ho : d ≤ m)
    (hc : OnReducedCell m d (profile .p6_2)) :
    ∀ u v, EntryMargin (right .p6_2 m d u v) (rightCode .p6_2 u v) := by
  have hm := hd.trans ho
  have ord := sub_nonneg.mpr ho
  have unit : (0 : ℝ) ≤ 1 := by norm_num
  have hp2_0 : 0 ≤ (17481/10000)*m + (17481/10000)*d + (-4) :=
    cell_upper hc .p2_0 hm hd (by enclose) (by enclose) (by enclose)
  have hp4_2 : 0 ≤ (17481/10000)*m + (-10803/10000)*d + (-2) :=
    cell_upper hc .p4_2 hm hd (by enclose) (by enclose) (by enclose)
  have hp8_0 : 0 ≤ (-10803/10000)*m + (17481/10000)*d + (2) :=
    cell_upper hc .p8_0 hm hd (by enclose) (by enclose) (by enclose)
  have hp8_4 : 0 ≤ (1153/2000)*m + (-22519/10000)*d + (2) :=
    cell_upper hc .p8_4 hm hd (by enclose) (by enclose) (by enclose)
  have e0 : 0 ≤ (√2/4 + √10/20)*m + (-√2/4 + √10/20)*d + (-3/5) := by
    apply margin (a := (1279/2500)) (b := (-391/2000)) hm hd (by enclose) (by enclose)
    linear_combination (1/40) * hp2_0 + (1493/5040) * hp4_2 + (233/5040) * hp8_0
  have e1 : 0 ≤ (√10/10)*m + (√10/10)*d + (-3/5) := by
    apply margin (a := (1581/5000)) (b := (1581/5000)) hm hd (by enclose) (by enclose)
    linear_combination (3599/29135) * unit + (1054/5827) * hp2_0
  have e3lo : 0 ≤ (√2/4 - √10/20)*m + (-√2/4 - √10/20)*d + (2/5) := by
    apply margin (a := (977/5000)) (b := (-5117/10000)) hm hd (by enclose) (by enclose)
    linear_combination (801/10000) * ord + (939/50000) * hd + (1/5) * hp8_4
  have e3hi : 0 ≤ (-√2/4 + √10/20)*m + (√2/4 + √10/20)*d + (2/5) := by
    apply margin (a := (-391/2000)) (b := (1279/2500)) hm hd (by enclose) (by enclose)
    linear_combination (1/40) * hp2_0 + (233/5040) * hp4_2 + (1493/5040) * hp8_0
  intro u v
  fin_cases u <;> fin_cases v
  · change EntryMargin ((√2/4 + √10/20)*m + (-√2/4 + √10/20)*d) (1)
    apply EntryMargin.pos; linarith only [e0]
  · change EntryMargin ((√10/10)*m + (√10/10)*d) (1)
    apply EntryMargin.pos; linarith only [e1]
  · change EntryMargin ((√10/10)*m + (√10/10)*d) (1)
    apply EntryMargin.pos; linarith only [e1]
  · change EntryMargin ((√2/4 - √10/20)*m + (-√2/4 - √10/20)*d) (0)
    apply EntryMargin.zero <;> linarith only [e3lo, e3hi]

private theorem round_p7_1 {m d : ℝ} (hd : 0 ≤ d) (ho : d ≤ m)
    (hc : OnReducedCell m d (profile .p7_1)) :
    ∀ u v, EntryMargin (right .p7_1 m d u v) (rightCode .p7_1 u v) := by
  have hm := hd.trans ho
  have ord := sub_nonneg.mpr ho
  have hp4_0 : 0 ≤ (12361/10000)*m + (191/250)*d + (-3) :=
    cell_upper hc .p4_0 hm hd (by enclose) (by enclose) (by enclose)
  have hp5_0 : 0 ≤ (191/250)*m + (191/250)*d + (-2) :=
    cell_upper hc .p5_0 hm hd (by enclose) (by enclose) (by enclose)
  have hp6_2 : 0 ≤ (1649/2500)*m + (-9841/10000)*d + (-1) :=
    cell_upper hc .p6_2 hm hd (by enclose) (by enclose) (by enclose)
  have hp8_0 : 0 ≤ (-4207/10000)*m + (191/250)*d + (1) :=
    cell_upper hc .p8_0 hm hd (by enclose) (by enclose) (by enclose)
  have hp10_0 : 0 ≤ (-2721/2500)*m + (191/250)*d + (3) :=
    cell_upper hc .p10_0 hm hd (by enclose) (by enclose) (by enclose)
  have e0 : 0 ≤ (3/38 + 27/190*√5)*m + (3/38 - 27/190*√5)*d + (-3/5) := by
    apply margin (a := (3967/10000)) (b := (-2389/10000)) hm hd (by enclose) (by enclose)
    linear_combination (47/50000) * ord + (141/400) * hd + (3/5) * hp6_2
  have e1 : 0 ≤ (6/19 - 3/95*√5)*m + (6/19 + 3/95*√5)*d + (-3/5) := by
    apply margin (a := (2451/10000)) (b := (483/1250)) hm hd (by enclose) (by enclose)
    linear_combination (4773/21250) * hd + (3/17) * hp4_0 + (3/85) * hp5_0
  have e3lo : 0 ≤ (-9/38 + 33/190*√5)*m + (-9/38 - 33/190*√5)*d + (2/5) := by
    apply margin (a := (303/2000)) (b := (-6253/10000)) hm hd (by enclose) (by enclose)
    linear_combination (812173/445200000) * hd + (14831/14840) * hp6_2 + (20767/44520) * hp10_0
  have e3hi : 0 ≤ (9/38 - 33/190*√5)*m + (9/38 + 33/190*√5)*d + (2/5) := by
    apply margin (a := (-379/2500)) (b := (1563/2500)) hm hd (by enclose) (by enclose)
    linear_combination (417/25000) * ord + (8407/25000) * hd + (2/5) * hp8_0
  intro u v
  fin_cases u <;> fin_cases v
  · change EntryMargin ((3/38 + 27/190*√5)*m + (3/38 - 27/190*√5)*d) (1)
    apply EntryMargin.pos; linarith only [e0]
  · change EntryMargin ((6/19 - 3/95*√5)*m + (6/19 + 3/95*√5)*d) (1)
    apply EntryMargin.pos; linarith only [e1]
  · change EntryMargin ((6/19 - 3/95*√5)*m + (6/19 + 3/95*√5)*d) (1)
    apply EntryMargin.pos; linarith only [e1]
  · change EntryMargin ((-9/38 + 33/190*√5)*m + (-9/38 - 33/190*√5)*d) (0)
    apply EntryMargin.zero <;> linarith only [e3lo, e3hi]

private theorem round_p8_0 {m d : ℝ} (hd : 0 ≤ d) (ho : d ≤ m)
    (hc : OnReducedCell m d (profile .p8_0)) :
    ∀ u v, EntryMargin (right .p8_0 m d u v) (rightCode .p8_0 u v) := by
  have hm := hd.trans ho
  have ord := sub_nonneg.mpr ho
  have hp2_0 : 0 ≤ (5657/2000)*m + (0)*d + (-6) :=
    cell_upper hc .p2_0 hm hd (by enclose) (by enclose) (by enclose)
  have hp7_1 : 0 ≤ (263/625)*m + (-7639/10000)*d + (-1) :=
    cell_upper hc .p7_1 hm hd (by enclose) (by enclose) (by enclose)
  have hp10_0 : 0 ≤ (-6677/10000)*m + (0)*d + (2) :=
    cell_upper hc .p10_0 hm hd (by enclose) (by enclose) (by enclose)
  have e0 : 0 ≤ (√2/4)*m + (-3/4*√2)*d + (-3/5) := by
    apply margin (a := (707/2000)) (b := (-10607/10000)) hm hd (by enclose) (by enclose)
    linear_combination (3099247/10868750) * hd + (15319/8695) * hp7_1 + (5051/8695) * hp10_0
  have e1 : 0 ≤ (√2/4)*m + (3/4*√2)*d + (-3/5) := by
    apply margin (a := (707/2000)) (b := (5303/5000)) hm hd (by enclose) (by enclose)
    linear_combination (1413/20000) * ord + (181/160) * hd + (1/10) * hp2_0
  intro u v
  fin_cases u <;> fin_cases v
  · change EntryMargin ((√2/4)*m + (-3/4*√2)*d) (1)
    apply EntryMargin.pos; linarith only [e0]
  · change EntryMargin ((√2/4)*m + (3/4*√2)*d) (1)
    apply EntryMargin.pos; linarith only [e1]
  · change EntryMargin ((√2/4)*m + (3/4*√2)*d) (1)
    apply EntryMargin.pos; linarith only [e1]
  · change EntryMargin ((√2/4)*m + (-3/4*√2)*d) (1)
    apply EntryMargin.pos; linarith only [e0]

private theorem round_p8_4 {m d : ℝ} (hd : 0 ≤ d) (ho : d ≤ m)
    (hc : OnReducedCell m d (profile .p8_4)) :
    ∀ u v, EntryMargin (right .p8_4 m d u v) (rightCode .p8_4 u v) := by
  have hm := hd.trans ho
  have ord := sub_nonneg.mpr ho
  have unit : (0 : ℝ) ≤ 1 := by norm_num
  have hp2_1 : 0 ≤ (2)*m + (2)*d + (-6) :=
    cell_upper hc .p2_1 hm hd (by enclose) (by enclose) (by enclose)
  have hp4_2 : 0 ≤ (2929/2500)*m + (2929/2500)*d + (-4) :=
    cell_upper hc .p4_2 hm hd (by enclose) (by enclose) (by enclose)
  have hp6_1 : 0 ≤ (-2071/2500)*m + (7929/2500)*d + (-2) :=
    cell_upper hc .p6_1 hm hd (by enclose) (by enclose) (by enclose)
  have e0 : 0 ≤ (1/2)*m + (0)*d + (-3/5) := by
    apply margin (a := (1/2)) (b := (0)) hm hd (by enclose) (by enclose)
    linear_combination (1/4) * ord + (3/20) * unit + (1/8) * hp2_1
  have e1 : 0 ≤ (0)*m + (1/2)*d + (-3/5) := by
    apply margin (a := (0)) (b := (1/2)) hm hd (by enclose) (by enclose)
    linear_combination (207/48520) * hp2_1 + (787/9704) * hp4_2 + (1/8) * hp6_1
  intro u v
  fin_cases u <;> fin_cases v
  · change EntryMargin ((1/2)*m) (1)
    apply EntryMargin.pos; linarith only [e0]
  · change EntryMargin ((1/2)*d) (1)
    apply EntryMargin.pos; linarith only [e1]
  · change EntryMargin ((1/2)*m) (1)
    apply EntryMargin.pos; linarith only [e0]
  · change EntryMargin ((-1/2)*d) (-1)
    apply EntryMargin.neg; linarith only [e1]

private theorem round_p10_0 {m d : ℝ} (hd : 0 ≤ d) (ho : d ≤ m)
    (hc : OnReducedCell m d (profile .p10_0)) :
    ∀ u v, EntryMargin (right .p10_0 m d u v) (rightCode .p10_0 u v) := by
  have hm := hd.trans ho
  have ord := sub_nonneg.mpr ho
  have hp2_1 : 0 ≤ (21623/5000)*m + (-2)*d + (-8) :=
    cell_upper hc .p2_1 hm hd (by enclose) (by enclose) (by enclose)
  have hp4_2 : 0 ≤ (17481/5000)*m + (-7071/2500)*d + (-6) :=
    cell_upper hc .p4_2 hm hd (by enclose) (by enclose) (by enclose)
  have hp7_1 : 0 ≤ (2177/2000)*m + (-7639/10000)*d + (-3) :=
    cell_upper hc .p7_1 hm hd (by enclose) (by enclose) (by enclose)
  have hp8_4 : 0 ≤ (11623/5000)*m + (-4)*d + (-2) :=
    cell_upper hc .p8_4 hm hd (by enclose) (by enclose) (by enclose)
  have e0 : 0 ≤ (3/25*√10)*m + (-9/100*√10)*d + (-3/5) := by
    apply margin (a := (1897/5000)) (b := (-2847/10000)) hm hd (by enclose) (by enclose)
    linear_combination (1489/50000) * ord + (349/12500) * hd + (1/10) * hp4_2
  have e1 : 0 ≤ (3/25*√10)*m + (9/100*√10)*d + (-3/5) := by
    apply margin (a := (1897/5000)) (b := (1423/5000)) hm hd (by enclose) (by enclose)
    linear_combination (1617/10000) * ord + (14977/25000) * hd + (1/5) * hp7_1
  have e2 : 0 ≤ (9/50*√10)*m + (6/25*√10)*d + (-3/5) := by
    apply margin (a := (1423/2500)) (b := (7589/10000)) hm hd (by enclose) (by enclose)
    linear_combination (703/2000) * ord + (63159/50000) * hd + (1/5) * hp7_1
  have e3 : 0 ≤ (9/50*√10)*m + (-6/25*√10)*d + (-3/5) := by
    apply margin (a := (1423/2500)) (b := (-759/1000)) hm hd (by enclose) (by enclose)
    linear_combination (153433/1913000) * hd + (493/19130) * hp2_1 + (3767/19130) * hp8_4
  intro u v
  fin_cases u <;> fin_cases v
  · change EntryMargin ((3/25*√10)*m + (-9/100*√10)*d) (1)
    apply EntryMargin.pos; linarith only [e0]
  · change EntryMargin ((3/25*√10)*m + (9/100*√10)*d) (1)
    apply EntryMargin.pos; linarith only [e1]
  · change EntryMargin ((9/50*√10)*m + (6/25*√10)*d) (1)
    apply EntryMargin.pos; linarith only [e2]
  · change EntryMargin ((9/50*√10)*m + (-6/25*√10)*d) (1)
    apply EntryMargin.pos; linarith only [e3]

/-- All entries of the actual real factor round to the code in the manuscript table.
The closed-cell hypotheses include ties and impose no upper bound on the spectral coordinates. -/
theorem right_margin (i : Row) {m d : ℝ} (hd : 0 ≤ d) (ho : d ≤ m)
    (hc : OnReducedCell m d (profile i)) : ∀ u v, EntryMargin (right i m d u v) (rightCode i u v) := by
  cases i
  exact round_p0_0 hd ho hc
  exact round_p1_0 hd ho hc
  exact round_p2_0 hd ho hc
  exact round_p2_1 hd ho hc
  exact round_p3_1 hd ho hc
  exact round_p4_0 hd ho hc
  exact round_p4_2 hd ho hc
  exact round_p5_0 hd ho hc
  exact round_p6_1 hd ho hc
  exact round_p6_2 hd ho hc
  exact round_p7_1 hd ho hc
  exact round_p8_0 hd ho hc
  exact round_p8_4 hd ho hc
  exact round_p10_0 hd ho hc

/-- Rounding the actual real factor gives the table code on the entire closed cell. -/
theorem right_rounds (i : Row) {m d : ℝ} (hd : 0 ≤ d) (ho : d ≤ m)
    (hc : OnReducedCell m d (profile i)) : roundMatrix (right i m d) = rightCode i := by
  ext u v
  exact (right_margin i hd ho hc u v).round_eq

end GaugeFloors.Atlas
