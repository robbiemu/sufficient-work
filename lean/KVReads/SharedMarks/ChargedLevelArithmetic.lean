module

public import KVReads.SharedMarks.ChargedGrid
public import KVReads.SharedMarks.ChargedBits
public import KVReads.SharedMarks.ChargedExp

/-!
# Directed comparisons for one paid proposal

A stored mark handle refers to the row's first proposal band and its one
uniform stream. This module implements every subsequent comparison in that
stream's coordinates, with the precision based on the prescribed cutoff grid.
-/

@[expose] public section

open MeasureTheory Set
open scoped ENNReal

namespace KVReads.SharedMarks.ChargedLevelArithmetic

open ChargedGrid ChargedBits ChargedExp

def upperCut (n K k : ℕ) (j : Fin (k + 1)) : ℚ := cutoff n K (k + 1) j.val

/-- After the first raise each cutoff is twice the old endpoint. -/
def lowerCut (n K k : ℕ) (birth : Fin (k + 1)) : ℚ :=
  if birth.val = 0 then 0 else upperCut n K k birth / 2

def bandWidth (n K k : ℕ) (birth : Fin (k + 1)) : ℚ :=
  upperCut n K k birth - lowerCut n K k birth

theorem upperCut_pos (n K k : ℕ) (j : Fin (k + 1)) : 0 < upperCut n K k j := by
  unfold upperCut cutoff
  positivity

theorem upperCut_le_terminal (n K k : ℕ) (j : Fin (k + 1)) :
    upperCut n K k j ≤ 1 / (2 : ℚ)^gridExponent n K := by
  unfold upperCut cutoff
  exact one_div_le_one_div_of_le (by positivity) (pow_le_pow_right₀ (by norm_num) (by omega))

theorem upperCut_le_one (n K k : ℕ) (j : Fin (k + 1)) : upperCut n K k j ≤ 1 :=
  (upperCut_le_terminal n K k j).trans ((div_le_one (by positivity)).2 (one_le_pow₀ (by norm_num)))

theorem lowerCut_spec (n K k : ℕ) (birth : Fin (k + 1)) :
    0 ≤ lowerCut n K k birth ∧ lowerCut n K k birth < upperCut n K k birth := by
  have h := upperCut_pos n K k birth
  by_cases hj : birth.val = 0
  · simp [lowerCut, hj, h]
  · simp only [lowerCut, hj, ite_false]
    constructor <;> linarith

theorem lowerCut_previous (n K k : ℕ) (birth : Fin (k + 1)) (h : 0 < birth.val) :
    lowerCut n K k birth = upperCut n K k ⟨birth.val - 1, by omega⟩ := by
  simp only [lowerCut, Nat.ne_of_gt h, ite_false, upperCut, cutoff, Nat.add_sub_cancel]
  have he : gridExponent n K + (k - (birth.val - 1)) =
      (gridExponent n K + (k - birth.val)) + 1 := by have := birth.isLt; omega
  rw [he, pow_succ]
  ring

theorem bandWidth_pos (n K k : ℕ) (birth : Fin (k + 1)) : 0 < bandWidth n K k birth :=
  sub_pos.mpr (lowerCut_spec n K k birth).2

theorem width_lower (n K k : ℕ) (birth : Fin (k + 1)) :
    1 / (2 : ℚ)^(gridExponent n K + k) ≤ bandWidth n K k birth := by
  by_cases h : birth.val = 0
  · simp [bandWidth, lowerCut, h, upperCut, cutoff]
  · have hwidth : bandWidth n K k birth = upperCut n K k birth / 2 := by
      simp only [bandWidth, lowerCut, h, ite_false]
      ring
    rw [hwidth]
    simp only [upperCut, cutoff, Nat.add_sub_cancel]
    rw [div_div, ← pow_succ]
    have hle : gridExponent n K + (k - birth.val) + 1 ≤ gridExponent n K + k := by
      have := birth.isLt
      omega
    exact one_div_le_one_div_of_le (by positivity) (pow_le_pow_right₀ (by norm_num) hle)

def survival (n K k : ℕ) (birth : Fin (k + 1)) : ℚ :=
  (1 - upperCut n K k birth) / (1 - lowerCut n K k birth)

theorem survival_valid (n K k : ℕ) (birth : Fin (k + 1)) :
    0 ≤ survival n K k birth ∧ survival n K k birth ≤ 1 := by
  obtain ⟨_, h⟩ := lowerCut_spec n K k birth
  have hhi := upperCut_le_one n K k birth
  have hp : 0 < 1 - lowerCut n K k birth := by linarith
  exact ⟨div_nonneg (sub_nonneg.mpr hhi) hp.le,
    (div_le_one hp).2 (by linarith)⟩

def localScale (n K k : ℕ) (birth j : Fin (k + 1)) (B : ℚ) : ℚ :=
  upperCut n K k j / bandWidth n K k birth / B

def localOffset (n K k : ℕ) (birth : Fin (k + 1)) : ℚ :=
  lowerCut n K k birth / bandWidth n K k birth

theorem localScale_bounds (n K k : ℕ) (birth j : Fin (k + 1)) (B : ℚ) (hB : 1 ≤ B) :
    0 ≤ localScale n K k birth j B ∧ localScale n K k birth j B ≤ 2^k := by
  have hw := bandWidth_pos n K k birth
  have ht := upperCut_pos n K k j
  have hb : 0 < B := zero_lt_one.trans_le hB
  refine ⟨div_nonneg (div_nonneg ht.le hw.le) hb.le, ?_⟩
  apply (div_le_self (div_nonneg ht.le hw.le) hB).trans
  apply (div_le_iff₀ hw).2
  calc
    _ ≤ 1 / (2 : ℚ)^gridExponent n K := upperCut_le_terminal n K k j
    _ = (2:ℚ)^k * (1 / (2:ℚ)^(gridExponent n K + k)) := by
      rw [pow_add]
      field_simp
    _ ≤ _ := mul_le_mul_of_nonneg_left (width_lower n K k birth) (by positivity)

def markBox (c : ChargedExp.Dyadic) (d C n K k : ℕ) (birth j : Fin (k + 1)) (B : ℚ) (b : ℕ) : Box :=
  let window := scaledWindow c d C b k (localScale n K k birth j B) (localOffset n K k birth)
  ⟨window.1, window.2⟩

noncomputable def localCut (c : ChargedExp.Dyadic) (d n K k : ℕ) (birth j : Fin (k + 1)) (B : ℚ) : ℝ :=
  (localScale n K k birth j B : ℝ) * Real.exp (score c d) - localOffset n K k birth

theorem markBox_spec (c : ChargedExp.Dyadic) (d C n K k : ℕ) (birth j : Fin (k + 1)) (B : ℚ)
    (b : ℕ) (hd : 0 < d) (hC : |score c d| + 1 ≤ C) (hB : 1 ≤ B) :
    (markBox c d C n K k birth j B b).Contains (localCut c d n K k birth j B) ∧
    (markBox c d C n K k birth j B b).width ≤ ulp b := by
  obtain ⟨hs, hu⟩ := localScale_bounds n K k birth j B hB
  obtain ⟨hl, hh, hw⟩ := scaledWindow_sound c d C b k
    (localScale n K k birth j B) (localOffset n K k birth) hd hC hs hu
  exact ⟨⟨hl, hh⟩, hw⟩

noncomputable def installedMark (n K k : ℕ) (birth : Fin (k + 1)) (u : ℝ) : ℝ :=
  lowerCut n K k birth + (bandWidth n K k birth : ℝ) * u

theorem localCut_iff (c : ChargedExp.Dyadic) (d n K k : ℕ) (birth j : Fin (k + 1)) (B : ℚ)
    (u : ℝ) (hB : 1 ≤ B) :
    u ≤ localCut c d n K k birth j B ↔
      installedMark n K k birth u ≤ Real.exp (score c d) / ((B : ℝ) / upperCut n K k j) := by
  have hh : 0 < (bandWidth n K k birth : ℝ) := by exact_mod_cast bandWidth_pos n K k birth
  have hB' : 0 < (B : ℝ) := by exact_mod_cast zero_lt_one.trans_le hB
  have ht : 0 < (upperCut n K k j : ℝ) := by exact_mod_cast upperCut_pos n K k j
  unfold localCut installedMark localScale localOffset
  push_cast
  rw [show (upperCut n K k j : ℝ) / bandWidth n K k birth / B * Real.exp (score c d) -
        (lowerCut n K k birth : ℝ) / bandWidth n K k birth =
      (Real.exp (score c d) / ((B : ℝ) / upperCut n K k j) - lowerCut n K k birth) /
        (bandWidth n K k birth : ℝ) by
    field_simp]
  rw [le_div_iff₀ hh]
  constructor <;> intro h <;> linarith only [h]

def markStage (c : ChargedExp.Dyadic) (d C n K k : ℕ) (birth j : Fin (k + 1)) (B : ℚ)
    (b : ℕ) (prefixCode : ℤ) : Option Bool :=
  certify (cellBox b prefixCode) (markBox c d C n K k birth j B b)

theorem markStage_sound (c : ChargedExp.Dyadic) (d C n K k : ℕ) (birth j : Fin (k + 1)) (B : ℚ)
    (b : ℕ) (w : ℝ) (hd : 0 < d) (hC : |score c d| + 1 ≤ C) (hB : 1 ≤ B) (bit : Bool)
    (h : markStage c d C n K k birth j B b (prefixWord b w) = some bit) :
    bit = true ↔
      installedMark n K k birth w ≤ Real.exp (score c d) / ((B : ℝ) / upperCut n K k j) := by
  have hsample : (cellBox b (prefixWord b w)).Contains w := by
    have hw := prefix_mem b w
    dsimp [Box.Contains, cellBox, scale]
    push_cast
    exact ⟨hw.1.le, hw.2⟩
  rw [certify_sound hsample (markBox_spec c d C n K k birth j B b hd hC hB).1 h,
    decide_eq_true_eq, localCut_iff c d n K k birth j B w hB]

theorem mark_stage_family_tail {H : Type*} [Fintype H] (cs : H → ChargedExp.Dyadic) (B : H → ℚ)
    (d C n K k : ℕ) (birth : Fin (k + 1)) (b : ℕ) (hd : 0 < d)
    (hC : ∀ h, |score (cs h) d| + 1 ≤ C) (hB : ∀ h, 1 ≤ B h) :
    intervalLaw 0 1 {w | ∃ h j,
        markStage (cs h) d C n K k birth j (B h) b (prefixWord b w) = none} ≤
      ENNReal.ofReal (4 * Fintype.card H * (k + 1) / (2:ℝ)^b) := by
  let cut (pair : H × Fin (k+1)) := localCut (cs pair.1) d n K k birth pair.2 (B pair.1)
  let box (pair : H × Fin (k+1)) := markBox (cs pair.1) d C n K k birth pair.2 (B pair.1) b
  have hs (pair : H × Fin (k+1)) := markBox_spec (cs pair.1) d C n K k birth pair.2 (B pair.1) b hd
    (hC pair.1) (hB pair.1)
  simpa only [cut, box, Prod.exists, markStage, Fintype.card_prod, Fintype.card_fin, Nat.cast_mul,
    Nat.cast_add, Nat.cast_one, mul_assoc] using mark_stage_tail cut box b (fun i => (hs i).1) (fun i => (hs i).2)

end KVReads.SharedMarks.ChargedLevelArithmetic
