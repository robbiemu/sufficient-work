module

public import CalibrationInformation.Normal.Lower.Early.FillData

/-! Fill the high drives in address order and then the bias fields. A prefix
has one possibly partial field. The two weighted sums are its unsigned regular
displacement and the signed displacement of the one special row. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower.Early

open Finset

abbrev Position := Fin 548

def regularWeight (p : Position) : ℤ := if p.val < 512 then 491520 else 53248

def offsetField (p : Position) : ℤ :=
  if p.val < 512 then (if p.val%2 = 0 then 528384 else -524288) else 0

def weighted (w : Position → ℤ) (x : Position → ℕ) : ℤ := ∑ p, w p*(x p : ℤ)

def signedInputs (t : Bool) (x : Position → ℕ) : Inputs where
  drive k := sign t * x (k.castAdd 36)
  bias k := sign t * x (k.natAdd 512)
  extra _ := 0

private theorem regular_fill (t : Bool) (x : Position → ℕ) :
    regularTarget (signedInputs t x) = sign t * weighted regularWeight x := by
  unfold regularTarget weighted
  rw [Fin.sum_univ_add (a := 512) (b := 36)]
  have drive (p : Fin 512) : regularWeight (p.castAdd 36) = 491520 := by
    simp [regularWeight, p.isLt]
  have bias (p : Fin 36) : regularWeight (p.natAdd 512) = 53248 := by simp [regularWeight]
  simp only [signedInputs, drive, bias, ← mul_sum]
  ring

private theorem special_fill (t : Bool) (x : Position → ℕ) :
    specialTarget (signedInputs t x) = sign t * weighted offsetField x := by
  unfold specialTarget weighted
  rw [Fin.sum_univ_add (a := 512) (b := 36)]
  have drive (p : Fin 512) : offsetField (p.castAdd 36) = specialWeight p := by
    simp [offsetField, specialWeight, p.isLt]
  have bias (p : Fin 36) : offsetField (p.natAdd 512) = 0 := by simp [offsetField]
  simp only [signedInputs, drive, bias, zero_mul, mul_zero, sum_const_zero, add_zero, mul_sum]
  apply sum_congr rfl
  intro p _
  ring

theorem ticks_signed (t : Bool) (d : LowDigits) (j : EarlyCol) (x : Position → ℕ) :
    ticks t d j (signedInputs t x) = (52*76)*(weighted regularWeight x)^2 +
      2*(sign t*initial t d j)*(weighted regularWeight x) + (weighted offsetField x)^2 := by
  simp only [ticks, regular_fill, special_fill, mul_pow, sign_sq, one_mul]
  ring

/-- First n positions full and the next position at v, in units of 2⁻²¹. -/
def front (s : Stage) (n v : ℕ) (p : Position) : ℕ :=
  if p.val < n then peakLevel s else if p.val = n then v else 0

theorem front_begin (s : Stage) : front s 0 0 = fun _ ↦ 0 := by
  funext p
  simp [front]

theorem front_next (s : Stage) (n : ℕ) : front s n (peakLevel s) = front s (n+1) 0 := by
  funext p
  unfold front
  split_ifs <;> omega

theorem front_valid (t : Bool) (s : Stage) (n i : ℕ) (hi : i ≤ lastLevel s) :
    (signedInputs t (front s n (level i))).Valid (stageCol s) := by
  have field (p : Position) : InCell (scaleClass (earlyCol (stageCol s))) 0
      (2*(sign t*(front s n (level i) p : ℤ))) := by
    unfold front
    split_ifs
    · simpa only [level_last] using level_cell t (s := s) (k := lastLevel s) le_rfl
    · exact level_cell t hi
    · simpa using cell_zero (scaleClass (earlyCol (stageCol s)))
  exact ⟨fun k ↦ field (k.natAdd 512), fun k ↦ field (k.castAdd 36),
    fun _ ↦ by simpa [signedInputs] using cell_zero (scaleClass (earlyCol (stageCol s)))⟩

private def totalBound (s : Stage) (w : Position → ℤ) : ℤ :=
  ∑ p : Position, if p.val < count s then |w p| * (peakLevel s : ℤ) else 0

set_option maxRecDepth 12000 in
private theorem total_bounds : ∀ s, totalBound s regularWeight ≤ regularCap s ∧
    totalBound s offsetField ≤ specialCap s := by decide +kernel

private theorem bound_front (s : Stage) (w : Position → ℤ) {n v : ℕ}
    (hn : n < count s) (hv : v ≤ peakLevel s) :
    |weighted w (front s n v)| ≤ totalBound s w := by
  calc
    _ ≤ ∑ p, |w p * (front s n v p : ℤ)| := abs_sum_le_sum_abs _ _
    _ ≤ _ := by
      apply sum_le_sum
      intro p _
      rw [abs_mul, abs_of_nonneg (Int.natCast_nonneg _)]
      by_cases h : p.val < count s
      · simp only [h, ↓reduceIte]
        apply mul_le_mul_of_nonneg_left _ (abs_nonneg _)
        exact_mod_cast (show front s n v p ≤ peakLevel s by unfold front; split_ifs <;> omega)
      · have h₁ : ¬p.val < n := by omega
        have h₂ : p.val ≠ n := by omega
        simp [front, h, h₁, h₂]

theorem bounds_front (s : Stage) {n v : ℕ} (hn : n < count s) (hv : v ≤ peakLevel s) :
    |weighted regularWeight (front s n v)| ≤ regularCap s ∧
    |weighted offsetField (front s n v)| ≤ specialCap s :=
  ⟨(bound_front s _ hn hv).trans (total_bounds s).1,
    (bound_front s _ hn hv).trans (total_bounds s).2⟩

theorem weighted_front_step (s : Stage) (w : Position → ℤ) {n : ℕ} (hn : n < 548) (a b : ℕ) :
    weighted w (front s n b) - weighted w (front s n a) = w ⟨n,hn⟩ * ((b : ℤ)-a) := by
  let i : Position := ⟨n,hn⟩
  have delta (p : Position) : w p*(front s n b p : ℤ)-w p*(front s n a p : ℤ) =
      if p = i then w i*((b : ℤ)-a) else 0 := by
    by_cases e : p = i
    · subst p; simp [i, front, mul_sub]
    · have he : p.val ≠ n := fun h ↦ e (Fin.ext h)
      simp [front, he, e]
  simp only [weighted, ← sum_sub_distrib, delta, sum_ite_eq', mem_univ, ↓reduceIte, i]

theorem field_weights : ∀ p, |regularWeight p| ≤ 491520 ∧ |offsetField p| ≤ 528384 :=
  by decide +kernel

theorem count_le : ∀ s, count s ≤ 548 := by decide +kernel

set_option maxRecDepth 12000 in
theorem full_displacement : ∀ s, weighted regularWeight (front s (count s) 0) = regularCap s :=
  by decide +kernel

end CalibrationInformation.Normal.Lower.Early
