module

public import KVReads.Halfspace.Tree.Forest
public import KVReads.Halfspace.Tree.Visits

/-!
# Paying for every occupied and empty directory slot

Successive levels have potentials in ratio `2^alpha`. Reserving the
difference of two successive potentials pays for both the slot and a
maximal traversal of its tree. Thus even reading empty interior slots
gives the same sublinear exponent, without an extra logarithm.
-/

@[expose] public section

namespace KVReads.Halfspace.Forest

variable {n d m e : ℕ} {K V : Fin n → Fin d → ℤ}

/-- The structural size of the live directory. -/
def slots : {e m : ℕ} → Forest K V e m → ℕ
  | _, _, .empty => 0
  | _, _, .skip _ older => 1 + older.slots
  | _, _, .slot _ older _ => 1 + older.slots

def pages : {e m : ℕ} → Forest K V e m → ℕ
  | _, _, .empty => 0
  | _, _, .skip _ older => older.pages
  | _, _, .slot _ older b => b.inventory.pages + older.pages

theorem no_slots (f : Forest K V e m) (zero : m = 0) : f.slots = 0 := by
  cases f with
  | empty => rfl
  | skip used => omega
  | @slot e =>
    have : 0 < 2 ^ e := by positivity
    omega

theorem levels (f : Forest K V e m) (used : 0 < m) (l : ℕ) (top : m ≤ 2 ^ l) :
    e + f.slots ≤ l + 1 := by
  induction f with
  | empty => omega
  | skip positive _ ih =>
    simp only [slots]
    have := ih positive top
    omega
  | @slot e m _ older _ ih =>
    simp only [slots]
    by_cases zero : m = 0
    · rw [older.no_slots zero]
      have : e ≤ l := (Nat.pow_le_pow_iff_right (by decide : 1 < 2)).mp (by omega)
      omega
    · have := ih (by omega) ((Nat.le_add_right ..).trans top)
      omega

theorem storage (f : Forest K V e m) :
    f.pages ≤ 2 * m ∧ f.slots ≤ Nat.clog 2 m + 1 := by
  constructor
  · induction f with
    | empty => exact Nat.zero_le _
    | skip _ _ ih => exact ih
    | slot room _ b ih =>
      have paid := b.construction.2.1
      rw [card_intervalRows room] at paid
      simp only [pages]
      omega
  · by_cases zero : m = 0
    · rw [f.no_slots zero]
      exact Nat.zero_le _
    · have := f.levels (by omega) _ (Nat.le_pow_clog (by decide) _)
      omega

theorem inspections (f : Forest K V e m) (Q : Fin d → ℤ) (T : ℤ) :
    (f.read Q T).inspections ≤ fanout * (f.read Q T).visits := by
  induction f with
  | empty => exact Nat.zero_le _
  | skip _ _ ih =>
    simp only [read, combine, Reply.empty, Nat.zero_add, Nat.mul_add]
    omega
  | slot _ _ block ih =>
    simp only [read, combine, Nat.mul_add]
    have := block.inspections Q T
    omega

noncomputable section

def ratio : ℝ := 2 ^ alpha

theorem ratio_gt_one : 1 < ratio := Real.one_lt_rpow (by norm_num) alpha_pos

def reserve : ℝ := (treeConstant + 1) / (ratio - 1)

theorem reserve_pos : 0 < reserve :=
  div_pos (add_pos treeConstant_pos zero_lt_one) (sub_pos.mpr ratio_gt_one)

def forestConstant : ℝ := reserve * ratio

theorem forestConstant_pos : 0 < forestConstant :=
  mul_pos reserve_pos (zero_lt_one.trans ratio_gt_one)

private theorem pay_slot {x : ℝ} (bound : x ≤ treeConstant * ((2 ^ e : ℕ) : ℝ) ^ alpha) :
    1 + x + reserve * ((2 ^ e : ℕ) : ℝ) ^ alpha ≤
      forestConstant * ((2 ^ e : ℕ) : ℝ) ^ alpha := by
  have eq : reserve * (ratio - 1) = treeConstant + 1 :=
    div_mul_cancel₀ _ (sub_pos.mpr ratio_gt_one).ne'
  have unit := one_le_potential (show 0 < 2 ^ e from by positivity)
  calc
    _ ≤ ((2 ^ e : ℕ) : ℝ) ^ alpha + treeConstant * ((2 ^ e : ℕ) : ℝ) ^ alpha +
        reserve * ((2 ^ e : ℕ) : ℝ) ^ alpha := by gcongr
    _ = (treeConstant + 1) * ((2 ^ e : ℕ) : ℝ) ^ alpha +
        reserve * ((2 ^ e : ℕ) : ℝ) ^ alpha := by ring
    _ = _ := by rw [← eq, forestConstant]; ring

private theorem advance :
    forestConstant * ((2 ^ e : ℕ) : ℝ) ^ alpha =
      reserve * ((2 ^ (e + 1) : ℕ) : ℝ) ^ alpha := by
  rw [pow_succ, Nat.cast_mul, Real.mul_rpow (by positivity) (by positivity),
    forestConstant, ratio, Nat.cast_ofNat]
  ring

private theorem no_visits (f : Forest K V e m) (zero : m = 0) (Q : Fin d → ℤ) (T : ℤ) :
    (f.read Q T).visits = 0 := by
  cases f with
  | empty => rfl
  | skip used => omega
  | @slot e =>
    have : 0 < 2 ^ e := by positivity
    omega

/-- The unused reserve is the potential below the current binary slot. -/
theorem visits_with_reserve (f : Forest K V e m) (Q : Fin d → ℤ) (T : ℤ)
    (used : 0 < m) :
    ((f.read Q T).visits : ℝ) + reserve * ((2 ^ e : ℕ) : ℝ) ^ alpha ≤
      forestConstant * (m : ℝ) ^ alpha := by
  induction f with
  | empty => omega
  | @skip e _ positive _ ih =>
    have localPaid := pay_slot (e := e) (x := 0)
      (mul_nonneg treeConstant_pos.le (by positivity))
    rw [advance] at localPaid
    simp only [read, combine, Reply.empty, Nat.cast_add, Nat.cast_one, Nat.cast_zero]
    linarith [ih positive]
  | @slot e m room older block ih =>
    have cost := block.visits Q T
    rw [card_intervalRows room] at cost
    have localPaid := pay_slot cost
    simp only [read, combine, Nat.cast_add, Nat.cast_one]
    by_cases zero : m = 0
    · rw [older.no_visits zero Q T, Nat.cast_zero, add_zero,
        show (m : ℝ) = 0 by exact_mod_cast zero, zero_add]
      exact localPaid
    · rw [advance] at localPaid
      have monotone : forestConstant * (m : ℝ) ^ alpha ≤
          forestConstant * ((m : ℝ) + ((2 ^ e : ℕ) : ℝ)) ^ alpha :=
        mul_le_mul_of_nonneg_left
          (Real.rpow_le_rpow (by positivity) (le_add_of_nonneg_right (by positivity))
            alpha_pos.le) forestConstant_pos.le
      linarith [ih (by omega)]

theorem visits (f : Forest K V e m) (Q : Fin d → ℤ) (T : ℤ) :
    ((f.read Q T).visits : ℝ) ≤ forestConstant * (m : ℝ) ^ alpha := by
  by_cases zero : m = 0
  · rw [f.no_visits zero Q T, Nat.cast_zero]
    exact mul_nonneg forestConstant_pos.le (by positivity)
  · exact le_trans (le_add_of_nonneg_right (mul_nonneg reserve_pos.le (by positivity)))
      (f.visits_with_reserve Q T (by omega))

end

end KVReads.Halfspace.Forest
