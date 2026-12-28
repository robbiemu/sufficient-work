module

public import ProbeLimits.Pilot.Packed.Digits

/-! Taking both branches at once. Adding a guard bit before subtraction
makes its final value the outcome of the comparison, without any borrow
between cells. The selected low bits are the positive part of x − y. -/

@[expose] public section

namespace ProbeLimits.Pilot.Packed

def low := guard - 1

def Marks (mask : ℕ) : Prop := ∀ i, cell mask i = 0 ∨ cell mask i = 1

def Fits (mask x : ℕ) : Prop := ∀ i, cell x i ≤ cell mask i * low

def maximum (mask x y : ℕ) : ℕ :=
  let d := x + mask * guard - y
  y + (d &&& (((d >>> 71) &&& mask) * low))

theorem marked_product {mask a : ℕ} (hm : Marks mask) (ha : a < base) (i : ℕ) :
    cell (mask*a) i = cell mask i * a := by
  apply cell_mul
  intro k
  rcases hm k with h|h <;> simp [h,positive,ha]

private theorem high_bit (d i : ℕ) :
    cell (d >>> 71) i % 2 = cell d i / guard := by
  unfold cell guard
  rw [Nat.shiftRight_eq_div_pow,Nat.div_div_eq_div_mul,Nat.mul_comm (2^71),
      ← Nat.div_div_eq_div_mul,Nat.mod_mod_of_dvd _ (by decide : 2 ∣ base)]
  rw [show base = 2^71 * 2 by decide, Nat.mod_mul_right_div_self]

private theorem max_step (x y : ℕ) (hx : x < guard) (hy : y < guard) :
    let d := x + guard - y
    y + (d &&& (d / guard * low)) = max x y := by
  dsimp
  unfold low guard at *
  by_cases h : x < y
  · rw [Nat.div_eq_of_lt (show x + 2^71 - y < 2^71 by omega),Nat.zero_mul,Nat.and_zero,
        Nat.add_zero,Nat.max_eq_right (Nat.le_of_lt h)]
  · have he : (x + 2^71 - y) / 2^71 = 1 := Nat.div_eq_of_lt_le (by omega) (by omega)
    have hd : x + 2^71 - y = (x-y) + 2^71 * 1 := by omega
    rw [he,Nat.one_mul,Nat.and_two_pow_sub_one_eq_mod,hd,Nat.add_mul_mod_self_left,
        Nat.mod_eq_of_lt (show x - y < 2^71 by omega), Nat.max_eq_left (by omega)]
    omega

theorem maximum_cell {mask x y : ℕ} (hm : Marks mask) (hx : Fits mask x)
    (hy : Fits mask y) (i : ℕ) : cell (maximum mask x y) i = max (cell x i) (cell y i) := by
  let d := x + mask * guard - y
  let keep := (d >>> 71) &&& mask
  have high (k) := marked_product (a := guard) hm (by decide) k
  have add (k) : cell x k + cell (mask * guard) k < base := by
    rw [high]
    have h := hx k
    unfold low base guard at *
    rcases hm k with hk|hk <;> rw [hk] at h ⊢ <;> omega
  have sub (k) : cell y k ≤ cell (x + mask * guard) k := by
    rw [cell_add add,high]
    have h := hy k
    unfold low guard at *
    rcases hm k with hk|hk <;> rw [hk] at h ⊢ <;> omega
  have diff (k) : cell d k = cell x k + cell mask k * guard - cell y k := by
    unfold d
    rw [cell_sub sub, cell_add add, high]
  have flag : Marks keep := by
    intro k
    unfold keep
    rw [cell_and]
    rcases hm k with hk|hk
    · exact Or.inl (by rw [hk,Nat.and_zero])
    · rw [hk,Nat.and_one_is_mod]
      omega
  have pick (k) : cell y k + cell (d &&& (keep * low)) k = max (cell x k) (cell y k) := by
    rw [cell_and,marked_product flag (by decide)]
    have a := hx k
    have b := hy k
    rcases hm k with hk|hk
    · rw [hk] at a b
      simp only [Nat.zero_mul] at a b
      simp [diff,hk,Nat.eq_zero_of_le_zero a,Nat.eq_zero_of_le_zero b]
    · rw [hk,Nat.one_mul] at a b
      have ha : cell x k < guard := by unfold low guard at *; omega
      have hb : cell y k < guard := by unfold low guard at *; omega
      have hkeep : cell keep k = cell d k / guard := by
        unfold keep
        rw [cell_and,hk,Nat.and_one_is_mod,high_bit]
      rw [hkeep,diff,hk,Nat.one_mul]
      exact max_step _ _ ha hb
  have carry (k) : cell y k + cell (d &&& (keep * low)) k < base := by
    rw [pick]
    exact Nat.max_lt.mpr ⟨Nat.mod_lt _ positive,Nat.mod_lt _ positive⟩
  exact (cell_add carry i).trans (pick i)

end ProbeLimits.Pilot.Packed
