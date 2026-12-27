module

public import LossGate.Model

/-! Uniform uncertainty of the two summed losses and their packed keys. -/

@[expose] public section

namespace LossGate.Global

structure Cell where
  center : Loss
  radius : Loss

abbrev Cells := Nat → Bool → Cell

def centers (r : Cells) : Truth := fun i b => (r i b).center

/-- Both sides of the absolute-error bound, with all quantities in natural ticks. -/
def Within (actual center radius : Loss) : Prop :=
  actual.price ≤ center.price + radius.price ∧ center.price ≤ actual.price + radius.price ∧
  actual.cost ≤ center.cost + radius.cost ∧ center.cost ≤ actual.cost + radius.cost

def ValidCells (r : Cells) (t : Truth) (n : Nat) : Prop :=
  ∀ i < n, ∀ b, Within (t i b) (r i b).center (r i b).radius

def rowRadius (r : Cells) (i : Nat) : Loss :=
  let a := (r i false).radius
  let b := (r i true).radius
  ⟨max a.price b.price, max a.cost b.cost⟩

def allowance (r : Cells) : Nat → Loss
  | 0 => ⟨0,0⟩
  | i+1 => (rowRadius r i).add (allowance r i)

/-- Each mask selects one radius per row, bounded by that row's componentwise maxima. -/
theorem uniformBound {r : Cells} {t : Truth} {n m : Nat}
    (valid : ValidCells r t n) (hm : m < 2^n) :
    Within (total t n m) (total (centers r) n m) (allowance r n) := by
  induction n generalizing m with
  | zero => simp [Within, total, allowance]
  | succ i ih =>
    obtain ⟨b, k, hk, rfl⟩ := splitMask hm
    have row := valid i (by omega) b
    have prev := ih (fun j hj => valid j (by omega)) hk
    rw [totalStep _ b hk, totalStep _ b hk]
    cases b <;> simp only [Within, centers, allowance, rowRadius, Loss.add] at row prev ⊢ <;> omega

def pack (width price mask : Nat) : Nat := price * 2^width + mask

theorem unpack {n p m : Nat} (hm : m < 2^n) : pack n p m % 2^n = m := by
  simp [pack, Nat.mod_eq_of_lt hm]

/-- Separation of center keys by twice the uniform price allowance decides
    the actual lexicographic comparison, including equal first losses. -/
theorem separatedKeys {n p q a b m k e : Nat} (hm : m < 2^n) (hk : k < 2^n)
    (upper : p ≤ a + e) (lower : b ≤ q + e)
    (gap : pack n a m + (2*e) * 2^n < pack n b k) : AtMost p m q k := by
  have h₁ := Nat.mul_le_mul_right (2^n) upper
  have h₂ := Nat.mul_le_mul_right (2^n) lower
  rw [Nat.add_mul] at h₁ h₂
  rw [Nat.two_mul, Nat.add_mul] at gap
  apply (packedKey hm hk).mp
  simp only [Nat.shiftLeft_eq, pack] at *
  omega

end LossGate.Global
