module

public import CyclicCover.Grid
public import CyclicCover.Step

/-! Choose a branch using only the second width and the number of modes. -/

@[expose] public section

namespace CyclicCover

/-- For positive d and b this is the ceiling of d/b. -/
def rows (d b : Nat) : Nat := (d - 1) / b + 1

def design (d m b : Nat) : Layout :=
  let k := m * b / d
  let q := rows d b
  if k * q ≤ m then grid d k q else step d m q

def locate (d m b : Nat) : Selector :=
  let k := m * b / d
  let q := rows d b
  if k * q ≤ m then gridPick d k q else stepPick d m k q

theorem rows_spec {d b : Nat} (hd : 0 < d) (hb : 0 < b) (n : Nat) :
    rows d b ≤ n ↔ d ≤ b * n := by
  change (d - 1) / b < n ↔ _
  rw [Nat.div_lt_iff_lt_mul hb, Nat.mul_comm n b]
  omega

theorem sufficient {d m a b : Nat} (hd : 0 < d) (bounds : Bounds d m a b) :
    Selects d m a b (design d m b) (locate d m b) := by
  obtain ⟨ha, hb⟩ := bounds
  have bpos := Nat.pos_of_mul_pos_right (Nat.lt_of_lt_of_le hd hb)
  have qpos : 0 < rows d b := Nat.succ_pos _
  have hk := Nat.pos_of_mul_pos_left (Nat.lt_of_lt_of_le hd ha)
  have hm := Nat.pos_of_mul_pos_right (Nat.lt_of_lt_of_le hk (Nat.div_le_self _ _))
  unfold design locate
  dsimp only
  split
  · rename_i slots
    exact grid_selects hd ha ((rows_spec hd bpos _).mp (Nat.le_refl _)) slots
  · rename_i slots
    apply step_selects hd hm qpos _ _ (Nat.le_of_not_ge slots)
    · rw [Nat.mul_comm a m]
      exact (Nat.le_div_iff_mul_le hd).mp ((rows_spec hd bpos _).mpr hb)
    · rw [Nat.mul_comm b m]
      exact Nat.div_mul_le_self _ _

end CyclicCover
