module

public import CalibrationInformation.Normal.Lower.Early.FillFields
import Mathlib.Tactic.Linarith

/-! Bound each move of one BF16 field using the largest regular and special
targets on the column. At the endpoint the repeated rows alone supply the
stated growth, because the fill points in the sign of their private inputs. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower.Early

open Finset

def lossAt (t : Bool) (d : LowDigits) (s : Stage) (n v : ℕ) : ℤ :=
  ticks t d (stageCol s) (signedInputs t (front s n v))

private theorem product_bound {a b A B : ℤ} (ha : |a| ≤ A) (hb : |b| ≤ B) : a*b ≤ A*B :=
  calc
    _ ≤ |a*b| := le_abs_self _
    _ = |a| * |b| := abs_mul ..
    _ ≤ _ := mul_le_mul ha hb (abs_nonneg _) ((abs_nonneg _).trans ha)

private theorem square_step {a b B D : ℤ} (ha : |a| ≤ B) (hb : |b| ≤ B) (hd : |b-a| ≤ D) :
    b^2-a^2 ≤ 2*B*D := by
  calc
    _ = (b+a)*(b-a) := by ring
    _ ≤ (B+B)*D := product_bound ((abs_add_le b a).trans (add_le_add hb ha)) hd
    _ = _ := by ring

theorem loss_step (t : Bool) (d : LowDigits) (s : Stage) {n k : ℕ}
    (hn : n < count s) (hk : k < lastLevel s) :
    lossAt t d s n (level (k+1)) - lossAt t d s n (level k) ≤ jump s := by
  let x := front s n (level k)
  let y := front s n (level (k+1))
  let p := sign t * initial t d (stageCol s)
  have hₙ : n < 548 := lt_of_lt_of_le hn (count_le s)
  have hstep := level_step hk
  have hv : |(level (k+1) : ℤ)-level k| ≤ gap s := by
    rw [abs_le]
    omega
  have diffBound (w : Position → ℤ) (W : ℤ) (hw : |w ⟨n,hₙ⟩| ≤ W) :
      |weighted w y-weighted w x| ≤ W*(gap s : ℤ) := by
    rw [weighted_front_step s w hₙ, abs_mul]
    exact mul_le_mul hw hv (abs_nonneg _) ((abs_nonneg _).trans hw)
  have dx := diffBound regularWeight 491520 (field_weights _).1
  have dy := diffBound offsetField 528384 (field_weights _).2
  have hx := bounds_front s hn (level_le hk.le)
  have hy := bounds_front s hn (level_le hk)
  have reg := square_step hx.1 hy.1 dx
  have sp := square_step hx.2 hy.2 dy
  have hp := initial_bounds t d s
  have pc : |p| ≤ (52*76)*(initialCap s : ℤ) := by simpa only [p, abs_of_nonneg hp.1] using hp.2
  have lin := product_bound pc dx
  calc
    _ = (52*76)*((weighted regularWeight y)^2-(weighted regularWeight x)^2) +
        2*(p*(weighted regularWeight y-weighted regularWeight x)) +
        ((weighted offsetField y)^2-(weighted offsetField x)^2) := by
      unfold lossAt
      simp only [ticks_signed]
      dsimp only [p,x,y]
      ring
    _ ≤ (52*76)*(2*(regularCap s : ℤ)*(491520*gap s)) +
        2*((52*76)*(initialCap s : ℤ)*(491520*gap s)) + 2*(specialCap s : ℤ)*(528384*gap s) :=
      add_le_add (add_le_add (mul_le_mul_of_nonneg_left reg (by decide))
        (mul_le_mul_of_nonneg_left lin (by decide))) sp
    _ = _ := by push_cast [jump]; ring

theorem loss_begin (t : Bool) (d : LowDigits) (s : Stage) : lossAt t d s 0 0 = 0 := by
  simp [lossAt, ticks_signed, front_begin, weighted]

theorem loss_next (t : Bool) (d : LowDigits) (s : Stage) (n : ℕ) :
    lossAt t d s n (level (lastLevel s)) = lossAt t d s (n+1) 0 := by
  rw [lossAt, level_last, front_next]
  rfl

theorem loss_end (t : Bool) (d : LowDigits) (s : Stage) :
    (growth s : ℤ) ≤ lossAt t d s (count s) 0 := by
  simp only [lossAt, ticks_signed, full_displacement, growth, Nat.cast_mul, Nat.cast_pow,
    Nat.cast_ofNat]
  have h := mul_nonneg (initial_bounds t d s).1 (Int.natCast_nonneg (regularCap s))
  nlinarith only [h, sq_nonneg (weighted offsetField (front s (count s) 0))]

end CalibrationInformation.Normal.Lower.Early
