module

public import WalshSigns.Run
public import WalshSigns.ExactReplay.Walsh
import Mathlib.Data.Rat.Floor
import Mathlib.Tactic

/-! The executable selector uses the same postorder traversal, cached means, comparisons,
and work counters as the real theorem. On this fixture the temperature is `2 log 2`,
the normalized inputs are halves, and the traversed cosh arguments are integer multiples
of `log 2`. Their values and the square roots of the row energy and width are rational. -/

@[expose] public section

namespace WalshSigns.ExactReplay.Selector

/-- Integer multiples of `log 2` have rational hyperbolic cosine. -/
def dyadicCosh (a : ℚ) : ℚ :=
  let n := ⌊a⌋
  ((2 : ℚ) ^ n + (2 : ℚ) ^ (-n)) / 2

theorem dyadicCosh_integer (n : ℤ) :
    (dyadicCosh (n : ℚ) : ℝ) = Real.cosh ((n : ℝ) * Real.log 2) := by
  have h (z : ℤ) : Real.exp ((z : ℝ) * Real.log 2) = (2 : ℝ) ^ z := by
    rw [← Real.log_zpow, Real.exp_log (by positivity)]
  simp only [dyadicCosh, Int.floor_intCast, Rat.cast_div, Rat.cast_add,
    Rat.cast_zpow, Rat.cast_ofNat, Real.cosh_eq, h]
  rw [← neg_mul, ← Int.cast_neg, h]

/-- The fixture calls square root only on the perfect squares 0, 1 and 4. -/
def rationalRoot (a : ℚ) : ℚ := (a.num.natAbs.sqrt : ℚ) / a.den.sqrt

@[instance_reducible] def fixtureOracle : ScalarOracle ℚ := ⟨dyadicCosh, rationalRoot⟩

def four : WalshRunData ℚ 1 2 :=
  letI := fixtureOracle
  runWalshWith 2 2 (fun _ => 1) (fun _ _ => 1)

def zeroOne : WalshRunData ℚ 1 0 :=
  letI := fixtureOracle
  runWalshWith 2 0 (fun _ => 1) (fun _ _ => 0)

def signs {k m : ℕ} (run : WalshRunData ℚ m k) : List ℤ :=
  (vertices k).map fun j => if run.selected.maskTable.get j = 0 then 1 else -1

def output {k m : ℕ} (run : WalshRunData ℚ m k) (i : Fin m) : List ℚ :=
  (vertices k).map run.transformed[i].get

/-- The nontrivial shared shift flips the last sign of the flat row. The root
means and the work counts include both preparation and restoration as specified. -/
theorem four_fixture :
    signs four = [1, 1, 1, -1] ∧ output four 0 = [1, 1, 1, -1] ∧
    four.selected.means[0] = 17 / 8 ∧ four.selected.work = 81 ∧ four.work = 112 := by
  decide +kernel

/-- The zero row has norm zero, a positive singleton mask, and a zero output. -/
theorem zero_width_one :
    signs zeroOne = [1] ∧ output zeroOne 0 = [0] ∧ zeroOne.selected.means[0] = 1 ∧
    zeroOne.selected.work = 0 ∧ zeroOne.work = 10 := by decide +kernel

end WalshSigns.ExactReplay.Selector
