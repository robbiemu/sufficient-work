module

public import WalshSigns.Run
public import WalshSigns.ExactReplay.Walsh
public import Mathlib.Data.Rat.Sqrt
import Mathlib.Tactic

/-! The executable selector uses the same postorder traversal, cached means, comparisons,
and work counters as the real theorem. On this fixture the temperature is `2 log 2`,
the normalized inputs are halves, and the traversed cosh arguments are integer multiples
of `log 2`. Their values and the square roots of the row energy and width are rational. -/

@[expose] public section

namespace WalshSigns.ExactReplay.Selector

/-- Integer multiples of `log 2` have rational hyperbolic cosine. -/
def dyadicCosh? (a : ℚ) : Option ℚ :=
  if a.den = 1 then
    some (((2 : ℚ) ^ a.num + (2 : ℚ) ^ (-a.num)) / 2)
  else
    none

def dyadicCosh (a : ℚ) : ℚ :=
  match dyadicCosh? a with
  | some value => value
  | none => panic! s!"rational cosh requires an integral multiple of log 2, got {a}"

theorem dyadicCosh_integer (n : ℤ) :
    (dyadicCosh (n : ℚ) : ℝ) = Real.cosh ((n : ℝ) * Real.log 2) := by
  have h (z : ℤ) : Real.exp ((z : ℝ) * Real.log 2) = (2 : ℝ) ^ z := by
    rw [← Real.log_zpow, Real.exp_log (by positivity)]
  simp only [dyadicCosh, dyadicCosh?, Rat.den_intCast, ite_true, Rat.num_intCast,
    Rat.cast_div, Rat.cast_add, Rat.cast_zpow, Rat.cast_ofNat, Real.cosh_eq, h]
  rw [← neg_mul, ← Int.cast_neg, h]

/-- Return the nonnegative rational root when it squares to the input. -/
def rationalRoot? (a : ℚ) : Option ℚ :=
  let root := Rat.sqrt a
  if root * root = a then some root else none

theorem rationalRoot?_exact {a root : ℚ} (h : rationalRoot? a = some root) :
    0 ≤ root ∧ root * root = a := by
  by_cases exactSquare : Rat.sqrt a * Rat.sqrt a = a
  · have hRoot : Rat.sqrt a = root := by
      simpa only [rationalRoot?, exactSquare, ite_true, Option.some.injEq] using h
    subst root
    exact ⟨Rat.sqrt_nonneg a, exactSquare⟩
  · simp [rationalRoot?, exactSquare] at h

def rationalRoot (a : ℚ) : ℚ :=
  match rationalRoot? a with
  | some root => root
  | none => panic! s!"rational square root is undefined at {a}"

theorem rejectsInexactOracleInputs :
    dyadicCosh? (3 / 2) = none ∧ rationalRoot? 2 = none ∧ rationalRoot? (-1) = none := by
  decide +kernel

theorem exactOracleInputs :
    dyadicCosh? (-1) = some (5 / 4) ∧ rationalRoot? (4 / 9) = some (2 / 3) := by
  decide +kernel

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
