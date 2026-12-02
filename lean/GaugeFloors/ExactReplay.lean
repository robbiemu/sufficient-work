module

public import FixedGridQuantization.ExactReplay
public import GaugeFloors.Stochastic.Law
import Mathlib.Tactic.NormNum

/-! Replay the explicit nested adjacent law at the fixed-axis witness. -/

@[expose] public section

open scoped Matrix

namespace GaugeFloors.ExactReplay

open FixedGridQuantization.ExactReplay Stochastic

def t : ℚ := 7 / 16
def s : ℚ := 1 - t

def target : RationalMatrix2 := !![s, t; t, s]
def x : RationalMatrix2 := !![49 / 95, -17 / 95; 1, -1]
def y : RationalMatrix2 := !![23 / 16, 1; 1, t]

abbrev CodeLaw := List (Plane ℤ × ℚ)

def leftLaw : CodeLaw :=
  [(!![1, -1; 1, -1], 17 / 95), (!![1, 0; 1, -1], 32 / 95), (!![0, 0; 1, -1], 46 / 95)]

def rightLaw : CodeLaw := [(!![1, 1; 1, 0], s), (!![1, 1; 1, 1], t)]

def clipped (z : ℚ) : ℚ := min 1 (max (-1) z)

def adjacent (x : ℚ) (u : ℤ) : Prop :=
  u = 0 ∨ (u = 1 ∧ 0 < x) ∨ (u = -1 ∧ x < 0)
instance (x : ℚ) (u : ℤ) : Decidable (adjacent x u) := by unfold adjacent; infer_instance

theorem adjacent_cast (x : ℚ) (u : ℤ) : adjacent x u ↔ Adjacent (x : ℝ) u := by
  simp [adjacent, Adjacent, Rat.cast_pos, Rat.cast_lt_zero]

def hasMarginals (factor : RationalMatrix2) (law : CodeLaw) : Bool :=
  law.all (fun (_, p) ↦ 0 ≤ p) &&
    (law.map Prod.snd).sum == 1 &&
    law.all (fun (A, _) ↦ (List.finRange 2).all fun i ↦ (List.finRange 2).all fun j ↦
      decide (adjacent (factor i j) (A i j))) &&
    decide (∀ i j : Fin 2, (law.map fun (A, p) ↦ p * (A i j : ℚ)).sum = clipped (factor i j))

def nestedRisk : ℚ :=
  (leftLaw.flatMap fun (U, p) ↦ rightLaw.map fun (V, q) ↦
    p * q * sqLoss target ((U * V).map Int.cast)).sum

def limitingRisk : ℚ := 4 * t ^ 2 + 2 * (1 - 2 * t) * t / s

def lawMatches : Bool := x * y == target && hasMarginals x leftLaw && hasMarginals y rightLaw

theorem nestedFixture :
    lawMatches = true ∧ nestedRisk = 91 / 95 ∧ limitingRisk = 553 / 576 ∧ nestedRisk < limitingRisk := by
  decide +kernel

def invalidSupport : CodeLaw :=
  [(!![1, 0; 0, 0], 1/2), (!![-1, 0; 0, 0], 1/2)]

theorem rejectsNonadjacentFixture : hasMarginals 0 invalidSupport = false := by
  decide +kernel

def fields : List String :=
  [toString nestedRisk, toString limitingRisk, toString lawMatches,
    toString (hasMarginals 0 invalidSupport)]

end GaugeFloors.ExactReplay
