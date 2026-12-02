module

public import FixedGridQuantization.FiniteTernary
public import Mathlib.LinearAlgebra.Matrix.Notation
public import Mathlib.Data.Rat.Cast.Order
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Tactic.NormNum

/-! Rational replay of the ordered ternary catalogue and the fixed-axis seed. -/

@[expose] public section

open scoped Matrix BigOperators

namespace FixedGridQuantization.ExactReplay

abbrev RationalMatrix2 := Matrix (Fin 2) (Fin 2) ℚ

def rounding (x : ℚ) : ℚ :=
  if x < -(1 / 2 : ℚ) then -1 else if 1 / 2 < x then 1 else 0

def rounded (A : RationalMatrix2) : RationalMatrix2 := A.map rounding

def sqLoss (K Z : RationalMatrix2) : ℚ := ∑ i, ∑ j, (K i j - Z i j) ^ 2

def toReal (A : RationalMatrix2) : Matrix (Fin 2) (Fin 2) ℝ := A.map Rat.cast

theorem toReal_mul (A B : RationalMatrix2) : toReal (A * B) = toReal A * toReal B :=
  Matrix.map_mul (f := Rat.castHom ℝ)

theorem cast_rounding (x : ℚ) : ((rounding x : ℚ) : ℝ) = ternary (x : ℝ) := by
  have hhalf : ((1 / 2 : ℚ) : ℝ) = 1 / 2 := by norm_num
  have hn : x < -(1 / 2 : ℚ) ↔ (x : ℝ) < -(1 / 2 : ℝ) := by
    rw [← hhalf, ← Rat.cast_neg, Rat.cast_lt]
  have hp : (1 / 2 : ℚ) < x ↔ (1 / 2 : ℝ) < (x : ℝ) := by
    rw [← hhalf, Rat.cast_lt]
  simp only [rounding, ternary, ← hn, ← hp]
  split_ifs <;> norm_num

theorem toReal_rounding (A : RationalMatrix2) : toReal (rounded A) = roundMatrix (toReal A) := by
  ext i j
  exact cast_rounding (A i j)

theorem sqLoss_cast (K Z : RationalMatrix2) : ((sqLoss K Z : ℚ) : ℝ) =
    matrixLoss (toReal K) (toReal Z) := by
  simp only [sqLoss, matrixLoss, toReal, Matrix.map_apply, Rat.cast_sum, pow_two,
    Rat.cast_mul, Rat.cast_sub]

def ternaryMatrices : List RationalMatrix2 := do
  let levels := List.finRange 3
  let a ← levels
  let b ← levels
  let c ← levels
  let d ← levels
  pure (decodeTernary !![a, b; c, d])

def products : List RationalMatrix2 := do
  let A ← ternaryMatrices
  let B ← ternaryMatrices
  pure (A * B)

def seed : RationalMatrix2 := !![39 / 20, 13 / 10; 13 / 10, 39 / 20]
def seedFactor : RationalMatrix2 := !![1, 1; 3 / 2, 0]
def seedFactorInv : RationalMatrix2 := !![0, 2 / 3; 1, -2 / 3]

theorem boundaryFixture : rounding (-(1 / 2)) = 0 ∧ rounding (1 / 2) = 0 := by decide +kernel

def encodeProduct (Z : RationalMatrix2) : String :=
  String.intercalate "," ([Z 0 0, Z 0 1, Z 1 0, Z 1 1].map toString)

def fields : List String :=
  let Y := seedFactorInv * seed
  let decoded := rounded seedFactor * rounded Y
  [toString products.length, toString products.eraseDups.length,
    toString ((products.map (sqLoss seed)).foldl min 100), toString (sqLoss seed decoded),
    toString (decide (seedFactor * Y = seed)),
    toString (rounding (-(1 / 2))), toString (rounding (1 / 2)),
    String.intercalate ";" (products.map encodeProduct)]

end FixedGridQuantization.ExactReplay
