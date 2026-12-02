module

public import FixedGridQuantization.Ternary
public import Mathlib.LinearAlgebra.Matrix.Notation
public import Mathlib.Data.Rat.Cast.Order
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.NormNum

/-! Rational replay of the ternary catalogue and the fixed-axis matrix seed. -/

@[expose] public section

open scoped Matrix

namespace FixedGridQuantization.ExactReplay

structure RationalMatrix2 where
  a : ℚ
  b : ℚ
  c : ℚ
  d : ℚ
  deriving DecidableEq

namespace RationalMatrix2

def mul (p q : RationalMatrix2) : RationalMatrix2 :=
  ⟨p.a * q.a + p.b * q.c, p.a * q.b + p.b * q.d,
    p.c * q.a + p.d * q.c, p.c * q.b + p.d * q.d⟩

def rounding (x : ℚ) : ℚ :=
  if x < -(1 / 2 : ℚ) then -1 else if 1 / 2 < x then 1 else 0

def rounded (p : RationalMatrix2) : RationalMatrix2 :=
  ⟨rounding p.a, rounding p.b, rounding p.c, rounding p.d⟩

def sqLoss (p q : RationalMatrix2) : ℚ :=
  (p.a - q.a) ^ 2 + (p.b - q.b) ^ 2 + (p.c - q.c) ^ 2 + (p.d - q.d) ^ 2

noncomputable def toReal (p : RationalMatrix2) : Matrix (Fin 2) (Fin 2) ℝ :=
  !![(p.a : ℝ), p.b; p.c, p.d]

theorem toReal_mul (p q : RationalMatrix2) : (p.mul q).toReal = p.toReal * q.toReal := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [toReal, mul, Matrix.mul_apply, Fin.sum_univ_two]

theorem cast_rounding (x : ℚ) : ((rounding x : ℚ) : ℝ) = ternary (x : ℝ) := by
  have hhalf : ((1 / 2 : ℚ) : ℝ) = 1 / 2 := by norm_num
  have hn : x < -(1 / 2 : ℚ) ↔ (x : ℝ) < -(1 / 2 : ℝ) := by
    rw [← hhalf, ← Rat.cast_neg, Rat.cast_lt]
  have hp : (1 / 2 : ℚ) < x ↔ (1 / 2 : ℝ) < (x : ℝ) := by
    rw [← hhalf, Rat.cast_lt]
  simp only [rounding, ternary, ← hn, ← hp]
  split_ifs <;> norm_num

theorem toReal_rounding (p : RationalMatrix2) : p.rounded.toReal = roundMatrix p.toReal := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [toReal, rounded, cast_rounding]

theorem sqLoss_cast (p q : RationalMatrix2) : ((p.sqLoss q : ℚ) : ℝ) = matrixLoss p.toReal q.toReal := by
  simp only [sqLoss, matrixLoss, Fin.sum_univ_two, pow_two, Rat.cast_add, Rat.cast_mul, Rat.cast_sub, toReal]
  simp
  ring

end RationalMatrix2

def ternaryMatrices : List RationalMatrix2 := do
  let levels : List ℚ := [-1, 0, 1]
  let a ← levels
  let b ← levels
  let c ← levels
  let d ← levels
  pure ⟨a, b, c, d⟩

def products : List RationalMatrix2 := do
  let a ← ternaryMatrices
  let b ← ternaryMatrices
  pure (a.mul b)

def seed : RationalMatrix2 := ⟨39 / 20, 13 / 10, 13 / 10, 39 / 20⟩
def seedFactor : RationalMatrix2 := ⟨1, 1, 3 / 2, 0⟩
def seedFactorInv : RationalMatrix2 := ⟨0, 2 / 3, 1, -2 / 3⟩

def fields : List String :=
  let y := seedFactorInv.mul seed
  let decoded := seedFactor.rounded.mul y.rounded
  [toString products.length, toString products.eraseDups.length,
    toString ((products.map seed.sqLoss).foldl min 100),
    toString (seed.sqLoss decoded), toString (decide (seedFactor.mul y = seed))]

end FixedGridQuantization.ExactReplay
