module

public import FixedGridQuantization.ExactReplay

/-! Replay the explicit nested marginal law at the reviewed fixed-axis witness. -/

@[expose] public section

namespace GaugeFloors.ExactReplay

open FixedGridQuantization.ExactReplay

def t : ℚ := 7 / 16
def s : ℚ := 1 - t

def target : RationalMatrix2 := ⟨s, t, t, s⟩
def x : RationalMatrix2 := ⟨49 / 95, -17 / 95, 1, -1⟩
def y : RationalMatrix2 := ⟨23 / 16, 1, 1, t⟩

def leftLaw : List (RationalMatrix2 × ℚ) :=
  [(⟨1, -1, 1, -1⟩, 17 / 95), (⟨1, 0, 1, -1⟩, 32 / 95), (⟨0, 0, 1, -1⟩, 46 / 95)]

def rightLaw : List (RationalMatrix2 × ℚ) :=
  [(⟨1, 1, 1, 0⟩, s), (⟨1, 1, 1, 1⟩, t)]

def clipped (z : ℚ) : ℚ :=
  min 1 (max (-1) z)

def hasMarginals (factor : RationalMatrix2) (law : List (RationalMatrix2 × ℚ)) : Bool :=
  let expectation (select : RationalMatrix2 → ℚ) : ℚ :=
    (law.map fun (u, p) ↦ p * select u).foldl (· + ·) (0 : ℚ)
  law.all (fun (_, p) ↦ 0 ≤ p) &&
    (law.map Prod.snd).foldl (· + ·) (0 : ℚ) == 1 &&
    expectation (·.a) == clipped factor.a &&
    expectation (·.b) == clipped factor.b &&
    expectation (·.c) == clipped factor.c &&
    expectation (·.d) == clipped factor.d

def nestedRisk : ℚ :=
  let losses := leftLaw.flatMap fun (u, p) ↦ rightLaw.map fun (v, q) ↦
    p * q * target.sqLoss (u.mul v)
  losses.foldl (· + ·) (0 : ℚ)

def limitingRisk : ℚ := 4 * t ^ 2 + 2 * (1 - 2 * t) * t / s

def lawMatches : Bool :=
  x.mul y == target && hasMarginals x leftLaw && hasMarginals y rightLaw

theorem nestedFixture :
    lawMatches = true ∧ nestedRisk = 91 / 95 ∧ limitingRisk = 553 / 576 ∧ nestedRisk < limitingRisk := by
  decide +kernel

def fields : List String := [toString nestedRisk, toString limitingRisk, toString lawMatches]

end GaugeFloors.ExactReplay
