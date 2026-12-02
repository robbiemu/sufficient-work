module


/-! Exact integer data for the opposite-embedding review fixture. -/

@[expose] public section

namespace GradientSelection.ExactReplay

def dot (x y : Int × Int) : Int := x.1 * y.1 + x.2 * y.2
def normSq (x : Int × Int) : Int := dot x x

def direction : Int × Int := (1, 2)

def gradients (r : Int) : (Int × Int) × (Int × Int) :=
  ((1, r), (-1, -r))

def gapNumerator (r : Int) : Int :=
  let (a, b) := gradients r
  dot a direction - dot b direction

def denominatorSquared (r : Int) : Int :=
  normSq (gradients r).1 * normSq direction

theorem reviewFixture :
    gapNumerator (-1) = -2 ∧ gapNumerator 1 = 6 ∧
      denominatorSquared (-1) = 10 ∧ denominatorSquared 1 = 10 := by decide

def fields : List String :=
  [toString (gapNumerator (-1)), toString (gapNumerator 1), toString (denominatorSquared 1)]

end GradientSelection.ExactReplay
