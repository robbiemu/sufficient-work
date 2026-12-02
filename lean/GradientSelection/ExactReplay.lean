module

/-! Exact signed numerators and both row normalizers in the opposite-embedding fixture. -/

@[expose] public section

namespace GradientSelection.ExactReplay

def dot (x y : Int × Int) : Int := x.1 * y.1 + x.2 * y.2
def normSq (x : Int × Int) : Int := dot x x

def direction : Int × Int := (1, 2)

def gradients (r : Int) : (Int × Int) × (Int × Int) := ((1, r), (-1, -r))

def gapNumerator (r : Int) : Int :=
  let (a, b) := gradients r
  dot a direction - dot b direction

def denominatorSquared (g : Int × Int) : Int := normSq g * normSq direction

def normalizers (r : Int) : Int × Int :=
  let (a, b) := gradients r
  (denominatorSquared a, denominatorSquared b)

theorem reviewFixture : gapNumerator (-1) = -2 ∧ gapNumerator 1 = 6 ∧
    normalizers (-1) = (10, 10) ∧ normalizers 1 = (10, 10) := by decide

def fields : List String :=
  [toString (gapNumerator (-1)), toString (gapNumerator 1),
    toString (normalizers (-1)).1, toString (normalizers (-1)).2,
    toString (normalizers 1).1, toString (normalizers 1).2]

end GradientSelection.ExactReplay
