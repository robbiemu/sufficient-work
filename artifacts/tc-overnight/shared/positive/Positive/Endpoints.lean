module

public import Positive.Probability

@[expose] public section

open Std Lean.Grind

namespace Positive

variable {R : Type} [Field R] [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

open Draw

def pair {T : Type} (a b : T) : Bool → T
  | false => a
  | true => b

def basis : Bool → Vec R := pair ⟨1,0⟩ ⟨0,1⟩

/-- The lows project (2,4) onto the line spanned by (1,1).
    On the highs the second word gives exactly (3,6). -/
def localBooks : Books R :=
  ⟨pair ⟨first l₁, first l₂⟩ ⟨first h₁, first h₂⟩,
    basis, pair ⟨3,0⟩ ⟨-2,1⟩⟩

def jointBooks : Books R :=
  ⟨pair ⟨first l₁, first h₂⟩ ⟨first h₁, first l₂⟩,
    basis, pair ⟨1410/1813,270/1813⟩ ⟨2510/5439,1445/5439⟩⟩

def jointBits : Encoding
  | l₁ => ⟨false,false,false⟩
  | l₂ => ⟨true,true,true⟩
  | h₁ => ⟨true,false,false⟩
  | h₂ => ⟨false,true,true⟩

theorem local_endpoint : Attains .separate (0 : R) 1 := by
  apply deterministic (b := localBooks) (local_allowed .separate)
  all_goals
    dsimp [firstSum, secondSum, sumFour, distSq, out₁, out₂, Mat.mul, localBits,
      localBooks, basis, pair, first, second, low, high] <;> grind

theorem joint_endpoint : Attains .joint (0 : R) (1565/7252) := by
  apply deterministic (b := jointBooks) (e := jointBits)
  · trivial
  all_goals
    dsimp [firstSum, secondSum, sumFour, distSq, out₁, out₂, Mat.mul, jointBits,
      jointBooks, basis, pair, first, second, low, high] <;> grind

end Positive
