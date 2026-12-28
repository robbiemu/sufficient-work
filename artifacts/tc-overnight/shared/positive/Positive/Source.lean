module

public import Positive.Challenge

@[expose] public section

open Std Lean.Grind

namespace Positive

variable {R : Type} [Field R] [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

open Draw

theorem source : Source R := by
  intro d
  cases d <;>
    simp only [weight, input₁, input₂, Vec.between, Mat.mul, Mat.det, first, second,
      low, high, Vec.mk.injEq] <;> (repeat' apply And.intro) <;> grind

/-- Both lows use weight bit false. The first private bit is the index
    of the draw within its group. The second private bit is the group. -/
def localBits : Encoding
  | l₁ => ⟨false,false,false⟩
  | l₂ => ⟨false,true,false⟩
  | h₁ => ⟨true,false,true⟩
  | h₂ => ⟨true,true,true⟩

theorem local_allowed (m : Access) : Allowed R localBits m := by
  cases m with
  | joint => trivial
  | separate =>
    classical
    refine ⟨fun X => if X.a.x < 360/399 then true else false,
            fun v => if v.x < 2 then false else true,
            fun w => if w.y < 2 then true else false, ?_⟩
    intro d
    cases d <;> simp only [localBits, weight, input₁, input₂, Message.mk.injEq] <;> grind

omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
theorem local_row {e : Encoding} (h : Allowed R e .separate) :
    (e l₁).i = (e l₂).i := by
  obtain ⟨i,j,k,he⟩ := h
  rw [he, he]
  rfl

end Positive
