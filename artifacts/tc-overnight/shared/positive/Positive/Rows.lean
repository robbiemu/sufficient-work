module

public import Positive.Challenge

@[expose] public section

open Std Lean.Grind

namespace Positive

variable {R : Type} [Field R] [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

open Draw

/-- The four messages in order by row and private slot, after putting
    the first message at top left. Nothing constrains the second slot. -/
def Layout (a b c d : Message) : Prop :=
  b.i = a.i ∧ c.i = (!a.i) ∧ d.i = (!a.i) ∧
  b.j = (!a.j) ∧ c.j = a.j ∧ d.j = (!a.j)

def Message.cell (a : Message) := (a.i,a.j)

private theorem choices (a b : Message) (h : a.cell ≠ b.cell) :
    (b.i = a.i ∧ b.j = (!a.j)) ∨
    (b.i = (!a.i) ∧ b.j = a.j) ∨
    (b.i = (!a.i) ∧ b.j = (!a.j)) := by
  have bit (x y : Bool) : y = x ∨ y = (!x) := by cases x <;> cases y <;> simp
  have := bit a.i b.i
  have := bit a.j b.j
  unfold Message.cell at h
  grind

theorem six_layouts {a b c d : Message}
    (ab : a.cell ≠ b.cell) (ac : a.cell ≠ c.cell) (ad : a.cell ≠ d.cell)
    (bc : b.cell ≠ c.cell) (bd : b.cell ≠ d.cell) (cd : c.cell ≠ d.cell) :
    Layout a b c d ∨ Layout a b d c ∨ Layout a c b d ∨
    Layout a c d b ∨ Layout a d b c ∨ Layout a d c b := by
  have := choices a b ab
  have := choices a c ac
  have := choices a d ad
  unfold Message.cell at bc bd cd
  unfold Layout
  grind (splits := 20)

theorem exact_layouts {b : Books R} {e : Encoding}
    (h : ∀ d, out₁ b (e d) = first d) :
    Layout (e l₁) (e l₂) (e h₁) (e h₂) ∨ Layout (e l₁) (e l₂) (e h₂) (e h₁) ∨
    Layout (e l₁) (e h₁) (e l₂) (e h₂) ∨ Layout (e l₁) (e h₁) (e h₂) (e l₂) ∨
    Layout (e l₁) (e h₂) (e l₂) (e h₁) ∨ Layout (e l₁) (e h₂) (e h₁) (e l₂) := by
  have diff {d f : Draw} (ne : (first (R := R) d).x ≠ (first (R := R) f).x) :
      (e d).cell ≠ (e f).cell := by
    intro eq
    obtain ⟨i,j⟩ := Prod.mk.inj eq
    apply ne
    rw [← h d, ← h f]
    unfold out₁
    rw [i,j]
  apply six_layouts <;> apply diff <;> dsimp [first] <;> grind

end Positive
