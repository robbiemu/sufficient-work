module

public import WordBudget.Challenge

@[expose] public section

open Std Lean.Grind

namespace WordBudget

variable {R : Type} [Field R] [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

/-- List the words in order false, true. -/
def pair {T : Type} (x y : T) : Bool → T
  | false => x
  | true => y

omit [LE R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
theorem exact_code {m : Access} (b : Books R) (e : Encoding) {x y : R}
    (h : e.allowed m) (hx : firstSum b e = 4*x) (hy : secondSum b e = 4*y) :
    Attains m x y := by
  refine ⟨b, ?_⟩
  rw [← hx, ← hy]
  exact Sums.pure e h

/-- X=0 and X=1 use the first weight. Y₂=0 and Y₂=1 use the
    same word in the second private field. -/
def approachEncoding : Encoding :=
  ⟨⟨false,false,true,true⟩, ⟨false,true,false,false⟩, ⟨false,false,false,true⟩⟩

def approachBooks {F : Type} [Field F] (t : F) : Books F :=
  ⟨pair t 4, pair 2 (4/t), pair 1 2⟩

theorem small_code (m : Access) {t : R} (h : 0 < t) :
    Attains m (t^2) (t^2/2) := by
  apply exact_code (approachBooks t) approachEncoding
  · cases m <;> simp [Encoding.allowed, approachEncoding]
  · simp only [firstSum, approachBooks, approachEncoding, pair]
    have ht : t * (4/t) = 4 := by grind
    rw [ht]
    grind
  · simp only [secondSum, approachBooks, approachEncoding, pair]
    grind

omit [LE R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
theorem separate_zero : Attains .separate (4 : R) 0 := by
  apply exact_code (⟨pair 0 4, pair 2 4, pair 1 2⟩ : Books R) approachEncoding
  · simp [Encoding.allowed, approachEncoding]
  all_goals simp only [firstSum, secondSum, approachEncoding, pair] <;> grind

omit [LE R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
theorem separate_cut : Attains .separate (0 : R) 2 := by
  apply exact_code (⟨pair 0 1, pair 8 4, pair 2 8⟩ : Books R)
    ⟨⟨false,true,true,true⟩, ⟨false,true,false,false⟩, ⟨false,false,false,true⟩⟩
  · simp [Encoding.allowed]
  all_goals simp only [firstSum, secondSum, pair] <;> grind

theorem joint_zero : Attains .joint ((10 : R)/3) 0 := by
  apply exact_code (⟨pair 1 2, pair (10/3) 8, pair 0 4⟩ : Books R)
    ⟨⟨false,false,false,true⟩, ⟨false,false,true,false⟩, ⟨false,false,true,true⟩⟩
  · trivial
  all_goals simp only [firstSum, secondSum, pair] <;> grind

theorem joint_cut : Attains .joint (0 : R) (4/3) := by
  apply exact_code (⟨pair 1 2, pair 0 4, pair (4/3) 4⟩ : Books R)
    ⟨⟨false,false,true,true⟩, ⟨false,true,true,true⟩, ⟨false,false,false,true⟩⟩
  · trivial
  all_goals simp only [firstSum, secondSum, pair] <;> grind

theorem approach (m : Access) {B ε : R} (hB : 0 < B) (hε : 0 < ε) :
    ∃ x, Feasible m B x ∧ x < ε := by
  have : ∃ t : R, 0 < t ∧ t < 1 ∧ t < B ∧ t < ε := by
    by_cases a : B ≤ ε
    · by_cases h : B ≤ 1
      · exact ⟨B/2, by grind⟩
      · exact ⟨1/2, by grind⟩
    · by_cases h : ε ≤ 1
      · exact ⟨ε/2, by grind⟩
      · exact ⟨1/2, by grind⟩
  obtain ⟨t, pt, lt, lb, le⟩ := this
  have := OrderedRing.mul_lt_mul_of_pos_left lt pt
  exact ⟨t^2, ⟨t^2/2, small_code m pt, by grind⟩, by grind⟩

end WordBudget
