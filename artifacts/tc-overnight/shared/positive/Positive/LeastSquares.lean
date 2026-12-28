module

public import Positive.Coordinates
public import Positive.Loss

@[expose] public section

open Std Lean.Grind

namespace Positive

variable {R : Type} [Field R] [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

/-- Distance paid when one second word must fit targets on both rows. -/
def PairBound (P Q : Mat R) (s t : Vec R) (k : R) : Prop :=
  ∀ w, k ≤ distSq (P.mul w) s + distSq (Q.mul w) t

def dotError (v a b : Vec R) : R := v.x*(a.x-b.x) + v.y*(a.y-b.y)

omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
private theorem shift (P : Mat R) (x w s : Vec R) :
    distSq (P.mul w) s =
      distSq (P.mul x) s + distSq (P.mul w) (P.mul x) +
      2*(w.x-x.x)*dotError P.a (P.mul x) s +
      2*(w.y-x.y)*dotError P.b (P.mul x) s := by
  dsimp [distSq, dotError, Mat.mul]
  grind

/-- Any solution of the normal equations gives a certified lower bound.
    The two additional squared distances are the entire excess. -/
theorem least_squares {P Q : Mat R} {s t : Vec R} {k : R} (x : Vec R)
    (ha : dotError P.a (P.mul x) s + dotError Q.a (Q.mul x) t = 0)
    (hb : dotError P.b (P.mul x) s + dotError Q.b (Q.mul x) t = 0)
    (val : distSq (P.mul x) s + distSq (Q.mul x) t = k) :
    PairBound P Q s t k := by
  intro w
  have excess : distSq (P.mul w) s + distSq (Q.mul w) t =
      k + distSq (P.mul w) (P.mul x) + distSq (Q.mul w) (Q.mul x) := by
    rw [shift P x w s, shift Q x w t]
    grind
  have := distSq_nonnegative (P.mul w) (P.mul x)
  have := distSq_nonnegative (Q.mul w) (Q.mul x)
  grind

theorem same_prediction (x : Vec R) : 5/2 ≤ distSq x low + distSq x high := by
  have := OrderedRing.sq_nonneg (a := 2*x.x-5)
  have := OrderedRing.sq_nonneg (a := x.y-5)
  dsimp [low, high, distSq]
  grind

private theorem matching {i j m n : Bool} (h : i ≠ j) (k : m ≠ n) :
    (i = m ∧ j = n) ∨ (i = n ∧ j = m) := by
  cases i <;> cases j <;> cases m <;> cases n <;> simp_all

/-- Each mixed row either uses both words or pays at least 5/2.
    When both rows use both words only two matchings are possible. -/
theorem mixed {P Q : Mat R} {k : R} (a b c d : R)
    (ll : PairBound P Q low low a) (lh : PairBound P Q low high b)
    (hl : PairBound P Q high low c) (hh : PairBound P Q high high d)
    (h0 : k ≤ 5/2) (h1 : k ≤ a+d) (h2 : k ≤ b+c) :
    Price P Q low high low high k := by
  intro w i j m n
  by_cases same : i = j
  · subst j
    have := same_prediction (P.mul (w i))
    have := distSq_nonnegative (Q.mul (w m)) low
    have := distSq_nonnegative (Q.mul (w n)) high
    grind
  by_cases same' : m = n
  · subst n
    have := same_prediction (Q.mul (w m))
    have := distSq_nonnegative (P.mul (w i)) low
    have := distSq_nonnegative (P.mul (w j)) high
    grind
  rcases matching same same' with ⟨rfl,rfl⟩ | ⟨rfl,rfl⟩
  · have := ll (w i)
    have := hh (w j)
    grind
  · have := lh (w i)
    have := hl (w j)
    grind

theorem Price.swap {P Q : Mat R} {s t u v : Vec R} {k : R}
    (h : Price P Q s t u v k) : Price P Q s t v u k := by
  intro w i j m n
  have := h w i j n m
  grind

end Positive
