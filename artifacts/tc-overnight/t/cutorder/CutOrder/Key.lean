module

public import CutOrder.Challenge

@[expose] public section

open Std Lean.Grind

namespace CutOrder

/-- A finite root can be closed (true at the root) or open. -/
inductive Key (R : Type) where
  | always
  | root (x : R) (closed : Bool)
  | never

variable {R : Type} [LT R] [DecidableLT R]

/-- Sort by increasing root, putting closed before open at equal roots. -/
def Key.before : Key R → Key R → Bool
  | .always, _ => true
  | _, .never => true
  | .root x p, .root y q => decide (x < y) || (!decide (y < x) && (p || !q))
  | _, _ => false

def Key.passed (t : R) : Key R → Bool
  | .always => true
  | .root x closed => if closed then !decide (t < x) else decide (x < t)
  | .never => false

theorem Key.total (x y : Key R) : (x.before y || y.before x) = true := by
  cases x <;> cases y <;> simp [before] <;> grind

variable [LE R] [LawfulOrderLT R] [IsLinearOrder R]

theorem Key.trans (x y z : Key R) :
    x.before y = true → y.before z = true → x.before z = true := by
  cases x <;> cases y <;> cases z <;> simp [before] <;> grind

theorem Key.earlier (x y : Key R) (t : R) (h : x.before y = true) :
    y.passed t = true → x.passed t = true := by
  cases x <;> cases y <;> simp [before, passed] at * <;> grind

variable [Field R] [OrderedRing R]

def Row.key (r : Row R) : Key R :=
  if r.b < 0 then .root (-r.a / r.b) true
  else if 0 < r.b then .root (-r.a / r.b) false
  else if 0 < r.a then .always else .never

/-- Negating a negative-slope row includes the exact zero in its true set. -/
theorem Row.test_key (r : Row R) (t : R) (bit : Bool)
    (h : bit = true ↔ 0 < r.score t) :
    orient (decide (r.b < 0)) bit = r.key.passed t := by
  unfold score at h
  rcases LinearOrder.trichotomy r.b 0 with hn | hz | hp
  · have e : t < -r.a / r.b ↔ 0 < r.a + t * r.b := by
      rw [Field.div_eq_mul_inv, Field.IsOrdered.lt_mul_inv_iff_lt_mul_of_neg _ _ hn]
      grind
    rw [Bool.eq_iff_iff]
    simp [key, hn, orient, Key.passed, e]
    rw [Bool.eq_false_iff, ← h]
  · simp [key, hz, orient, Key.passed]
    grind
  · have e : -r.a / r.b < t ↔ 0 < r.a + t * r.b := by
      rw [Field.div_eq_mul_inv, Field.IsOrdered.mul_inv_lt_iff_lt_mul _ _ hp]
      grind
    have hn : ¬r.b < 0 := by grind
    rw [Bool.eq_iff_iff]
    simp [key, hn, hp, orient, Key.passed, h, e]

end CutOrder
