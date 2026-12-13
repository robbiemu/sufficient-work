module

public import KVReads.Li.Cost.Oracle.Rational
public import KVReads.Li.Marks.Local

/-!
# The actual prefix comparison

The bound holds for every bit source, including all ones. In that case
the upper cell endpoint is exactly one, so its unreduced numerator needs
the endpoint bit. We price both comparisons even on an early decision.
-/

@[expose] public section

namespace KVReads.Li.Cost.Oracle

open SharedMarks.ChargedBits SharedMarks.ChargedRefinement

variable {m H l w : ℕ}

theorem prefix_range (x : ℕ → Bool) (l : ℕ) :
    0 ≤ readPrefix x l ∧ readPrefix x l < (2:ℤ)^l := by
  induction l with
  | zero => simp [readPrefix]
  | succ l ih =>
    rw [readPrefix, appendBit, pow_succ]
    split <;> omega

private theorem cell_operands (x : ℕ → Bool) (l : ℕ) :
    let s := cellBox l (readPrefix x l)
    Small l s.lo ∧ Small l s.hi := by
  obtain ⟨h₀,h₁⟩ := prefix_range x l
  let j := (readPrefix x l).toNat
  have hj : (j:ℤ) = readPrefix x l := Int.toNat_of_nonneg h₀
  rw [← hj] at h₁ ⊢
  have hu : j + 1 ≤ 2^l := by exact_mod_cast h₁
  simp only [cellBox, scale, Int.cast_natCast]
  exact ⟨dyadic (by omega) le_rfl,
    by simpa only [Nat.cast_add, Nat.cast_one] using dyadic hu le_rfl⟩

/-- The exact weak hit and strict miss branches of the executable. -/
def byProducts (s : Box) (q : ℚ × ℚ) : Option Bool :=
  if s.hi.num * q.1.den ≤ q.1.num * s.hi.den then some true
  else if q.2.num * s.lo.den < s.lo.num * q.2.den then some false else none

structure Comparison (x : ℕ → Bool) (l w : ℕ) (q : ℚ × ℚ) (result : Option Bool) : Prop where
  shifts : ∀ i ≤ l, 0 ≤ readPrefix x i ∧ readPrefix x i < (2:ℤ)^i
  prefixTop : readPrefix x l + 1 ≤ (2:ℤ)^l
  cell : let s := cellBox l (readPrefix x l)
         Small w s.lo ∧ Small w s.hi
  hit : Cross (2*w) (cellBox l (readPrefix x l)).hi q.1
  miss : Cross (2*w) q.2 (cellBox l (readPrefix x l)).lo
  branches : result = byProducts (cellBox l (readPrefix x l)) q

theorem compare (box : Marks.Boxes m H) (x : ℕ → Bool) (i : Fin m) (h : Fin H)
    (hl : l ≤ w) (hq : Small w (box l i h).1 ∧ Small w (box l i h).2) :
    Comparison x l w (box l i h) (Marks.compareAt box l i (readPrefix x l) h) := by
  obtain ⟨hu,hv⟩ := cell_operands x l
  refine ⟨fun j _ => prefix_range x j, (prefix_range x l).2, ⟨hu.weaken hl,hv.weaken hl⟩,
    cross hv hq.1 (by omega), cross hq.2 hu (by omega), ?_⟩
  simp only [Marks.compareAt, Marks.enclosure, certify, byProducts, Rat.le_iff, Rat.lt_iff]

end KVReads.Li.Cost.Oracle
