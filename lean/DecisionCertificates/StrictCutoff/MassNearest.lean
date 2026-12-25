module

public import DecisionCertificates.StrictCutoff.MassRange

/-! Nearest rounding on a finite dyadic set. For 0 ≤ x ≤ 2^40 the chosen
set includes the binary64 words needed at x, including subnormals. Either
choice at a midpoint is allowed. The theorem concerns the real values of
the words and does not model byte encodings or compiler evaluation. -/

@[expose] public section

namespace DecisionCertificates.StrictCutoff.Mass

open Std Lean.Grind OrderedRing Field.IsOrdered

variable {α : Type} [Field α] [LE α] [LT α] [IsLinearOrder α]
  [LawfulOrderLT α] [OrderedRing α]

attribute [local instance 100] Semiring.natCast

/-- k/2^e, with up to 53 significant bits and a dyadic unit no smaller
than 2^-1074. Including k=2^53 makes endpoint representation convenient. -/
def Word (y : α) : Prop :=
  ∃ k e : Nat, k ≤ 9007199254740992 ∧ e ≤ 1074 ∧ y*(2:α)^e = (k : α)

/-- Every closed interval centered at x containing a word also contains
the rounded value. The rounded value itself must be a word. -/
structure Nearest (r : α → α) : Prop where
  attained : ∀ {x : α}, 0 ≤ x → x ≤ (2:α)^40 → Word (r x)
  closest : ∀ {x y b : α}, 0 ≤ x → x ≤ (2:α)^40 → Word y → x-b ≤ y → y ≤ x+b →
    x-b ≤ r x ∧ r x ≤ x+b

variable {r : α → α} {x y : α}

theorem Nearest.exact (model : Nearest r) (hx : 0 ≤ x) (cap : x ≤ (2:α)^40)
    (word : Word x) : r x = x := by
  have h := model.closest (b := 0) hx cap word (by grind) (by grind)
  exact le_antisymm (by grind) (by grind)

theorem Nearest.mono (model : Nearest r) (hx : 0 ≤ x) (hxy : x ≤ y) (hy : y ≤ (2:α)^40) :
    r x ≤ r y := by
  have cx := le_trans hxy hy
  have ly := le_trans hx hxy
  have wx := model.attained hx cx
  have wy := model.attained ly hy
  have left : y ≤ r x → y-(r x-y) ≤ r y := fun h =>
    (model.closest (b := r x-y) ly hy wx (by grind) (by grind)).1
  have left' : r x ≤ y → r x ≤ r y := by
    intro h
    have := model.closest (b := y-r x) ly hy wx (by grind) (by grind)
    grind
  have right : r y ≤ x → r x ≤ x+(x-r y) := fun h =>
    (model.closest (b := x-r y) hx cx wy (by grind) (by grind)).2
  have right' : x ≤ r y → r x ≤ r y := by
    intro h
    have := model.closest (b := r y-x) hx cx wy (by grind) (by grind)
    grind
  by_cases h : x = y
  · rw [h]; exact le_refl _
  · rcases le_total (a := r x) (b := y) with h₁ | h₁
    · exact left' h₁
    rcases le_total (a := x) (b := r y) with h₂ | h₂
    · exact right' h₂
    have := left h₁
    have := right h₂
    grind

/-- Stop at the first scaling which reaches 2^52. -/
private theorem binade (cap : x ≤ (2:α)^53) (n : Nat) (stop : (2:α)^52 ≤ (2:α)^n*x) :
    ∃ e : Nat, e ≤ n ∧ (2:α)^52 ≤ (2:α)^e*x ∧ (2:α)^e*x ≤ (2:α)^53 := by
  induction n with
  | zero => exact ⟨0, Nat.le_refl _, stop, by grind⟩
  | succ n ih =>
    by_cases h : (2:α)^52 ≤ (2:α)^n*x
    · obtain ⟨e, he, lo, hi⟩ := ih h
      exact ⟨e, Nat.le_succ_of_le he, lo, hi⟩
    · refine ⟨n+1, Nat.le_refl _, stop, ?_⟩
      rw [Semiring.pow_succ]
      grind

/-- Select an integer within half a unit. The induction is symbolic. -/
private theorem adjacent (hx : 0 ≤ x) (n : Nat) (cap : x ≤ (n : α)) :
    ∃ k : Nat, k ≤ n ∧ x-1/2 ≤ (k : α) ∧ (k : α) ≤ x+1/2 := by
  induction n with
  | zero => exact ⟨0, Nat.le_refl _, by grind, by grind⟩
  | succ n ih =>
    by_cases h : x ≤ (n : α)
    · obtain ⟨k, hk, lo, hi⟩ := ih h
      exact ⟨k, Nat.le_succ_of_le hk, lo, hi⟩
    · by_cases h' : x ≤ (n : α)+1/2
      · exact ⟨n, Nat.le_succ _, by grind, by grind⟩
      · exact ⟨n+1, Nat.le_refl _, by grind, by grind⟩

private theorem pow_pos (n : Nat) : 0 < (2:α)^n := by
  induction n with
  | zero => rw [Semiring.pow_zero]; exact zero_lt_one
  | succ n ih =>
    rw [Semiring.pow_succ]
    exact mul_pos ih (by grind)

/-- A word lies within u·x for every normal input in the stated range. -/
theorem adjacent_word (lo : 1 ≤ (2:α)^1022*x) (hi : x ≤ (2:α)^40) :
    ∃ y : α, Word y ∧ x-u α*x ≤ y ∧ y ≤ x+u α*x := by
  obtain ⟨e, he, lower, upper⟩ := binade (x := x) (by grind) 1074 (by grind)
  obtain ⟨k, hk, bl, bh⟩ := adjacent (x := (2:α)^e*x) (by grind) 9007199254740992 (by grind)
  have pos : 0 < (2:α)^e := pow_pos e
  let y := (k:α) / (2:α)^e
  have eq : y*(2:α)^e = (k : α) := Field.div_mul_cancel (Preorder.ne_of_gt pos)
  refine ⟨y, ⟨k, e, hk, he, eq⟩, ?_, ?_⟩ <;>
    rw [← mul_le_mul_iff_of_pos_right pos, eq] <;> unfold u <;> grind

theorem Nearest.normal (model : Nearest r) (lo : 1 ≤ (2:α)^1022*x) (hi : x ≤ (2:α)^40) :
    Rounded r x := by
  obtain ⟨y, word, bl, bh⟩ := adjacent_word lo hi
  have h := model.closest (by grind) hi word bl bh
  unfold Rounded
  grind

private theorem pow_mono {s t : Nat} (h : s ≤ t) : (2:α)^s ≤ (2:α)^t := by
  induction h with
  | refl => exact le_refl _
  | @step n h ih =>
    have hn : 0 < (2:α)^n := pow_pos n
    rw [Semiring.pow_succ _ n]
    grind

/-- A word of size at least 2^-111 has room for nine more denominator
bits. Otherwise k = x·2^e would exceed the allowed significand range. -/
theorem Word.scale (w : Word x) (lo : 1 ≤ (2:α)^111*x) : Word (x/512) := by
  obtain ⟨k, e, hk, he, eq⟩ := w
  have small : e ≤ 164 := by
    apply Nat.le_of_not_lt
    intro h
    have low := mul_le_mul_of_nonneg_left
      (pow_mono (α := α) (show 165 ≤ e by omega)) (show 0 ≤ x by grind)
    have hi := natCast_le_natCast_of_le (R := α) _ _ hk
    grind
  refine ⟨k, e+9, hk, by omega, ?_⟩
  rw [Semiring.pow_add]
  grind

theorem Nearest.scale (model : Nearest r) (lo : 1 ≤ (2:α)^110*x) (hi : x ≤ (2:α)^40) :
    r (r x / 512) = r x / 512 := by
  obtain ⟨hl, hu⟩ := model.normal (by grind) hi
  unfold u at hl hu
  have word := model.attained (by grind) hi
  exact model.exact (by grind) (by grind) (word.scale (by grind))

theorem Nearest.arithmetic (model : Nearest r) : Binary64 r where
  zero := model.exact (by grind) (by grind) ⟨0, 0, by decide, by decide, by grind⟩
  one := model.exact (by grind) (by grind) ⟨1, 0, by decide, by decide, by grind⟩
  mono := model.mono
  normal := model.normal
  scale := model.scale

/-- The arithmetic hypotheses imply the local kernel obligations and a
strict ratio bound, including at both endpoints of the span guard. -/
theorem Nearest.mass (model : Nearest r) (E : Exp α) {m low z : α}
    (row : Row m low z) (span : r (m-low) ≤ 256) :
    let value := Mass.mass r m z
    let exact := E.exp (z-m)
    1 ≤ (2:α)^448*value ∧ value ≤ 1 ∧
    value < exact * (1 + tolerance α) ∧ exact < value * (1 + tolerance α) ∧
    ∀ x radius, x ≤ z + radius → z ≤ x + radius →
      Near E value (E.exp (x-m)) (tolerance α + radius) := by
  obtain ⟨hg, hs, lo, hi⟩ := model.arithmetic.range row span
  obtain ⟨_, upper, lower, result⟩ := solve E r m low z hg hs
  exact ⟨lo, hi, upper, lower, result⟩

end DecisionCertificates.StrictCutoff.Mass
