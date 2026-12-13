module

public import KVReads.Li.Reader.Lists
public import KVReads.Li.Accuracy

/-! # The words in a completed response

Use only the explicit window and the reported IDs. Both the coordinate
word and its arithmetic receipt come from the common integer sums.
The rational mean serves as the bridge to the statistical theorem. -/

@[expose] public section

namespace KVReads.Li

open Moments.Parity (FiniteBF16)
open SharedMarks.ChargedWords (Word decoded values mean rms)
open Halfspace (precision lookup lookup_ofFn)

abbrev Values (B m : ℕ) := Address B m → Fin 128 → FiniteBF16

structure Answer (B m : ℕ) where
  ids : Finset (Address B m)
  coordinates : Vector (Word × ℕ) 128

abbrev Answers (B m H : ℕ) := Vector (Answer B m) H

variable {B m H : ℕ}

def Answer.words (a : Answer B m) : Fin 128 → Word := fun j => (lookup a.coordinates j).1

def Answer.work (a : Answer B m) := ∑ j, (lookup a.coordinates j).2

def reported (a : Answers B m H) (h : Fin H) := (lookup a h).ids

def approximant (s : Scores B m H) (v : Summary B H) (h : Fin H) (a : Address B m) :=
  (Weight.interval (v.shift h - s h a) (precision (B*m))).1

def scaled (s : Scores B m H) (v : Summary B H) (g : Grid H) (h : Fin H) (a : Address B m) :=
  Weight.lower (v.shift h - s h a) (precision (B*m)) * (g h).k

/-- Enumerate each list once before invoking the coordinate reductions. -/
def issue (s : Scores B m H) (v : Summary B H) (g : Grid H)
    (R : Window B m) (V : Values B m) (w : ℕ) (r : Reports B m H) : Answers B m H :=
  let W := addresses R
  Vector.ofFn fun h =>
    let S := hits R r h
    let out := Accuracy.integerRun W S w (g h).s (scaled s v g h) V
    ⟨S, Vector.ofFn out⟩

theorem issued_lists (s : Scores B m H) (v : Summary B H) (g : Grid H)
    (R : Window B m) (V : Values B m) (w : ℕ) (r : Reports B m H) :
    reported (issue s v g R V w r) = hits R r := by
  funext h
  simp only [reported, issue, lookup_ofFn]

theorem scaled_eq (s : Scores B m H) (v : Summary B H) {g : Grid H} (hg : Grid.Valid g)
    (h : Fin H) (a : Address B m) :
    (scaled s v g h a:ℚ) / ((↑(2^precision (B*m) * (g h).k : ℕ)):ℚ) = approximant s v h a := by
  have := (hg h).2
  simp only [scaled, approximant, Weight.interval, Nat.cast_mul, Nat.cast_pow, Nat.cast_ofNat]
  rw [mul_div_mul_right _ _ (by positivity)]

theorem issued_words (s : Scores B m H) (v : Summary B H) {g : Grid H} (hg : Grid.Valid g)
    (R : Window B m) (V : Values B m) (w : ℕ) (r : Reports B m H) (h : Fin H) :
    (lookup (issue s v g R V w r) h).words =
      Accuracy.emit (addresses R) (hits R r h) ((g h).threshold (precision (B*m)))
        (approximant s v h) V := by
  have hQ : 0 < 2^precision (B*m) * (g h).k := Nat.mul_pos (by positivity) (hg h).2
  funext j
  simp only [issue, Answer.words, lookup_ofFn]
  rw [Accuracy.integerRun_word _ _ _ _ _ _ _ hQ, funext (scaled_eq s v hg h)]
  simp only [Level.threshold, Nat.cast_mul, Nat.cast_pow, Nat.cast_ofNat]

variable [NeZero B] [NeZero m] {s : Scores B m H} {v : Summary B H}

def Accurate (s : Scores B m H) (V : Values B m) (a : Answers B m H) : Prop :=
  ∀ h, ‖decoded (lookup a h).words - mean (weights s h) (values V)‖ ≤
    rms (weights s h) (values V) / 20

theorem Sound.approx (hv : Sound s v) (h : Fin H) (a : Address B m) :
    (approximant s v h a:ℝ) ≤ weights s h a ∧
      weights s h a - (approximant s v h a:ℝ) ≤ 2 / 2^precision (B*m) := by
  simp only [approximant, hv.exact, Weight.interval, weights, deficit,
    Rat.cast_div, Rat.cast_natCast, Rat.cast_pow, Rat.cast_ofNat]
  exact Weight.lower_bounds (deficit_nonneg s h a) _

theorem Sound.loss (hv : Sound s v) (h : Fin H) :
    ∑ a, (weights s h a - (approximant s v h a:ℝ)) ≤
      (1 / 1024 : ℝ)^2 * ∑ a, weights s h a := by
  refine Accuracy.loss_of_precision (mass_ge_one s h) (fun a => ?_)
  simpa [Address, precision] using (hv.approx h a).2

end KVReads.Li
