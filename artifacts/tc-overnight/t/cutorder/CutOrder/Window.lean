module

public import CutOrder.Challenge

@[expose] public section

namespace CutOrder

variable {n : Nat} {c : Cache n} {q : Fin n → Bool}

/-- Every possible prefix length lies between lo and hi inclusive.
    The unclassified positions are lo through hi - 1. -/
structure Window (n : Nat) where
  lo : Nat
  hi : Nat
  valid : lo ≤ hi
  bound : hi ≤ n

def Window.full (n : Nat) : Window n := ⟨0, n, Nat.zero_le n, Nat.le_refl n⟩

def Window.mid (w : Window n) (h : w.lo < w.hi) : Fin n :=
  ⟨(w.lo + w.hi - 1) / 2, by have := w.bound; omega⟩

theorem Window.mid_mem (w : Window n) (h : w.lo < w.hi) :
    w.lo ≤ (w.mid h).val ∧ (w.mid h).val < w.hi := by
  simp [mid]
  omega

/-- Keep the right half for a true oriented bit and the left half otherwise. -/
def Window.keep (w : Window n) (h : w.lo < w.hi) (bit : Bool) : Window n :=
  let m := w.mid h
  if bit then ⟨m.val + 1, w.hi, (w.mid_mem h).2, w.bound⟩
  else ⟨w.lo, m.val, (w.mid_mem h).1, Nat.le_of_lt m.isLt⟩

theorem Window.halves (w : Window n) (h : w.lo < w.hi) (bit : Bool)
    {d : Nat} (size : w.hi - w.lo < 2 ^ (d + 1)) :
    (w.keep h bit).hi - (w.keep h bit).lo < 2 ^ d := by
  rw [Nat.pow_succ] at size
  cases bit <;> simp [keep, mid] <;> omega

theorem Window.shrinks (w : Window n) (h : w.lo < w.hi) (bit : Bool) (j : Fin n)
    (left : (w.keep h bit).lo ≤ j.val) (right : j.val < (w.keep h bit).hi) :
    w.lo ≤ j.val ∧ j.val < w.hi ∧ j ≠ w.mid h := by
  have := w.mid_mem h
  cases bit <;> simp [keep] at left right <;> omega

def Window.Known (w : Window n) (c : Cache n) (q : Fin n → Bool) : Prop :=
  (∀ j : Fin n, j.val < w.lo → c.test q j = true) ∧
  (∀ j : Fin n, w.hi ≤ j.val → c.test q j = false)

theorem Window.start (c : Cache n) (q : Fin n → Bool) : (full n).Known c q := by
  constructor <;> intro j <;> simp [full] <;> omega

theorem Window.advance {w : Window n} (known : w.Known c q)
    (mono : c.Monotone q) (h : w.lo < w.hi) :
    (w.keep h (c.test q (w.mid h))).Known c q := by
  simp only [keep]
  split
  · next yes =>
      refine ⟨?_, known.2⟩
      intro j left
      change j.val < (w.mid h).val + 1 at left
      by_cases lt : j < w.mid h
      · exact mono j _ lt yes
      · have eq : j = w.mid h := by omega
        exact eq.symm ▸ yes
  · next no =>
      refine ⟨known.1, ?_⟩
      intro j right
      change (w.mid h).val ≤ j.val at right
      apply Bool.eq_false_iff.mpr
      intro yes
      by_cases lt : w.mid h < j
      · exact no (mono _ j lt yes)
      · have eq : j = w.mid h := by omega
        exact no (eq ▸ yes)

theorem Window.finish {w : Window n} (known : w.Known c q) (closed : ¬w.lo < w.hi) :
    c.Prefix q w.lo := by
  refine ⟨Nat.le_trans w.valid w.bound, ?_⟩
  intro j
  by_cases left : j.val < w.lo
  · simp [left, known.1 j left]
  · simp [left, known.2 j (by omega)]

end CutOrder
