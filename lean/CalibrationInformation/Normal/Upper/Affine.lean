module

public import CalibrationInformation.Normal.Upper.Enclosing
public import CalibrationInformation.Normal.Upper.Histogram
import Mathlib.Tactic.Ring

/-! For each group freeze one upper plane and one negative lower plane.
Each is an affine function of the public shift, digit sum and minimum digit. -/

@[expose] public section

namespace CalibrationInformation.Normal.Upper

open Finset

abbrev Bin := Fin 25

def face (b : Bin) : Bool := decide (0 < b.val)

def left (b : Bin) : ℕ := if b.val = 0 then 0 else 1+(b.val-1)*lastShift/24

def right (b : Bin) : ℕ := b.val*lastShift/24

theorem endpoints : ∀ b, left b ≤ right b := by decide +kernel

theorem covers_shifts {s : ℕ} (hs : s ≤ lastShift) :
    ∃ b : Bin, left b ≤ s ∧ s ≤ right b ∧ face b = decide (0 < s) := by
  by_cases h : s = 0
  · exact ⟨0,by simp [left,h],by simp [h],by simp [face,h]⟩
  let possible := univ.filter fun b : Bin ↦ s ≤ right b
  have hend : right (24 : Bin) = lastShift := by decide +kernel
  have ne : possible.Nonempty := ⟨24,mem_filter.mpr ⟨mem_univ _,hend ▸ hs⟩⟩
  let b := possible.min' ne
  have hi : s ≤ right b := (mem_filter.mp (min'_mem possible ne)).2
  have bp : 0 < b.val := by
    by_contra hn
    have he : b = 0 := Fin.ext (by omega)
    rw [he] at hi
    have hz : right 0 = 0 := rfl
    omega
  let prev : Bin := ⟨b.val-1,by omega⟩
  have cut : ¬s ≤ right prev := by
    intro hcut
    have minb : b ≤ prev := min'_le possible prev (mem_filter.mpr ⟨mem_univ _,hcut⟩)
    change b.val ≤ b.val-1 at minb
    omega
  have lr : left b = right prev+1 := by
    simp [left,right,prev,show b.val ≠ 0 by omega,Nat.add_comm]
  exact ⟨b,by omega,hi,by simp [face,bp,show 0 < s by omega]⟩

structure Line where
  base : ℤ
  shift : ℤ
  digits : ℤ
  smallest : ℤ
  deriving Inhabited, DecidableEq, Repr

def Line.atWord (l : Line) (s : ℕ) (w : Digits) : ℤ :=
  l.base + l.shift*s + l.digits*digitSum w + l.smallest*digitMin w

/-- Upper line from E + a G + b H, in the row plane's scaled units.
Passing the negated lower plane gives an upper line for the negative baseline. -/
def line (t useFace : Bool) (a b c : ℤ) : Line :=
  let constant := c-32*76*(a*startGain t+b*privateLow t)
  if useFace then
    ⟨constant, -1024*76*a, -1024*(a+b), 1024*76*max b 0⟩
  else
    ⟨constant-1024*76*(min 0 b)*topDigit,-1024*76*a,-1024*a,0⟩

theorem line_bounds (t useFace : Bool) (s : ℕ) (w : Digits) (e a b c h : ℤ)
    (hp : privateFloor t useFace w ≤ h ∧ h ≤ privateHigh t useFace w)
    (bound : e + 32*(a*gainSum t s w+b*h) ≤ c) :
    e ≤ (line t useFace a b c).atWord s w := by
  let endpoint := if 0 ≤ b then privateFloor t useFace w else privateHigh t useFace w
  have hc : b*endpoint ≤ b*h := by
    by_cases hb : 0 ≤ b
    · simpa [endpoint,hb] using mul_le_mul_of_nonneg_left hp.1 hb
    · simpa [endpoint,hb] using mul_le_mul_of_nonpos_left hp.2 (le_of_lt (lt_of_not_ge hb))
  calc
    e ≤ c-32*(a*gainSum t s w+b*endpoint) := by omega
    _ = _ := by
      by_cases hb : 0 ≤ b
      · cases useFace <;> simp [line,Line.atWord,privateFloor,privateHigh,endpoint,hb,gainSum] <;> ring
      · have hb' : b ≤ 0 := by omega
        cases useFace <;> simp [line,Line.atWord,privateHigh,endpoint,hb,gainSum,
          min_eq_right hb',max_eq_right hb'] <;> ring

/-- A pair of public lines plus one aligned baseline position. -/
def tick : ℤ := 256*32^2

def combine (u v : Line) : Line :=
  ⟨tick+u.base+v.base, u.shift+v.shift, u.digits+v.digits, u.smallest+v.smallest⟩

theorem combined_mass (u v : Line) (s : ℕ) (w : Digits) :
    (combine u v).atWord s w = tick + u.atWord s w + v.atWord s w := by
  unfold combine Line.atWord
  ring

/-- Twice the total mass of one bin, using the midpoint of its integer
shifts to avoid division in the arithmetic progression. -/
def groupMass (b : Bin) (l : Line) (m : Moments) : ℤ :=
  let steps : ℤ := (right b : ℤ)-(left b : ℤ)+1
  steps * (2*l.base*m.count + l.shift*m.count*((left b : ℤ)+right b) +
    2*l.digits*m.digits + 2*l.smallest*m.minima)

end CalibrationInformation.Normal.Upper
