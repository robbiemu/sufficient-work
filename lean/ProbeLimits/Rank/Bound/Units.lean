module

public import ProbeLimits.Rank.Bound.Recurrences
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Scale-free forms of the recurrence inequalities. Every numerical comparison used
by the kernel is a comparison of natural numbers. -/

@[expose] public section

namespace ProbeLimits.Rank.Bound

open Finset

theorem rate_mono {a b : ℕ} (h : a ≤ b) : rate a ≤ rate b :=
  div_le_div_of_nonneg_right (by exact_mod_cast h) (by positivity)

theorem unit_pos : 0 < (unit : ℚ) := by exact_mod_cast (show 0 < unit by decide)

theorem rate_product {a b c : ℕ} (h : a * b ≤ c * unit) :
    rate a * rate b ≤ rate c := by
  have hu := unit_pos
  have hn : (a:ℚ) * b ≤ (c:ℚ) * unit := by exact_mod_cast h
  unfold rate
  field_simp
  exact hn.trans_eq (mul_comm _ _)

theorem rate_child {x a b c : ℕ} (h : x * unit + a * b ≤ c * unit) :
    rate x + rate a * rate b ≤ rate c := by
  have hu := unit_pos
  have hn : (x:ℚ) * unit + (a:ℚ) * b ≤ (c:ℚ) * unit := by exact_mod_cast h
  unfold rate
  field_simp
  exact hn.trans_eq (mul_comm _ _)

theorem rate_convex {p L a b c : ℕ}
    (h : (unit-p) * L * unit + p * (a*b) ≤ c * unit * unit) :
    (1-rate p) * rate L + rate p * (rate a * rate b) ≤ rate c := by
  have hu := unit_pos
  have hs : 1 - rate p ≤ rate (unit-p) := by
    rw [sub_le_iff_le_add]
    unfold rate
    rw [← add_div,one_le_div hu,← Nat.cast_add]
    exact_mod_cast (show unit ≤ unit-p+p by omega)
  refine (add_le_add (mul_le_mul_of_nonneg_right hs (rate_nonneg _)) le_rfl).trans ?_
  have hn : ((unit-p:ℕ):ℚ)* L * unit + (p:ℚ) * (a*b) ≤ (c:ℚ) * unit * unit := by
    exact_mod_cast h
  unfold rate
  field_simp
  linarith only [hn]

namespace Grid

/-- One bounded integer per edge count. These lanes encode untrusted candidate values
only. Their numerical interpretation is the very same projection in both the theorem
and the verifier. Correctness does not rely on how a candidate table was generated. -/
abbrev Data := List (List ℕ)

def digit (line m : ℕ) := (line >>> (64*m)) % (2^64)
def column (A : Data) (s d : ℕ) := ((A[s]?).getD [])[d]?.getD 0

def f (A : Data) (s m d : ℕ) := digit (column A s d) m
def index (i j : ℕ) := (i+j+1)^2 / 4 + min i j
def r (A : Data) (i j m d : ℕ) := digit (column A (index i j) d) m

theorem r_comm (A : Data) (i j m d : ℕ) : r A i j m d = r A j i m d := by
  simp only [r,index,add_comm i j,min_comm i j]

/-- Pack a candidate row. Even a malformed packing would have to pass the same
digit-by-digit verification before it could be used. -/
def pack (a : Array ℕ) := a.foldr (fun t acc ↦ t + (acc <<< 64)) 0

def ceil (x y : ℕ) := (x + y - 1) / y

end Grid

end ProbeLimits.Rank.Bound
