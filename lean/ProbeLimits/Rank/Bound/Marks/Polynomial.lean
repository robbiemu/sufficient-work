module

public import ProbeLimits.Rank.Bound.Marks.Positions
import Mathlib.Tactic.IntervalCases

/-! The first seven coefficients of the kept-row product. A state may have several
incomparable vectors. Dropping a vector is sound precisely when another vector
dominates it in every coefficient used by subsequent multiplications. -/

@[expose] public section

namespace ProbeLimits.Rank.Bound.Marks

open Finset

def value (p : Finset ℕ) (k : ℕ) : ℕ :=
  ∑ s ∈ p.powersetCard k, ∏ t ∈ s, weight t

theorem cast_value (p : Finset ℕ) (k : ℕ) :
    (value p k : ℚ) = elem (fun t ↦ (weight t : ℚ)) p k := by
  simp [value,elem]

@[simp] theorem value_zero (p : Finset ℕ) : value p 0 = 1 := by simp [value]

theorem value_insert {p : Finset ℕ} {t : ℕ} (ht : t ∉ p) (k : ℕ) :
    value (insert t p) (k+1) = value p (k+1) + weight t * value p k := by
  apply Nat.cast_injective (R := ℚ)
  push_cast
  simp only [cast_value,elem_insert _ ht]

@[simp] theorem value_empty (k : ℕ) : value ∅ (k+1) = 0 := by
  apply Nat.cast_injective (R := ℚ)
  rw [cast_value,elem_eq_zero _ (by simp),Nat.cast_zero]

structure Coeffs where
  one : ℕ
  two : ℕ
  three : ℕ
  four : ℕ
  five : ℕ
  six : ℕ
  seven : ℕ
deriving DecidableEq, Repr

namespace Coeffs

def atDegree (v : Coeffs) : ℕ → ℕ
  | 0 => 1
  | 1 => v.one
  | 2 => v.two
  | 3 => v.three
  | 4 => v.four
  | 5 => v.five
  | 6 => v.six
  | 7 => v.seven
  | _ => 0

def seed : Coeffs := ⟨0,0,0,0,0,0,0⟩

def exact (p : Finset ℕ) : Coeffs :=
  ⟨value p 1,value p 2,value p 3,value p 4,value p 5,value p 6,value p 7⟩

def keep (w : ℕ) (v : Coeffs) : Coeffs :=
  ⟨v.one+w, v.two+w*v.one, v.three+w*v.two, v.four+w*v.three,
    v.five+w*v.four, v.six+w*v.five, v.seven+w*v.six⟩

@[simp] theorem exact_empty : exact ∅ = seed := by
  simp only [exact,seed,value_empty]

theorem exact_insert {p : Finset ℕ} {t : ℕ} (ht : t ∉ p) :
    exact (insert t p) = keep (weight t) (exact p) := by
  simp only [exact,keep,value_insert ht,value_zero,mul_one]

def Below (a b : Coeffs) := ∀ k ≤ 7, a.atDegree k ≤ b.atDegree k

protected theorem Below.refl (v : Coeffs) : Below v v := fun _ _ ↦ le_rfl

theorem Below.trans {p q r : Coeffs} (h : Below p q) (h' : Below q r) : Below p r :=
  fun k hk ↦ (h k hk).trans (h' k hk)

private theorem at_keep (v : Coeffs) (w : ℕ) {k : ℕ} (hk : k < 7) :
    (keep w v).atDegree (k+1) = v.atDegree (k+1) + w*v.atDegree k := by
  interval_cases k <;> simp [atDegree,keep]

theorem Below.keep {p q : Coeffs} (h : Below p q) (w : ℕ) : Below (keep w p) (keep w q) := by
  rintro (_|k) hk
  · exact le_rfl
  · rw [at_keep _ _ (by omega),at_keep _ _ (by omega)]
    exact Nat.add_le_add (h _ hk) (Nat.mul_le_mul_left w (h _ (by omega)))

/-- Start with the highest-degree comparisons, which often separate candidates
before the smaller coordinates need to be examined. -/
def dominated (a b : Coeffs) : Bool :=
  a.seven ≤ b.seven && a.six ≤ b.six && a.five ≤ b.five && a.four ≤ b.four &&
  a.three ≤ b.three && a.two ≤ b.two && a.one ≤ b.one

theorem dominated_sound {a b : Coeffs} (h : dominated a b) : Below a b := by
  simp only [dominated,Bool.and_eq_true,decide_eq_true_eq] at h
  intro k hk
  interval_cases k <;> simp only [atDegree] <;> omega

end Coeffs

abbrev Front := List Coeffs

def Covered (v : Coeffs) (xs : Front) : Prop := ∃ w ∈ xs, v.Below w

theorem covered_self {v : Coeffs} {xs : Front} (hv : v ∈ xs) : Covered v xs :=
  ⟨v,hv,Coeffs.Below.refl v⟩

theorem Covered.trans {v : Coeffs} {xs ys : Front} (h : Covered v xs)
    (h' : ∀ p ∈ xs, Covered p ys) : Covered v ys := by
  obtain ⟨x,hx,h₁⟩ := h
  obtain ⟨y,hy,h₂⟩ := h' x hx
  exact ⟨y,hy,h₁.trans h₂⟩

def absorb (v : Coeffs) (xs : Front) : Front :=
  if xs.any (v.dominated ·) then xs
  else v :: xs.filter (fun w ↦ !(w.dominated v))

theorem absorb_covers (v : Coeffs) (xs : Front) {p : Coeffs} (hp : p ∈ v::xs) :
    Covered p (absorb v xs) := by
  unfold absorb
  split
  · rename_i h
    rcases List.mem_cons.mp hp with rfl | hp
    · obtain ⟨w,hw,hd⟩ := List.any_eq_true.mp h
      exact ⟨w,hw,Coeffs.dominated_sound hd⟩
    · exact covered_self hp
  · rcases List.mem_cons.mp hp with rfl | hp
    · exact covered_self List.mem_cons_self
    · by_cases h : p.dominated v
      · exact ⟨v,List.mem_cons_self,Coeffs.dominated_sound h⟩
      · exact covered_self (List.mem_cons_of_mem _ (List.mem_filter.mpr ⟨hp,by simpa using h⟩))

def mergeFront : Front → Front → Front
  | [], ys => ys
  | x::xs, ys => absorb x (mergeFront xs ys)

theorem merge_covers (xs ys : Front) {p : Coeffs} (h : p ∈ xs ∨ p ∈ ys) :
    Covered p (mergeFront xs ys) := by
  induction xs with
  | nil => exact covered_self (h.resolve_left (List.not_mem_nil))
  | cons x xs ih =>
    rw [mergeFront]
    by_cases hp : p = x
    · exact absorb_covers _ _ (hp ▸ List.mem_cons_self)
    · have h' : p ∈ xs ∨ p ∈ ys := h.imp (fun k ↦ (List.mem_cons.mp k).resolve_left hp) id
      exact (ih h').trans (fun q hq ↦ absorb_covers _ _ (List.mem_cons_of_mem _ hq))

end ProbeLimits.Rank.Bound.Marks
