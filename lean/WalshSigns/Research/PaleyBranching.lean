module

public import Mathlib.Algebra.BigOperators.Ring.Finset
public import Mathlib.Algebra.Order.BigOperators.Group.Finset
public import Mathlib.Data.Fintype.BigOperators
import Mathlib.Algebra.Order.Ring.Int
import Mathlib.Tactic.Ring

/-! Finite counting lemmas for the Paley panel search.
The cell partition and measured list lengths are inputs. -/

@[expose] public section
namespace WalshSigns.PaleyBranching

open Finset

section Swap

variable {J C R : Type*} [Fintype J] [DecidableEq C]

/-- Number of columns in a prefix cell with a positive entry in one new row. -/
def positives (cell : J → C) (x : J → Bool) (a : C) : ℕ :=
  ∑ j, if cell j = a ∧ x j = true then 1 else 0

/-- Cell counts with both new entries specified. -/
def joint (cell : J → C) (x y : J → Bool) (a : C) (s t : Bool) : ℕ :=
  ∑ j, if cell j = a ∧ x j = s ∧ y j = t then 1 else 0

private theorem split (cell : J → C) (x y : J → Bool) (a : C) :
    positives cell x a = joint cell x y a true true + joint cell x y a true false := by
  unfold positives joint
  rw [← sum_add_distrib]
  refine sum_congr rfl fun j _ => ?_
  cases h : y j <;> simp

private theorem flip (cell : J → C) (x y : J → Bool) (a : C) (s t : Bool) :
    joint cell x y a s t = joint cell y x a t s := by
  unfold joint
  refine sum_congr rfl fun j _ => ?_
  by_cases hs : x j = s <;> simp [hs]

/-- Equal one-row margins in each prefix cell allow the two rows to be exchanged. -/
theorem swap_histogram (cell : J → C) (x y : J → Bool)
    (h : positives cell x = positives cell y) :
    joint cell x y = joint cell y x := by
  funext a s t
  have off : joint cell x y a true false = joint cell y x a true false := by
    have e := congrFun h a
    rw [split cell x y, split cell y x, flip cell x y a true true] at e
    exact Nat.add_left_cancel e
  cases s <;> cases t
  · exact flip cell x y a false false
  · rw [flip cell x y a false true, flip cell y x a false true, off]
  · exact off
  · exact flip cell x y a true true

/-- Take `R` to be the unused labels. The hypothesis is the consequence
of identification needed at this particular prefix, including a wrong prefix. -/
theorem unique_extension (cell : J → C) (row : R → J → Bool)
    (separates : ∀ r s, joint cell (row r) (row s) = joint cell (row s) (row r) → r = s) :
    Function.Injective (fun r => positives cell (row r)) := by
  intro r s h
  exact separates r s (swap_histogram cell (row r) (row s) h)

end Swap

/-- If a pair ties on five anchors, it cannot have opposite product signs
on all five four-subsets. The contradiction even holds for arbitrary integers. -/
theorem five_anchors (a b c d e : ℤ)
    (ha : b*c*d*e = -1) (hb : a*c*d*e = -1) (hc : a*b*d*e = -1)
    (hd : a*b*c*e = -1) (he : a*b*c*d = -1) : False := by
  have h : ((a*b*c*d*e)^2)^2 = -1 := by
    calc
      _ = (b*c*d*e)*(a*c*d*e)*(a*b*d*e)*(a*b*c*e)*(a*b*c*d) := by ring
      _ = -1 := by rw [ha, hb, hc, hd, he]; decide
  have h' := sq_nonneg ((a*b*c*d*e)^2)
  rw [h] at h'
  exact (by decide : ¬ ((0 : ℤ) ≤ -1)) h'

section Lists

variable {I : Type*}

/-- Upper bound on trials after fixing the three initial labels in an
eight-row panel. Each of the last two slots is tried separately. -/
def trials (S : Finset I) (a b c d e : I → ℕ) : ℕ :=
  ∑ i ∈ S, a i * b i * c i * (1 + d i + e i)

def moment (S : Finset I) (a : I → ℕ) : ℕ :=
  ∑ i ∈ S, a i ^ 4

private theorem four_factor (a b c d : ℕ) :
    a*b*c*d ≤ a^4+b^4+c^4+d^4 := by
  let m := max (max a b) (max c d)
  have ha : a ≤ m := by unfold m; omega
  have hb : b ≤ m := by unfold m; omega
  have hc : c ≤ m := by unfold m; omega
  have hd : d ≤ m := by unfold m; omega
  calc
    a*b*c*d ≤ m*m*m*m := Nat.mul_le_mul (Nat.mul_le_mul (Nat.mul_le_mul ha hb) hc) hd
    _ = m^4 := by ring
    _ ≤ _ := by
      have hm : m = a ∨ m = b ∨ m = c ∨ m = d := by unfold m; omega
      rcases hm with h | h | h | h <;> rw [h] <;> omega

/-- A common fourth moment bound controls the actual weighted sum. -/
theorem trials_le (S : Finset I) (a b c d e : I → ℕ) (K : ℕ)
    (ha : moment S a ≤ K) (hb : moment S b ≤ K) (hc : moment S c ≤ K)
    (hd : moment S d ≤ K) (he : moment S e ≤ K) :
    trials S a b c d e ≤ S.card + 11*K := by
  calc
    _ ≤ ∑ i ∈ S, (1 + 3 * (a i ^ 4 + b i ^ 4 + c i ^ 4) + d i ^ 4 + e i ^ 4) := by
      refine sum_le_sum fun i _ => ?_
      have h₁ := four_factor (a i) (b i) (c i) 1
      have h₂ := four_factor (a i) (b i) (c i) (d i)
      have h₃ := four_factor (a i) (b i) (c i) (e i)
      simp only [Nat.mul_add, mul_one, one_pow] at h₁ ⊢
      omega
    _ ≤ _ := by
      unfold moment at *
      simp only [sum_add_distrib, ← mul_sum, sum_const, nsmul_eq_mul, mul_one, Nat.cast_id]
      omega

/-- The greedy exclusions give `supply` by counting ordered separated
four-sets. This lemma includes the threshold case and small lists. -/
theorem greedy_bound (n D b : ℕ) (supply : (n - D)^4 ≤ 24*b) :
    n^4 ≤ (2*D)^4 + 384*b := by
  by_cases h : n ≤ 2*D
  · exact Nat.le_trans (Nat.pow_le_pow_left h 4) (Nat.le_add_right _ _)
  have h' : n ≤ 2 * (n - D) := by omega
  have e := Nat.pow_le_pow_left h' 4
  rw [mul_pow] at e
  norm_num at e
  omega

/-- `n` is a list length, `b` counts separated four-sets across sign classes,
and `m` can be the largest of the eight classes. -/
def supplied (n D b : ℕ) : Prop :=
  ∃ m : ℕ, n ≤ 8*m ∧ (m - D)^4 ≤ 24*b

/-- Arithmetic cost bound for one list function. No modular equations
or estimates on the number of separated configurations are assumed implicitly. -/
theorem moment_le (S : Finset I) (a b : I → ℕ) (D B : ℕ)
    (h : ∀ i ∈ S, supplied (a i) D (b i)) (mass : ∑ i ∈ S, b i ≤ B) :
    moment S a ≤ 8^4 * (S.card * (2*D)^4 + 384*B) := by
  calc
    _ ≤ ∑ i ∈ S, 8^4 * ((2*D)^4 + 384*b i) := by
      refine sum_le_sum fun i hi => ?_
      obtain ⟨m, size, supply⟩ := h i hi
      have e := Nat.pow_le_pow_left size 4
      rw [mul_pow] at e
      exact e.trans (Nat.mul_le_mul_left _ (greedy_bound m D (b i) supply))
    _ ≤ _ := by
      simp only [← mul_sum, sum_add_distrib, sum_const, nsmul_eq_mul, Nat.cast_id]
      exact Nat.mul_le_mul_left _ (Nat.add_le_add_left (Nat.mul_le_mul_left 384 mass) _)

/-- Combine the five actual slot estimates in the eight-row search. `B` is
a common bound on the separated mass of a single observed history. -/
theorem trials_by_separation (S : Finset I) (a b c d e : I → ℕ) (D B : ℕ)
    (evidence : ∀ x ∈ [a,b,c,d,e], ∃ y : I → ℕ,
      (∀ i ∈ S, supplied (x i) D (y i)) ∧ ∑ i ∈ S, y i ≤ B) :
    trials S a b c d e ≤ S.card + 11 * (8^4 * (S.card * (2*D)^4 + 384*B)) := by
  have bound : ∀ x ∈ [a,b,c,d,e],
      moment S x ≤ 8^4 * (S.card * (2*D)^4 + 384*B) := by
    intro x hx
    obtain ⟨y, h, mass⟩ := evidence x hx
    exact moment_le S x y D B h mass
  apply trials_le <;> apply bound <;> simp

end Lists
end WalshSigns.PaleyBranching
