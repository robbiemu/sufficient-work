module

public import WalshSigns.Scan.Hash.Bins
public import Mathlib.Algebra.Field.ZMod
public import Mathlib.Algebra.Polynomial.Roots

/-! Two different bit strings give different polynomials over the prime field.
Every map that puts them in the same bin gives a distinct root of the difference. -/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Hash

open CappedEnergy (Slots)
open Polynomial

variable {q n : ℕ}

/-- Horner polynomial of a column. This is used only in the proof. -/
def code (q : ℕ) : (n : ℕ) → Slots n → (ZMod q)[X]
  | 0, _ => 0
  | n+1, j => X * code q n j.2 + C (bit j.1 : ZMod q)

theorem degree_bound (q : ℕ) [Fact q.Prime] (n : ℕ) (i : Slots n) : (code q n i).natDegree ≤ n := by
  induction n with
  | zero => simp [code]
  | succ n ih =>
    rw [code]
    apply (natDegree_add_le _ _).trans
    refine max_le (natDegree_mul_le.trans ?_) ?_
    · simpa [natDegree_X, add_comm] using Nat.add_le_add_left (ih i.2) 1
    · simp

variable [Fact q.Prime]

theorem code_injective (q : ℕ) [Fact q.Prime] (n : ℕ) : Function.Injective (code q n) := by
  induction n with
  | zero =>
    intro i j _
    exact Subsingleton.elim (α := Unit) i j
  | succ n ih =>
    rintro ⟨b,i⟩ ⟨c,j⟩ h
    change X * code q n i + C (bit b : ZMod q) = X * code q n j + C (bit c : ZMod q) at h
    have he := congrArg (Polynomial.eval 0) h
    simp only [eval_add, eval_mul, eval_X, eval_C, zero_mul, zero_add] at he
    have hbc : b = c := by cases b <;> cases c <;> simp [bit] at he ⊢
    subst c
    have hij := ih (mul_left_cancel₀ X_ne_zero (add_right_cancel h))
    rw [hij]

theorem eval_maps (t : Fin q) (i : Slots n) :
    ((maps n t i).val : ZMod q) = (code q n i).eval (t.val : ZMod q) := by
  induction n with
  | zero => simp [code, maps]
  | succ n ih =>
    rw [maps, code, eval_add, eval_mul, eval_X, eval_C, ← ih]
    simp only [step, reduce_eq _ (step_lt ..), ZMod.natCast_mod, Nat.cast_add, Nat.cast_mul]

theorem collisions (q : ℕ) [Fact q.Prime] (i j : Slots n) (hne : i ≠ j) :
    (Finset.univ.filter fun t : Fin q => maps n t i = maps n t j).card ≤ n := by
  let p := code q n i - code q n j
  have hp : p ≠ 0 := sub_ne_zero.mpr ((code_injective q n).ne hne)
  calc
    _ ≤ p.roots.toFinset.card := by
      apply Finset.card_le_card_of_injOn fun t : Fin q => (t.val : ZMod q)
      · intro t ht
        have he := (Finset.mem_filter.mp ht).2
        rw [Finset.mem_coe, Multiset.mem_toFinset, mem_roots hp]
        unfold IsRoot p
        rw [eval_sub, ← eval_maps, ← eval_maps, he, sub_self]
      · intro t _ u _ he
        have hv := congrArg ZMod.val he
        simp only [ZMod.val_natCast, Nat.mod_eq_of_lt t.isLt, Nat.mod_eq_of_lt u.isLt] at hv
        exact Fin.ext hv
    _ ≤ p.roots.card := p.roots.toFinset_card_le
    _ ≤ p.natDegree := card_roots' p
    _ ≤ n := (natDegree_sub_le _ _).trans (max_le (degree_bound ..) (degree_bound ..))

theorem scattered {η : ℝ} (h : (n : ℝ) ≤ q * η) :
    Rough.Scattered η (maps (q := q) n) := by
  intro i j hne
  exact (Nat.cast_le.mpr (collisions q i j hne)).trans h

end WalshSigns.Scan.Hash
