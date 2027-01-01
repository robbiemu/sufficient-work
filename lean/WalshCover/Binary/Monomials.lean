module

public import Mathlib.Algebra.Field.ZMod
public import Mathlib.LinearAlgebra.Dimension.Constructions

/-! Squarefree monomial evaluations on any family of binary labels. -/

@[expose] public section
namespace WalshCover.Binary

open Finset Module Submodule

variable {X : Type*} {a : ℕ} (p : X → Fin a → ZMod 2)

/-- Evaluate the squarefree monomial with set of variables `s` on the labels `p`. -/
def monomial (s : Finset (Fin a)) : X → ZMod 2 := ∏ i ∈ s, fun x => p x i

/-- On binary inputs a repeated variable can be replaced by a single copy. -/
theorem monomial_mul (s t : Finset (Fin a)) :
    monomial p s * monomial p t = monomial p (s ∪ t) := by
  have sq (f : X → ZMod 2) : f * f = f :=
    funext fun x => (by decide : ∀ b : ZMod 2, b * b = b) (f x)
  unfold monomial
  rw [← prod_union_inter, ← prod_sdiff inter_subset_union, mul_assoc, sq]

/-- Row vectors obtained by evaluating polynomials of degree at most `d`. -/
def evalSpace (d : ℕ) : Submodule (ZMod 2) (X → ZMod 2) :=
  span (ZMod 2) (Set.range fun s : {s : Finset (Fin a) // s.card ≤ d} => monomial p s)

/-- Counting supports gives an upper bound, even if the labels repeat. -/
theorem finrank_evalSpace_le (d : ℕ) :
    finrank (ZMod 2) (evalSpace p d) ≤ ∑ k ∈ range (d + 1), a.choose k := by
  have supports : {s ∈ (univ : Finset (Finset (Fin a))) | s.card ≤ d} =
      (range (d + 1)).biUnion (fun k => powersetCard k univ) := by
    ext s
    simp
  unfold evalSpace
  refine (finrank_range_le_card _).trans ?_
  rw [Fintype.card_subtype, supports]
  exact card_biUnion_le.trans (by simp [card_powersetCard])

theorem monomial_mem {d : ℕ} {s : Finset (Fin a)} (hs : s.card ≤ d) :
    monomial p s ∈ evalSpace p d :=
  subset_span ⟨⟨s, hs⟩, rfl⟩

theorem one_mem_evalSpace (d : ℕ) : 1 ∈ evalSpace p d := by
  simpa [monomial] using monomial_mem p (d := d) (s := ∅) (by simp)

theorem coord_mem_evalSpace (i : Fin a) : (fun x => p x i) ∈ evalSpace p 1 := by
  simpa [monomial] using monomial_mem p (d := 1) (s := {i}) (by simp)

theorem evalSpace_mono : Monotone (evalSpace p) := by
  intro d e h
  apply span_mono
  rintro _ ⟨s, rfl⟩
  exact ⟨⟨s.val, s.property.trans h⟩, rfl⟩

theorem evalSpace_mul_le (d e : ℕ) :
    evalSpace p d * evalSpace p e ≤ evalSpace p (d + e) := by
  rw [evalSpace, evalSpace, span_mul_span, span_le]
  rintro _ ⟨_, ⟨s, rfl⟩, _, ⟨t, rfl⟩, rfl⟩
  simp only [monomial_mul]
  exact monomial_mem p ((card_union_le _ _).trans (Nat.add_le_add s.property t.property))

variable {Y : Type*}

theorem prod_mem_evalSpace (s : Finset Y) (f : Y → X → ZMod 2)
    (hf : ∀ y, f y ∈ evalSpace p 1) : ∏ y ∈ s, f y ∈ evalSpace p s.card := by
  classical
  induction s using Finset.induction_on with
  | empty =>
    rw [prod_empty]
    exact one_mem_evalSpace p _
  | @insert y s hy ih =>
    rw [prod_insert hy, card_insert_of_notMem hy, mul_comm]
    exact evalSpace_mul_le p s.card 1 (mul_mem_mul ih (hf y))

/-- The two products have identical top-degree terms, which cancel in characteristic two.
For products `B` and `C` over the remaining factors, insertion gives `B + f y * (B + C)`. -/
theorem degree_drop (s : Finset Y) {d : ℕ} (h : s.card ≤ d + 1) (f : Y → X → ZMod 2)
    (hf : ∀ y, f y ∈ evalSpace p 1) :
    (∏ y ∈ s, (1 + f y)) + ∏ y ∈ s, f y ∈ evalSpace p d := by
  classical
  induction s using Finset.induction_on generalizing d with
  | empty => simp [ZModModule.add_self]
  | @insert y s hy ih =>
    rw [card_insert_of_notMem hy, Nat.succ_le_succ_iff] at h
    rw [prod_insert hy, prod_insert hy, add_mul, one_mul, add_assoc, ← mul_add]
    refine add_mem (evalSpace_mono p h (prod_mem_evalSpace p s _ fun z =>
      add_mem (one_mem_evalSpace p 1) (hf z))) ?_
    cases d with
    | zero => simp [card_eq_zero.mp (Nat.eq_zero_of_le_zero h), ZModModule.add_self]
    | succ d =>
      rw [mul_comm]
      exact evalSpace_mul_le p d 1 (mul_mem_mul (ih h) (hf y))

end WalshCover.Binary
