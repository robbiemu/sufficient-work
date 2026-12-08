module

public import Mathlib.Algebra.BigOperators.Ring.Finset
public import Mathlib.Algebra.Field.Rat
public import Mathlib.SetTheory.Cardinal.Finite

/-!
# Uniform finite tapes conditioned on a partial view

A word `u : Fin M` represents the positive code `u.val + 1`. An unseen
row at cutoff `s` therefore admits exactly the codes in `(s, M]`.
The equivalence below acts on the complete tape. Arbitrary rectangular
events factor under the uniform counting law on the conditioning fiber.
-/

@[expose] public section

namespace KVReads.SharedMarks

variable {ι : Type*} {M : ℕ}

/-- A paid row retains its exact word. An unpaid row has exceeded its cutoff. -/
def RowFits (s : ℕ) (seen : Option (Fin M)) (u : Fin M) : Prop :=
  match seen with
  | some x => u = x
  | none => s < u.val + 1

/-- Full-tape compatibility with every paid word and every unpaid lower bound. -/
def ViewFits (s : ι → ℕ) (seen : ι → Option (Fin M)) (u : ι → Fin M) : Prop :=
  ∀ i, RowFits (s i) (seen i) (u i)

/-- The number of available words after the row's observation. -/
def rowWidth (s : ℕ) (seen : Option (Fin M)) : ℕ :=
  match seen with
  | some _ => 1
  | none => M - s

/-- The unobserved word is exactly an offset above the excluded prefix. -/
def unseenEquiv (s : ℕ) : {u : Fin M // s < u.val + 1} ≃ Fin (M - s) where
  toFun u := ⟨u.1.val - s, by have := u.1.isLt; have := u.2; omega⟩
  invFun j := ⟨⟨s + j.val, by have := j.isLt; omega⟩, by dsimp; omega⟩
  left_inv u := by
    apply Subtype.ext
    apply Fin.ext
    dsimp
    have := u.2
    omega
  right_inv j := by apply Fin.ext; dsimp; omega

/-- Rowwise bijection, including the singleton fiber of a paid word. -/
def rowEquiv (s : ℕ) (seen : Option (Fin M)) :
    {u : Fin M // RowFits s seen u} ≃ Fin (rowWidth s seen) := by
  cases seen with
  | none => exact unseenEquiv s
  | some x =>
    change {u : Fin M // u = x} ≃ Fin 1
    exact
      { toFun := fun _ => 0
        invFun := fun _ => ⟨x, rfl⟩
        left_inv := fun u => Subtype.ext u.2.symm
        right_inv := fun _ => Subsingleton.elim _ _ }

/-- Separate offsets parametrize every compatible tape exactly once. -/
def viewEquiv (s : ι → ℕ) (seen : ι → Option (Fin M)) :
    {u : ι → Fin M // ViewFits s seen u} ≃ ((i : ι) → Fin (rowWidth (s i) (seen i))) :=
  Equiv.subtypePiEquivPi.trans (Equiv.piCongrRight fun i => rowEquiv (s i) (seen i))

theorem rowFits_card (s : ℕ) (seen : Option (Fin M)) :
    Nat.card {u : Fin M // RowFits s seen u} = rowWidth s seen :=
  (Nat.card_congr (rowEquiv s seen)).trans (Nat.card_fin _)

theorem viewFits_card [Fintype ι] (s : ι → ℕ) (seen : ι → Option (Fin M)) :
    Nat.card {u : ι → Fin M // ViewFits s seen u} = ∏ i, rowWidth (s i) (seen i) := by
  rw [Nat.card_congr (viewEquiv s seen), Nat.card_pi]
  simp only [Nat.card_fin]

section Rectangles

variable {α : ι → Type*}

/-- Counting a full rectangular event allows empty coordinate sets. -/
theorem rectangle_card [Fintype ι] (P : (i : ι) → α i → Prop) :
    Nat.card {u : (i : ι) → α i // ∀ i, P i (u i)} =
      ∏ i, Nat.card {x : α i // P i x} :=
  (Nat.card_congr Equiv.subtypePiEquivPi).trans Nat.card_pi

/-- The intersection of two tape rectangles is a product of coordinate intersections. -/
theorem rectangle_inter_card [Fintype ι] (P E : (i : ι) → α i → Prop) :
    Nat.card {u : (i : ι) → α i // (∀ i, P i (u i)) ∧ ∀ i, E i (u i)} =
      ∏ i, Nat.card {x : α i // P i x ∧ E i x} := by
  rw [Nat.card_congr (Equiv.subtypeEquivRight (p := fun u : (i : ι) → α i =>
    (∀ i, P i (u i)) ∧ ∀ i, E i (u i)) (fun u => forall_and.symm))]
  exact rectangle_card fun i x => P i x ∧ E i x

/-- Uniform counting conditioned on a nonempty finite rectangle gives independent rows. -/
theorem conditionalRectangle [Fintype ι] [∀ i, Finite (α i)]
    (P E : (i : ι) → α i → Prop) (w : Nonempty {u : (i : ι) → α i // ∀ i, P i (u i)}) :
    0 < Nat.card {u : (i : ι) → α i // ∀ i, P i (u i)} ∧
    (Nat.card {u : (i : ι) → α i // (∀ i, P i (u i)) ∧ ∀ i, E i (u i)} : ℚ) /
      Nat.card {u : (i : ι) → α i // ∀ i, P i (u i)} =
      ∏ i, (Nat.card {x : α i // P i x ∧ E i x} : ℚ) / Nat.card {x : α i // P i x} := by
  refine ⟨Nat.card_pos_iff.2 ⟨w, inferInstance⟩, ?_⟩
  rw [rectangle_inter_card, rectangle_card, Finset.prod_div_distrib]
  simp only [Finset.prod_natCast]

end Rectangles

/-- Given the whole observed view, the conditional probability of *any* product of row
tests is the product of their uniform probabilities in the allowed row sets. -/
theorem conditionalView_rectangle [Fintype ι] (s : ι → ℕ) (seen : ι → Option (Fin M))
    (E : ι → Fin M → Prop) (w : Nonempty {u : ι → Fin M // ViewFits s seen u}) :
    0 < Nat.card {u : ι → Fin M // ViewFits s seen u} ∧
    (Nat.card {u : ι → Fin M // ViewFits s seen u ∧ ∀ i, E i (u i)} : ℚ) /
      Nat.card {u : ι → Fin M // ViewFits s seen u} =
      ∏ i, (Nat.card {x : Fin M // RowFits (s i) (seen i) x ∧ E i x} : ℚ) /
        rowWidth (s i) (seen i) := by
  simpa only [ViewFits, rowFits_card] using
    conditionalRectangle (fun i x => RowFits (s i) (seen i) x) E w

end KVReads.SharedMarks
