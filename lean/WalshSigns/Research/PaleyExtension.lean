module

public import WalshSigns.Research.PaleyBranching
public import Mathlib.Data.Finset.Card
import Mathlib.Data.List.Permutation

/-! Counting ordered extensions then forgetting their order.
`next` may depend on the whole list. The newest element comes first. -/

@[expose] public section
namespace WalshSigns.PaleyBranching

open Finset

variable {α : Type*} [DecidableEq α]

/-- All ordered selections of the specified length, with one branch per allowed label. -/
def selections (next : List α → Finset α) : ℕ → Finset (List α)
  | 0 => {[]}
  | r + 1 => (selections next r).biUnion (fun xs => (next xs).image (· :: xs))

/-- A lower bound on branching is only needed at live prefixes. -/
theorem selection_count (next : List α → Finset α) (m h : ℕ)
    (room : ∀ r < h, ∀ xs ∈ selections next r, m ≤ (next xs).card) :
    m^h ≤ (selections next h).card := by
  induction h with
  | zero => simp [selections]
  | succ h ih =>
    have prev := ih (fun r hr => room r (Nat.lt_succ_of_lt hr))
    rw [selections, card_biUnion]
    · calc
        _ = m^h * m := pow_succ m h
        _ ≤ (selections next h).card * m := Nat.mul_le_mul_right m prev
        _ = ∑ _ ∈ selections next h, m := by simp
        _ ≤ _ := by
          refine sum_le_sum fun xs hx => ?_
          rw [card_image_of_injective _ (by intro a b hab; exact (List.cons.inj hab).1)]
          exact room h (Nat.lt_succ_self h) xs hx
    · intro x _ y _ hxy
      refine disjoint_left.mpr fun zs hx hy => ?_
      obtain ⟨a, _, rfl⟩ := mem_image.mp hx
      obtain ⟨b, _, he⟩ := mem_image.mp hy
      exact hxy (List.cons.inj he).2.symm

/-- For each unordered set there are at most `h!` orders. Allowing
the target to include other sign classes only enlarges the bound. -/
theorem forget_order (L : Finset (List α)) (U : Finset (Finset α)) (h : ℕ)
    (size : ∀ u ∈ U, u.card = h)
    (valid : ∀ xs ∈ L, xs.Nodup ∧ xs.toFinset ∈ U) :
    L.card ≤ h.factorial * U.card := by
  let orders := fun u : Finset α => u.toList.permutations.toFinset
  have sub : L ⊆ U.biUnion orders := by
    intro xs hx
    obtain ⟨hd, hu⟩ := valid xs hx
    refine mem_biUnion.mpr ⟨xs.toFinset, hu, ?_⟩
    exact List.mem_toFinset.mpr (List.mem_permutations.mpr
      (List.toFinset_toList hd).symm)
  calc
    _ ≤ (U.biUnion orders).card := card_le_card sub
    _ ≤ ∑ u ∈ U, (orders u).card := card_biUnion_le
    _ ≤ ∑ _ ∈ U, h.factorial := by
      refine sum_le_sum fun u hu => ?_
      have bound := u.toList.permutations.toFinset_card_le
      rw [List.length_permutations, length_toList, size u hu] at bound
      exact bound
    _ = _ := by simp [Nat.mul_comm]

/-- From a largest sign class of size `m` and at most `D` exclusions per
step, derive the counting premise used by the weighted fourth-moment theorem. -/
theorem supply_from_choices (n m D : ℕ) (next : List α → Finset α)
    (U : Finset (Finset α)) (large : n ≤ 8*m)
    (room : ∀ r < 4, ∀ xs ∈ selections next r, m - D ≤ (next xs).card)
    (size : ∀ u ∈ U, u.card = 4)
    (valid : ∀ xs ∈ selections next 4, xs.Nodup ∧ xs.toFinset ∈ U) :
    supplied n D U.card := by
  refine ⟨m, large, (selection_count next (m-D) 4 room).trans ?_⟩
  simpa only [show Nat.factorial 4 = 24 by decide] using
    forget_order (selections next 4) U 4 size valid

end WalshSigns.PaleyBranching
