module

public import ProbeLimits.Exchange.Panel
public import Mathlib.Data.Finset.Prod
public import Mathlib.Data.Nat.Choose.Basic

/-! Membership, inversion count, and the numerator of the actual centered direction. -/

@[expose] public section

namespace ProbeLimits.Exchange

open Finset

/-- Four times the centered top sum in the integer coordinate encoding. -/
def centeredNum (plus : Bool) (order : Fin 64 → Id) (j : Fin 5) : ℤ :=
  4 * (∑ i ∈ top order, row plus i j) - ∑ i, row plus i j

theorem centered_coordinates :
    (∀ j, centeredNum false headId j = -3 * centeredNum false (fullId false) j) ∧
    centeredNum false (fullId false) 3 = -128 ∧ centeredNum true headId 3 = 384 := by
  decide +kernel

/-- Count reversed rank pairs. Since the two order maps enumerate all 64 IDs strictly,
the minus order is obtained by reversing exactly the adjacent ranks 15 and 16. -/
def reversedPairs (perm : Fin 64 → Fin 64) : Finset (Fin 64 × Fin 64) :=
  (univ ×ˢ univ).filter (fun p ↦ p.1 < p.2 ∧ perm p.2 < perm p.1)

theorem only_reversed_pair :
    reversedPairs (Equiv.swap (15 : Fin 64) 16) = {(15, 16)} := by
  ext ⟨i, j⟩
  unfold reversedPairs
  rw [mem_filter, mem_singleton]
  simp [Equiv.swap_apply_def]
  split_ifs <;> omega

theorem kendall_minus :
    1 - 2 * ((reversedPairs (Equiv.swap (15 : Fin 64) 16)).card : ℚ) / ((64 : ℕ).choose 2) =
      1007 / 1008 := by
  rw [only_reversed_pair, card_singleton, Nat.choose_eq_fast_choose]
  decide +kernel

end ProbeLimits.Exchange
