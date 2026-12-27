module

public import ProbeLimits.Rank.Order
public import Mathlib.Logic.Equiv.Basic
public import Mathlib.Order.Fin.Basic

/-! Delete inversions by swapping neighbors in the reference order. The proxy positions
and their sampling weights stay fixed throughout this reduction to 505 inversions. -/

@[expose] public section

namespace ProbeLimits.Rank

open Finset

attribute [local irreducible] inversions

private theorem adjacent_swap_lt (k : Fin 63) (a b : Row) :
    Equiv.swap k.castSucc k.succ a < Equiv.swap k.castSucc k.succ b ↔
      (a < b ∧ ¬ (a = k.castSucc ∧ b = k.succ)) ∨ (a = k.succ ∧ b = k.castSucc) := by
  simp only [Equiv.swap_apply_def, Fin.ext_iff, Fin.val_castSucc, Fin.val_succ, Fin.lt_def]
  repeat' split
  all_goals (try simp only [Fin.val_castSucc, Fin.val_succ]); omega

private theorem adjacent_descent (rank : Equiv.Perm Row) (h : 0 < (inversions rank).card) :
    ∃ k : Fin 63, rank.symm k.succ < rank.symm k.castSucc := by
  obtain ⟨⟨i, j⟩, hp⟩ := card_pos.mp h
  simp only [inversions, mem_filter, mem_univ, true_and] at hp
  obtain ⟨hij, hr⟩ := hp
  by_contra! hn
  have hmono : StrictMono rank.symm := Fin.strictMono_iff_lt_succ.mpr fun k ↦
    (hn k).lt_of_ne (fun he ↦ k.castSucc_lt_succ.ne (rank.symm.injective he))
  have hji : j < i := by simpa using hmono hr
  exact hij.asymm hji

private theorem swap_erases (rank : Equiv.Perm Row) (k : Fin 63)
    (desc : rank.symm k.succ < rank.symm k.castSucc) :
    inversions (rank.trans (Equiv.swap k.castSucc k.succ)) =
      (inversions rank).erase (rank.symm k.succ, rank.symm k.castSucc) := by
  ext ⟨i, j⟩
  simp only [inversions, mem_filter, mem_univ, true_and, mem_erase,
    Equiv.trans_apply, adjacent_swap_lt, ← rank.eq_symm_apply]
  constructor
  · rintro ⟨hij, ⟨hr, hn⟩ | ⟨rfl, rfl⟩⟩
    · exact ⟨fun h ↦ hn ⟨congrArg Prod.snd h, congrArg Prod.fst h⟩, hij, hr⟩
    · exact False.elim (hij.asymm desc)
  · rintro ⟨hn, hij, hr⟩
    exact ⟨hij, Or.inl ⟨hr, fun h ↦ hn (Prod.ext h.2 h.1)⟩⟩

/-- Every positive inversion count can be decreased by exactly one, with no new edges. -/
theorem erase_one_inversion (rank : Equiv.Perm Row) (h : 0 < (inversions rank).card) :
    ∃ smaller : Equiv.Perm Row, inversions smaller ⊆ inversions rank ∧
      (inversions smaller).card + 1 = (inversions rank).card := by
  obtain ⟨k, desc⟩ := adjacent_descent rank h
  refine ⟨rank.trans (Equiv.swap k.castSucc k.succ), ?_⟩
  have hedge : (rank.symm k.succ, rank.symm k.castSucc) ∈ inversions rank := by
    simp [inversions, desc]
  rw [swap_erases rank k desc]
  exact ⟨erase_subset _ _, card_erase_add_one (a := (rank.symm k.succ, rank.symm k.castSucc))
    (s := inversions rank) hedge⟩

/-- The edge subgraph at the threshold still comes from a full order. -/
theorem trim_to_count (rank : Equiv.Perm Row) (k : ℕ) (hk : k ≤ (inversions rank).card) :
    ∃ smaller : Equiv.Perm Row, (inversions smaller).card = k ∧ inversions smaller ⊆ inversions rank := by
  obtain ⟨d, hd⟩ := Nat.exists_eq_add_of_le hk
  induction d generalizing rank with
  | zero => exact ⟨rank, by simpa using hd, Subset.rfl⟩
  | succ d ih =>
    obtain ⟨r, hsub, hc⟩ := erase_one_inversion rank (by omega)
    obtain ⟨s, hs, hsr⟩ := ih r (by omega) (by omega)
    exact ⟨s, hs, hsr.trans hsub⟩

end ProbeLimits.Rank
