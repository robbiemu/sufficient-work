module

public import ProbeLimits.Sampling
public import Mathlib.Data.Fin.Embedding
public import Mathlib.Data.Finset.Sum

/-! In a strict full order the displaced insiders and winning outsiders form a crossing
rectangle. Sorting tied scores by the public priority gives the same representation. -/

@[expose] public section

namespace ProbeLimits

open Finset

abbrev Ranking (k n : ℕ) := (Fin k ⊕ Fin n) ≃ Fin (k + n)

def headSet (k n : ℕ) : Finset (Fin k ⊕ Fin n) := (univ : Finset (Fin k)).disjSum ∅

def fullTop {k n : ℕ} (rank : Ranking k n) : Finset (Fin k ⊕ Fin n) :=
  (univ : Finset (Fin k)).map ((Fin.castAddEmb n).trans rank.symm.toEmbedding)

theorem fullTop_card {k n : ℕ} (rank : Ranking k n) : (fullTop rank).card = k := by
  simp [fullTop]

theorem mem_fullTop {k n : ℕ} (rank : Ranking k n) (id : Fin k ⊕ Fin n) :
    id ∈ fullTop rank ↔ (rank id).val < k := by
  simp only [fullTop, mem_map, mem_univ, true_and, Function.Embedding.trans_apply,
    Equiv.toEmbedding_apply, Fin.castAddEmb_apply, Equiv.symm_apply_eq]
  constructor
  · rintro ⟨i, hi⟩
    rw [← hi]
    exact i.isLt
  · intro h
    exact ⟨⟨(rank id).val, h⟩, Fin.ext rfl⟩

theorem perfect_iff_all_insiders {k n : ℕ} (rank : Ranking k n) :
    fullTop rank = headSet k n ↔ (fullTop rank).toLeft.card = k := by
  constructor
  · intro h
    simp only [h, headSet, toLeft_disjSum, card_univ, Fintype.card_fin]
  · intro h
    have ht := card_toLeft_add_card_toRight (u := fullTop rank)
    rw [fullTop_card, h] at ht
    exact eq_disjSum_iff.mpr ⟨(fullTop rank).toLeft.eq_univ_of_card (by simpa using h),
      card_eq_zero.mp (by omega)⟩

theorem perfect_rank_accepts {k n s t : ℕ} (rank : Ranking k n)
    (perfect : fullTop rank = headSet k n) (hs : s ≤ k) (ht : t ≤ n) :
    cleanRisk s t (fun i o ↦ rank (.inr o) < rank (.inl i)) = 1 := by
  apply perfect_accepts _ _ hs ht
  intro i o
  have hi : (rank (.inl i)).val < k := (mem_fullTop rank _).mp (by simp [perfect, headSet])
  have ho : ¬(rank (.inr o)).val < k := (mem_fullTop rank _).not.mp (by simp [perfect, headSet])
  exact not_lt.mpr (hi.le.trans (Nat.le_of_not_gt ho))

/-- If at least `r` insiders were displaced, hitting one of them and a winning outsider
reveals a crossing in the actual full order. -/
theorem clean_rank_risk {k n s t r : ℕ} (rank : Ranking k n) (hs : s ≤ k) (ht : t ≤ n)
    (failure : r + (fullTop rank).toLeft.card ≤ k) :
    cleanRisk s t (fun i o ↦ rank (.inr o) < rank (.inl i)) ≤
      miss k s r + miss n t r - miss k s r * miss n t r := by
  have hO := card_toLeft_add_card_toRight (u := fullTop rank)
  rw [fullTop_card] at hO
  have hI : r ≤ (fullTop rank).toLeftᶜ.card := by rw [card_compl, Fintype.card_fin]; omega
  obtain ⟨I, hIsub, hIcard⟩ := exists_subset_card_eq hI
  obtain ⟨O, hOsub, hOcard⟩ := exists_subset_card_eq (s := (fullTop rank).toRight) (n := r) (by omega)
  have edges (i) (hi : i ∈ I) (o) (ho : o ∈ O) : rank (.inr o) < rank (.inl i) := by
    have hout := (mem_fullTop rank _).mp (mem_toRight.mp (hOsub ho))
    have hin := (mem_fullTop rank _).not.mp (mem_toLeft.not.mp (mem_compl.mp (hIsub hi)))
    exact Nat.lt_of_lt_of_le hout (Nat.le_of_not_gt hin)
  simpa only [hIcard, hOcard] using clean_sample_risk I O _ edges hs ht

end ProbeLimits
