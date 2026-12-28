module

public import ProbeLimits.FullPanels.Direction
public import Mathlib.Data.Finset.Sort
public import Mathlib.Order.Prod.Lex.Basic

/-! Sort by decreasing observed cosine, using a fixed public priority on ties.
Relabeling the readout top 16 as insiders is the convention in the sampling theorem. -/

@[expose] public section

noncomputable section

namespace ProbeLimits.FullPanels

open Finset Neighbors

def orderKey (priority : Ranking 16 48) (score : Id → ℝ) (i : Id) : ℝ ×ₗ Fin 64 :=
  toLex (-score i, priority i)

theorem key_injective (priority : Ranking 16 48) (score : Id → ℝ) :
    Function.Injective (orderKey priority score) := fun _ _ h ↦
  priority.injective (congrArg (fun k ↦ (ofLex k).2) h)

def keySet (priority : Ranking 16 48) (score : Id → ℝ) : Finset (ℝ ×ₗ Fin 64) :=
  univ.image (orderKey priority score)

def keyEquiv (priority : Ranking 16 48) (score : Id → ℝ) : Id ≃ keySet priority score := by
  apply Equiv.ofBijective (fun i ↦ ⟨orderKey priority score i, mem_image_of_mem _ (mem_univ i)⟩)
  constructor
  · intro i j h
    exact (key_injective priority score) (congrArg Subtype.val h)
  · rintro ⟨k,hk⟩
    obtain ⟨i, _, hi⟩ := mem_image.mp hk
    exact ⟨i, Subtype.ext hi⟩

theorem keySet_card (priority : Ranking 16 48) (score : Id → ℝ) :
    (keySet priority score).card = 64 := by
  simp [keySet, card_image_of_injective _ (key_injective priority score)]

def orderBy (priority : Ranking 16 48) (score : Id → ℝ) : Ranking 16 48 :=
  (keyEquiv priority score).trans
    ((keySet priority score).orderIsoOfFin (keySet_card priority score)).symm.toEquiv

theorem orderBy_lt (priority : Ranking 16 48) (score : Id → ℝ) (i j : Id) :
    orderBy priority score i < orderBy priority score j ↔
      score j < score i ∨ score j = score i ∧ priority i < priority j := by
  have key_order : orderBy priority score i < orderBy priority score j ↔
      orderKey priority score i < orderKey priority score j :=
    ((keySet priority score).orderIsoOfFin (keySet_card priority score)).symm.lt_iff_lt
      (x := keyEquiv priority score i) (y := keyEquiv priority score j)
  rw [key_order]
  simp only [orderKey, Prod.Lex.toLex_lt_toLex, neg_lt_neg_iff, neg_inj]
  exact or_congr Iff.rfl (and_congr_left' eq_comm)

/-- A 16-element set strictly separated from its complement is exactly the ranked top
set for every public tie priority. This needs no hypothesis about ties within each part. -/
theorem top_of_separation (priority : Ranking 16 48) (score : Id → ℝ) (T : Finset Id)
    (card : T.card = 16) (sep : ∀ i ∈ T, ∀ j ∉ T, score j < score i) :
    fullTop (orderBy priority score) = T := by
  let rank := orderBy priority score
  let W := fullTop rank
  have cw : W.card = T.card := (fullTop_card rank).trans card.symm
  by_contra ne
  have h₁ : ¬W ⊆ T := fun h ↦ ne (eq_of_subset_of_card_le h cw.ge)
  have h₂ : ¬T ⊆ W := fun h ↦ ne (eq_of_subset_of_card_le h cw.le).symm
  obtain ⟨j, hjW, hjT⟩ := not_subset.mp h₁
  obtain ⟨i, hiT, hiW⟩ := not_subset.mp h₂
  have better : rank i < rank j := (orderBy_lt _ _ _ _).mpr (Or.inl (sep i hiT j hjT))
  exact hiW ((mem_fullTop rank i).mpr (Nat.lt_trans better ((mem_fullTop rank j).mp hjW)))

def headScore (g : Oracle Space) (i : Id) : ℝ :=
  cosine (projectHead query) (projectHead (g i))

def score (g : Oracle Space) (i : Id) : ℝ := cosine query (g i)

private theorem head_fraction_strict {a b : ℝ} (ha : 0 < a) (h : a < b) :
    a / Real.sqrt (a^2 + delta^2) < b / Real.sqrt (b^2 + delta^2) := by
  have hd : 0 < delta^2 := by norm_num [delta]
  have ax : 0 < a^2 + delta^2 := by positivity
  have bx : 0 < b^2 + delta^2 := by positivity
  apply (sq_lt_sq₀ (div_nonneg ha.le (Real.sqrt_nonneg _))
    (div_nonneg (ha.trans h).le (Real.sqrt_nonneg _))).mp
  rw [div_pow, div_pow, Real.sq_sqrt ax.le, Real.sq_sqrt bx.le, div_lt_div_iff₀ ax bx]
  nlinarith only [mul_lt_mul_of_pos_right ((sq_lt_sq₀ ha.le (ha.trans h).le).mpr h) hd]

private theorem visible_inside (i : Fin 16) (o : Fin 48) : visible (.inr o) < visible (.inl i) := by
  have ho : (o.val : ℝ) < 48 := by exact_mod_cast o.isLt
  have hi : (0 : ℝ) ≤ i.val := by positivity
  simp [visible, number, delta]
  linarith

theorem head_order (tau : Id → ℝ) (i j : Id) :
    headScore (panel tau) i < headScore (panel tau) j ↔ visible i < visible j := by
  simp only [headScore, panel, head_cosine]
  constructor
  · intro h
    by_contra! h'
    rcases h'.lt_or_eq with ht | he
    · exact (head_fraction_strict (visible_range j).1 ht).not_gt h
    · rw [he] at h
      exact h.false
  · exact head_fraction_strict (visible_range i).1

theorem visible_injective : Function.Injective visible := by
  rintro (i | o) (j | p) h
  · apply congrArg Sum.inl
    apply Fin.ext
    simpa [visible, number] using h
  · exact False.elim ((visible_inside i p).ne' h)
  · exact False.elim ((visible_inside j o).ne h)
  · apply congrArg Sum.inr
    apply Fin.ext
    simpa [visible, number] using h

theorem strict_heads (tau : Id → ℝ) : Function.Injective (headScore (panel tau)) := by
  intro i j h
  apply visible_injective
  by_contra ne
  rcases lt_or_gt_of_ne ne with h₁ | h₂
  · exact ((head_order tau i j).mpr h₁).ne h
  · exact ((head_order tau j i).mpr h₂).ne h.symm

theorem head_winners (priority : Ranking 16 48) (tau : Id → ℝ) :
    fullTop (orderBy priority (headScore (panel tau))) = insiders := by
  apply top_of_separation _ _ _ insiders_card
  rintro (i | o) hi (k | p) hp <;> simp [insiders, headSet] at hi hp
  exact (head_order tau _ _).mpr (visible_inside i p)

theorem scores_eq (tau : Id → ℝ) (h : InRange tau) : score (panel tau) = tau :=
  funext fun i ↦ full_cosine i (h i)

end ProbeLimits.FullPanels
