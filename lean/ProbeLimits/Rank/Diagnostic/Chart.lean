module

public import ProbeLimits.Rank.Panel
public import ProbeLimits.Rank.Diagnostic.Game
import Mathlib.Tactic.FinCases

/-! Embed the strict four-coordinate banks in the unrestricted diagnostic game.
The chart uses padded projections. The diagnostic itself sees two coordinates. -/

@[expose] public section

noncomputable section

namespace ProbeLimits.Rank.Diagnostic

open Finset MeasureTheory

open Neighbors FullPanels
open scoped InnerProductSpace

/-- Fixed identification of the sum labels with their positions in the perfect order. -/
def labels : Ranking 16 48 := finSumFinEquiv

def readout : Fin 2 ↪ Fin 4 := Fin.castAddEmb 2

private theorem zero_fill (x : Gradient.Space) :
    Gradient.head x = Gradient.four (project readout x 0) (project readout x 1) 0 0 := rfl

private theorem head_norm (x : Gradient.Space) :
    ‖project readout x‖ = ‖Gradient.head x‖ := by
  rw [zero_fill, EuclideanSpace.norm_eq, EuclideanSpace.norm_eq]
  simp [Fin.sum_univ_two,Fin.sum_univ_four,Gradient.four]

theorem head_cosine (x y : Gradient.Space) :
    FullPanels.cosine (project readout x) (project readout y) =
      Gradient.cosine (Gradient.head x) (Gradient.head y) := by
  rw [FullPanels.cosine, Gradient.cosine, head_norm, head_norm]
  congr 1
  rw [zero_fill x,zero_fill y]
  simp [EuclideanSpace.inner_eq_star_dotProduct, dotProduct, Fin.sum_univ_two,
    Fin.sum_univ_four,Gradient.four]

def panel (slots : Row → ℕ) : Panel (Fin 4) :=
  ⟨Gradient.query, Gradient.bank slots ∘ labels, labels⟩

private theorem proj_eq {x y : Gradient.Space} (h : Gradient.head x = Gradient.head y) :
    project readout x = project readout y := by
  have a := congrArg (fun v : Gradient.Space ↦ v 0) h
  have b := congrArg (fun v : Gradient.Space ↦ v 1) h
  ext i
  fin_cases i
  · exact a
  · exact b

theorem public_data (m : Finset Row) :
    (panel (movedKey m)).observations readout = (panel baseKey).observations readout := by
  obtain ⟨heads,lens,_⟩ := Gradient.observations m
  change Observations.mk _ _ _ _ = Observations.mk _ _ _ _
  congr 1
  · exact funext (fun i ↦ proj_eq (heads (labels i)))
  · exact funext (fun i ↦ (lens (labels i)).1.trans (lens (labels i)).2.symm)

private theorem scale_ne : Gradient.scale ≠ 0 := by
  unfold Gradient.scale
  positivity

theorem valid (slots : Row → ℕ) : (panel slots).Valid readout := by
  have q : (panel slots).q 0 ≠ 0 := mul_ne_zero scale_ne one_ne_zero
  refine ⟨fun h ↦ q (by rw [h]; rfl), ?_, ?_⟩
  · intro h
    apply q
    change project readout (panel slots).q 0 = 0
    rw [h]
    rfl
  intro i
  have lt : ((labels i).val : ℝ) < 64 := by exact_mod_cast (labels i).isLt
  have pos : 0 < Gradient.headLevel (labels i) :=
    div_pos (sub_pos.mpr lt) (by norm_num)
  have row : (panel slots).rows i 0 ≠ 0 := mul_ne_zero scale_ne pos.ne'
  refine ⟨fun h ↦ row (by rw [h]; rfl), ?_⟩
  intro h
  apply row
  change project readout ((panel slots).rows i) 0 = 0
  rw [h]
  rfl

private theorem agrees (e : Ranking 16 48)
    (sorted : ∀ i j, labels i < labels j → e i < e j) : e = labels := by
  let p : Equiv.Perm Row := labels.symm.trans e
  have hp : StrictMono p := fun {i j} hij ↦
    sorted _ _ (by simpa using hij : labels (labels.symm i) < labels (labels.symm j))
  have hs : StrictMono p.symm := by
    intro i j h
    rw [← hp.lt_iff_lt]
    simpa
  apply Equiv.ext
  intro i
  have a : labels i ≤ p (labels i) := hp.le_apply
  have b : p (labels i) ≤ p.symm (p (labels i)) := hs.le_apply
  rw [Equiv.symm_apply_apply] at b
  simpa [p] using b.antisymm a

theorem head_order : ((panel baseKey).observations readout).readoutRank readout = labels := by
  apply agrees
  intro i j h
  refine (orderBy_lt _ _ i j).mpr (.inl ?_)
  simp only [Panel.observations,head_cosine]
  exact Gradient.base_perfect.1 h

theorem perfect : (panel baseKey).fullRank =
    ((panel baseKey).observations readout).readoutRank readout := by
  rw [head_order]
  apply agrees
  intro i j h
  refine (orderBy_lt _ _ i j).mpr (.inl ?_)
  exact neg_lt_neg_iff.mp (Gradient.base_perfect.2 h)

private theorem marked_lt (m : Finset Row) (i j : Row) :
    order readout (panel (movedKey m)) i < order readout (panel (movedKey m)) j ↔
      Gradient.fullKey (Gradient.bank (movedKey m)) i <
      Gradient.fullKey (Gradient.bank (movedKey m)) j := by
  rw [order,public_data,head_order]
  simp only [Equiv.trans_apply,Panel.fullRank,orderBy_lt,panel,Function.comp_apply,
    Equiv.apply_symm_apply]
  have inj := Gradient.marked_keys_injective m
  constructor
  · rintro (h|⟨h,hp⟩)
    · exact neg_lt_neg h
    · exact (hp.ne (inj (congrArg Neg.neg h.symm))).elim
  · intro h
    exact .inl (neg_lt_neg_iff.mp h)

theorem marked_tau (m : Finset Row) :
    kendall (order readout (panel (movedKey m))) =
      kendall (Gradient.fullKey (Gradient.bank (movedKey m))) := by
  have hg : inversions (order readout (panel (movedKey m))) =
      inversions (Gradient.fullKey (Gradient.bank (movedKey m))) := by
    ext ⟨i,j⟩
    simp only [inversions,mem_filter,marked_lt]
  rw [kendall,kendall,hg]

end ProbeLimits.Rank.Diagnostic
