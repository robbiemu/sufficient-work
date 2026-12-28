module

public import ProbeLimits.FullPanels.Rule

/-! Express the two sampling strata in the diagnostic's public readout order.
Relabeling an entire adaptive tree maps only its requested IDs and preserves the replies. -/

@[expose] public section

noncomputable section

namespace ProbeLimits.FullPanels

open Finset Neighbors

def relabel (headRank : Ranking 16 48) : Id ≃ Id := finSumFinEquiv.trans headRank.symm

theorem fullTop_map (e : Id ≃ Id) (rank : Ranking 16 48) :
    (fullTop (e.trans rank)).map e.toEmbedding = fullTop rank := by
  ext y
  constructor
  · rintro hy
    obtain ⟨x,hx,rfl⟩ := mem_map.mp hy
    exact (mem_fullTop rank _).mpr ((mem_fullTop (e.trans rank) x).mp hx)
  · intro hy
    refine mem_map.mpr ⟨e.symm y, (mem_fullTop _ _).mpr ?_, e.apply_symm_apply _⟩
    simpa only [Equiv.trans_apply, Equiv.apply_symm_apply] using (mem_fullTop rank y).mp hy

theorem map_insiders (headRank : Ranking 16 48) :
    insiders.map (relabel headRank).toEmbedding = fullTop headRank := by
  have rel : (relabel headRank).trans headRank = finSumFinEquiv := by
    ext i
    simp [relabel]
  have htop : fullTop (finSumFinEquiv : Ranking 16 48) = insiders := by
    ext i
    cases i <;> simp [mem_fullTop, insiders, headSet]
  simpa only [rel, htop] using fullTop_map (relabel headRank) headRank

theorem inter_insiders (T : Finset Id) : (T ∩ insiders).card = T.toLeft.card := by
  have h : T ∩ insiders = T.toLeft.disjSum ∅ := by
    ext i
    cases i <;> simp [insiders, headSet]
  simp [h]

theorem relabeled_hits (headRank fullRank : Ranking 16 48) :
    (fullTop ((relabel headRank).trans fullRank)).toLeft.card =
      (fullTop fullRank ∩ fullTop headRank).card := by
  let T := fullTop ((relabel headRank).trans fullRank)
  calc
    _ = (T ∩ insiders).card := (inter_insiders T).symm
    _ = ((T ∩ insiders).map (relabel headRank).toEmbedding).card := (card_map _).symm
    _ = _ := by rw [map_inter, map_insiders, show T.map (relabel headRank).toEmbedding = _ from fullTop_map _ _]

theorem relabeled_perfect (headRank fullRank : Ranking 16 48) :
    fullTop ((relabel headRank).trans fullRank) = insiders ↔ fullTop fullRank = fullTop headRank := by
  rw [← fullTop_map (relabel headRank) fullRank, ← map_insiders headRank]
  exact (map_injective _).eq_iff.symm

/-- Relabel the questions in a decision tree, preserving their dependence on replies. -/
def rename {Reply J : Type*} (e : Id ≃ J) (tree : Policy Reply) : ProbeTree J Reply Bool :=
  match tree with
  | .stop a => .stop a
  | .ask i next => .ask (e i) fun v ↦ rename e (next v)

theorem rename_run {Reply J : Type*} [DecidableEq J] (e : Id ≃ J) (tree : Policy Reply) (g : J → Reply) :
    (((rename e tree).run g).1.map Prod.fst).toFinset =
      (queried tree (g ∘ e)).map e.toEmbedding ∧
    ((rename e tree).run g).2 = (view tree (g ∘ e)).approve := by
  induction tree with
  | stop a => exact ⟨by simp [rename,ProbeTree.run],rfl⟩
  | ask i next ih =>
    obtain ⟨probes,decision⟩ := ih (g (e i))
    exact ⟨by simpa [rename, ProbeTree.run, queried_ask] using congrArg (insert (e i)) probes, decision⟩

theorem rename_spec {Reply : Type*} (e : Id ≃ Id) (tree : Policy Reply) (g : Oracle Reply) :
    queried (rename e tree) g = (queried tree (g ∘ e)).map e.toEmbedding ∧
    (view (rename e tree) g).approve = (view tree (g ∘ e)).approve :=
  rename_run e tree g

end ProbeLimits.FullPanels
