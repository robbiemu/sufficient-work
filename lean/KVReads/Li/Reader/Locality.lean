module

public import KVReads.Li.Reader.Proposals
public import KVReads.Li.Marks.Locality

/-! # Dependence on the original scores and values

After the integer search, only the winning rows need re-scoring.
After planning, the gap loop determines which keys reach the local
tests. The integer output uses the reported addresses and the window.
All three statements refer to the same receipt. -/

@[expose] public section

open MeasureTheory

namespace KVReads.Li

open Finset
open Halfspace (lookup precision)

variable {B m H b : ℕ} {p : Plan B m H} {R : Window B m} {z : Seeds B m}
  {r : Reports B m H} {s s' : Scores B m H} {V V' : Values B m} {w : ℕ}

def Coupled (p : Plan B m H) (z : Seeds B m) :=
  ∀ j, Marks.Coupled (caps p.summary p.grid m j) (z j)

theorem issue_local (v : Summary B H) (g : Grid H) (w : ℕ)
    (hs : ∀ h a, a ∈ addresses R ∨ a ∈ hits R r h → s h a = s' h a)
    (hv : ∀ a ∈ valueRows R r, V a = V' a) :
    issue s v g R V w r = issue s' v g R V' w r := by
  unfold issue
  apply congrArg Vector.ofFn
  funext h
  dsimp only
  refine congrArg (Answer.mk (hits R r h)) (congrArg Vector.ofFn (funext fun i => ?_))
  refine Accuracy.integerRun_congr (addresses R) (hits R r h) w (g h).s
    (A := scaled s v g h) (A' := scaled s' v g h) (v := V) (v' := V') i ?_ ?_
  · intro a ha
    rw [scaled, scaled, hs h a ha]
  · intro a ha
    have hc : a ∈ valueRows R r := mem_union.mpr (ha.imp_right fun hh =>
      mem_biUnion.mpr ⟨h, mem_univ h, hh⟩)
    rw [hv a hc]

variable [NeZero B] [NeZero m] [NeZero H] {db : Cache b B m}
  {Q : Queries H} {f : Policy H}

theorem Ready.coupled (hp : Ready db Q f p) : ∀ᵐ z ∂law B m, Coupled p z :=
  ae_all_iff.mpr fun j => (measurePreserving_eval (fun _ : Fin B => Marks.source m) j
    ).quasiMeasurePreserving.ae (Marks.ae_coupled m
      (Grid.cap_pos hp.valid hp.sound.positive (precision (B*m)) j) (Grid.cap_unit ..))

/-- The same arbitrary alternative scores may be used at every attempt.
Even the fees of earlier inconclusive attempts agree. -/
theorem observe_local (hv : Sound s p.summary) (hg : Grid.Valid p.grid)
    (hw : precision (B*m) ≤ w) (hz : Coupled p z)
    (hr : Matched s p.summary p.grid z r)
    (agree : ∀ h a, a ∈ proposals r → s h a = s' h a) (fuel : ℕ) :
    observe s p.summary p.grid w (streams z) fuel =
      observe s' p.summary p.grid w (streams z) fuel := by
  rw [observe_eq, observe_eq]
  apply congrArg collect
  funext j
  refine Marks.run_local (Grid.valid_boxes hv hg j hw) (hz j) ?_ _ _
  intro l i h hi
  have ha : (j,i) ∈ proposals r := mem_addresses.mpr (((hr j).proposals i).mpr hi)
  simp only [Grid.boxes, Grid.boxesAt, agree h (j,i) ha]

/-- An empty proposal set dispenses with every row comparison in the
block on every attempt, even when the gap pass itself must be retried. -/
theorem empty_block (hv : Sound s p.summary) (hg : Grid.Valid p.grid)
    (hz : Coupled p z) (hr : Matched s p.summary p.grid z r) (j : Fin B)
    (skip : (lookup r j).proposals = ∅) (attempt : ℕ) :
    Marks.delivered (caps p.summary p.grid m j) (streams z j) attempt = 0 := by
  refine Marks.delivered_empty (Grid.cap_pos hg hv.positive _ j) (Grid.cap_unit ..) (hz j) ?_ _
  intro i
  exact lt_of_not_ge fun hi => (notMem_empty i) (skip ▸ ((hr j).proposals i).mpr hi)

end KVReads.Li
