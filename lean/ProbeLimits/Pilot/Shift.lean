module

public import ProbeLimits.Pilot.Hinge
public import ProbeLimits.Pilot.Shift.Pairing
import Mathlib.Data.Finset.Max

/-! The graph compression in §5.2 uses the simultaneous shift cited there
from Zhao. It suffices to shift toward the first vertex. Each nontrivial
step removes at least one of its missing neighbors. If an uncovered vertex
has no edge to shift, it is isolated. -/

@[expose] public section

namespace ProbeLimits.Pilot

open Finset Rank Rank.Bound

namespace Shift

private theorem first_gains_neighbor {e : Edges} {s : Pool} {a b x : Row}
    (h : On e s) (ha : a ∈ s) (hb : b ∈ s) (hab : a ≠ b)
    (hx : x ∈ s) (hxa : x ≠ a) (hxb : x ≠ b)
    (missing : x ∉ adjacent e a) (edge : x ∈ adjacent e b) :
    (adjacent e a).card < (adjacent (toward e s a b) a).card := by
  have sub : adjacent e a ⊆ adjacent (toward e s a b) a := by
    intro y hy
    obtain ⟨hya, hys⟩ := mem_erase.mp (h.adj_subset a hy)
    by_cases hyb : y = b
    · subst y
      exact (pair_adj ha hb hab).mpr hy
    · exact (first_adj ha hys hab hya hyb).mpr (Or.inl hy)
  apply card_lt_card
  apply (Finset.ssubset_iff_of_subset sub).mpr
  exact ⟨x, (first_adj ha hx hab hxa hxb).mpr (Or.inr edge), missing⟩

private theorem compress_at {s : Pool} {a : Row} (ha : a ∈ s) (j r : ℕ)
    (e : Edges) (h : On e s) :
    ∃ f : Edges, On f s ∧ f.card = e.card ∧ hinge e s j r ≤ hinge f s j r ∧
      ∃ v ∈ s, adjacent f v = ∅ ∨ adjacent f v = s.erase v := by
  by_cases full : adjacent e a = s.erase a
  · exact ⟨e, h, rfl, le_rfl, a, ha, Or.inr full⟩
  obtain ⟨x, hx, missing⟩ := Finset.exists_of_ssubset
    (Finset.ssubset_iff_subset_ne.mpr ⟨h.adj_subset a, full⟩)
  obtain ⟨hxa, hxs⟩ := mem_erase.mp hx
  by_cases isolated : adjacent e x = ∅
  · exact ⟨e, h, rfl, le_rfl, x, hxs, Or.inl isolated⟩
  obtain ⟨b, hb⟩ := Finset.nonempty_iff_ne_empty.mpr isolated
  obtain ⟨hbx, hbs⟩ := mem_erase.mp (h.adj_subset x hb)
  have edge := (adjacent_swap e x b).mp hb
  have hab : a ≠ b := by
    intro eq
    exact missing (eq.symm ▸ edge)
  let g := toward e s a b
  have hg : On g s := on_toward e s a b
  have gain := first_gains_neighbor h ha hbs hab hxs hxa hbx.symm missing edge
  have bound := card_le_card (hg.adj_subset a)
  have fewer : (s.erase a).card - (adjacent g a).card <
      (s.erase a).card - (adjacent e a).card := by
    change (adjacent e a).card < (adjacent g a).card at gain
    omega
  obtain ⟨f, hf, size, loss, endpoint⟩ := compress_at ha j r g hg
  exact ⟨f, hf, size.trans (card_toward h ha hbs hab),
    (hinge_le_toward h ha hbs hab j r).trans loss, endpoint⟩
termination_by (s.erase a).card - (adjacent e a).card
decreasing_by exact fewer

end Shift

/-- A graph with an isolated or universal vertex attains at least the given
hinge sum on the same pool, with exactly the original number of edges. -/
theorem compressed {e : Edges} {s : Pool} (h : On e s) (hs : s.Nonempty) (j r : ℕ) :
    ∃ f : Edges, On f s ∧ f.card = e.card ∧ hinge e s j r ≤ hinge f s j r ∧
      ∃ v ∈ s, adjacent f v = ∅ ∨ adjacent f v = s.erase v :=
  Shift.compress_at (s.min'_mem hs) j r e h

end ProbeLimits.Pilot
