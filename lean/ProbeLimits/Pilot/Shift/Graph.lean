module

public import ProbeLimits.Pilot.Hinge

/-! The simultaneous edge shift from §4.2. Outside the two chosen vertices
the graph stays fixed. The receiving and giving vertices get the union and
intersection of their former outside neighborhoods. -/

@[expose] public section

namespace ProbeLimits.Pilot.Shift

open Finset Rank Rank.Bound

variable {e : Edges} {s t : Pool} {a b x y : Row}

theorem adjacent_swap (e : Edges) (x y : Row) :
    y ∈ adjacent e x ↔ x ∈ adjacent e y := by
  simp only [mem_adj, or_comm]

/-- One endpoint is the distinguished vertex and the other satisfies `P`. -/
def incident (v : Row) (P : Row → Prop) (x y : Row) : Prop :=
  (x = v ∧ P y) ∨ (y = v ∧ P x)

def outside (a b x : Row) : Prop := x ≠ a ∧ x ≠ b

def relation (e : Edges) (a b x y : Row) : Prop :=
  (outside a b x ∧ outside a b y ∧ y ∈ adjacent e x) ∨
  (incident a (· = b) x y ∧ b ∈ adjacent e a) ∨
  incident a (fun z ↦ outside a b z ∧ (z ∈ adjacent e a ∨ z ∈ adjacent e b)) x y ∨
  incident b (fun z ↦ outside a b z ∧ (z ∈ adjacent e a ∧ z ∈ adjacent e b)) x y

private theorem relation_swap (e : Edges) (a b x y : Row) :
    relation e a b x y ↔ relation e a b y x := by
  have flip (v : Row) (P : Row → Prop) : incident v P x y ↔ incident v P y x := or_comm
  apply or_congr _ (or_congr (and_congr (flip ..) Iff.rfl) (or_congr (flip ..) (flip ..)))
  exact ⟨fun ⟨hx, hy, h⟩ ↦ ⟨hy, hx, (adjacent_swap e x y).mp h⟩,
    fun ⟨hy, hx, h⟩ ↦ ⟨hx, hy, (adjacent_swap e x y).mpr h⟩⟩

/-- Shift every private outside neighbor of `b` to `a` simultaneously. -/
noncomputable def toward (e : Edges) (s : Pool) (a b : Row) : Edges := by
  classical
  exact (s ×ˢ s).filter fun p ↦ p.1 < p.2 ∧ relation e a b p.1 p.2

private theorem mem_toward :
    (x,y) ∈ toward e s a b ↔ x ∈ s ∧ y ∈ s ∧ x < y ∧ relation e a b x y := by
  classical
  simp [toward, and_assoc]

theorem on_toward (e : Edges) (s : Pool) (a b : Row) : On (toward e s a b) s := by
  rintro ⟨x,y⟩ h
  obtain ⟨hx,hy,hxy,_⟩ := mem_toward.mp h
  exact ⟨hxy,hx,hy⟩

private theorem adj_toward (hx : x ∈ s) (hy : y ∈ s) (hxy : x ≠ y) :
    y ∈ adjacent (toward e s a b) x ↔ relation e a b x y := by
  rcases lt_or_gt_of_ne hxy with h|h
  · simp [mem_adj, mem_toward, hx, hy, h, h.asymm]
  · simpa [mem_adj, mem_toward, hx, hy, h, h.asymm] using relation_swap e a b y x

theorem first_adj (ha : a ∈ s) (hx : x ∈ s) (hab : a ≠ b) (hxa : x ≠ a) (hxb : x ≠ b) :
    x ∈ adjacent (toward e s a b) a ↔ x ∈ adjacent e a ∨ x ∈ adjacent e b := by
  rw [adj_toward ha hx hxa.symm]
  simp [relation, incident, outside, hxa, hxb, hab]

theorem second_adj (hb : b ∈ s) (hx : x ∈ s) (hab : a ≠ b) (hxa : x ≠ a) (hxb : x ≠ b) :
    x ∈ adjacent (toward e s a b) b ↔ x ∈ adjacent e a ∧ x ∈ adjacent e b := by
  rw [adj_toward hb hx hxb.symm]
  simp [relation, incident, outside, hxa, hxb, hab.symm]

theorem pair_adj (ha : a ∈ s) (hb : b ∈ s) (hab : a ≠ b) :
    b ∈ adjacent (toward e s a b) a ↔ b ∈ adjacent e a := by
  rw [adj_toward ha hb hab]
  simp [relation, incident, outside, hab]

private theorem outside_edge (h : On e s) (hx : outside a b x) (hy : outside a b y) :
    (x,y) ∈ toward e s a b ↔ (x,y) ∈ e := by
  rw [mem_toward]
  simp only [relation, incident, hx, hy, hx.1, hx.2, hy.1, hy.2, false_and, or_false,
    true_and]
  constructor
  · rintro ⟨_, _, hxy, hed⟩
    rcases mem_adj.mp hed with h'|h'
    · exact h'
    · exact (hxy.asymm (h _ h').1).elim
  · intro hed
    obtain ⟨hxy, hxs, hys⟩ := h _ hed
    exact ⟨hxs, hys, hxy, mem_adj.mpr (Or.inl hed)⟩

theorem restrict_outside (h : On e s) (ha : a ∉ t) (hb : b ∉ t) :
    restrict (toward e s a b) t = restrict e t := by
  ext ⟨x,y⟩
  simp only [Bound.restrict, mem_filter]
  by_cases hx : x ∈ t
  · by_cases hy : y ∈ t
    · have out {z : Row} (hz : z ∈ t) : outside a b z :=
        ⟨fun h ↦ ha (h ▸ hz), fun h ↦ hb (h ▸ hz)⟩
      simp [hx, hy, outside_edge h (out hx) (out hy)]
    · simp [hy]
  · simp [hx]

end ProbeLimits.Pilot.Shift
