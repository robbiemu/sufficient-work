module

public import SharedAxes.Plane.Embedding
public import SharedAxes.Plane.Frontier
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The deterministic tradeoff. Choose the common plane axes along a shortest
arc between the preferred pairs. Every ambient design is weakly dominated
by one such point, and every such point lifts to a supplied-width design. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Plane

open Matrix Finset Real

variable {m n k : ℕ}

open Set

variable {a b : ℕ}

def Fixed (A : Matrix (Fin m) (Fin k) ℝ) (B : Matrix (Fin k) (Fin a) ℝ)
    (D : Matrix (Fin k) (Fin b) ℝ) (u v : ℝ) : Prop :=
  ∃ p : Policy A B D, p.lossOne = u ∧ p.lossTwo = v

variable {A : Matrix (Fin m) (Fin k) ℝ} {B : Matrix (Fin k) (Fin a) ℝ}
    {D : Matrix (Fin k) (Fin b) ℝ}

theorem fixed_values (budget : ℝ) :
    values (Fixed A B D) budget = budgetValues A B D budget := by
  ext r
  constructor
  · rintro ⟨s,⟨p,er,es⟩,h⟩
    exact ⟨p,er,es.trans_le h⟩
  · rintro ⟨p,er,h⟩
    exact ⟨_,⟨p,er,rfl⟩,h⟩

theorem fixed_frontier (hB : Contraction (A * B)) (hD : Contraction (A * D))
    (f : Frame (A * B) (A * D))
    (s : Spectrum (f.Uᵀ * (A * B))) (t : Spectrum (f.Uᵀ * (A * D)))
    (hs : s.b < s.a) (ht : t.b < t.a) :
    Frontier (Fixed A B D) (d s.a s.b) (d t.a t.b) (gap s.axes t.axes) := by
  have hgap := gap_mem s.axes t.axes
  have sub : Icc 0 (gap s.axes t.axes) ⊆ Icc 0 (π/4) := Icc_subset_Icc le_rfl hgap.2
  refine ⟨hgap.1, (d_increasing s.nonneg hs).mono sub, (d_increasing t.nonneg ht).mono sub,
    (d_continuous t.nonneg ht).mono sub, ?_, ?_⟩
  · intro x hx
    obtain ⟨P,hx₁,hx₂⟩ := gap_split _ _ hx
    rw [← hx₁,← hx₂]
    exact extend_policy hB hD f s t hs ht P
  · rintro _ _ ⟨p,rfl,rfl⟩
    obtain ⟨P,hp,hq⟩ := compress_policy f s t hs ht p
    have hl := gap_mem P s.axes
    have hr := gap_mem P t.axes
    let x := min (gap P t.axes) (gap s.axes t.axes)
    have hx : x ∈ Icc 0 (gap s.axes t.axes) :=
      ⟨le_min hr.1 hgap.1,min_le_right _ _⟩
    have hleft : gap s.axes t.axes - x ≤ gap P s.axes := by
      rw [sub_le_iff_le_add', ← sub_le_iff_le_add]
      exact le_min (sub_le_iff_le_add'.mpr (gap_triangle _ _ _))
        (sub_le_self _ hl.1)
    exact ⟨x,hx,((d_increasing s.nonneg hs).monotoneOn (sub (other_angle hx)) hl hleft).trans hp,
      ((d_increasing t.nonneg ht).monotoneOn (sub hx) hr (min_le_left _ _)).trans hq⟩

theorem gap_pos (hn : ¬ Commute (gram (A * B)) (gram (A * D)))
    (f : Frame (A * B) (A * D))
    (s : Spectrum (f.Uᵀ * (A * B))) (t : Spectrum (f.Uᵀ * (A * D)))
    (hs : s.b < s.a) (ht : t.b < t.a)
    (curve : Frontier (Fixed A B D) (d s.a s.b) (d t.a t.b) (gap s.axes t.axes)) :
    0 < gap s.axes t.axes := by
  apply curve.width.lt_of_ne
  intro e
  obtain ⟨p,hp,hq⟩ := curve.attain 0 (left_mem_Icc.mpr curve.width)
  rw [← e,sub_zero,floor f.iso f.first s hs] at hp
  rw [floor f.iso f.second t ht] at hq
  exact hn (p.commute_of_attains hp hq)

end SharedAxes.Plane
