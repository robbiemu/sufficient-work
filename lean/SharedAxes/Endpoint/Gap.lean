module

public import SharedAxes.Endpoint.Private
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Uniform separation at a failed private test. Minimize the sum of block costs
on all pairs of bases before requiring any particular output alignment. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Endpoint

open Matrix Finset

variable {m n k : ℕ}

theorem compact_axes (m : ℕ) : CompactSpace (Axes m) := by
  let box : Set (Fin m → Fin m → ℝ) := Set.Icc (fun _ _ ↦ -1) (fun _ _ ↦ 1)
  have hbox : IsCompact box := isCompact_Icc
  let f : (Fin m → Fin m → ℝ) → Matrix (Fin m) (Fin m) ℝ := Matrix.of
  have hf : Continuous f := continuous_matrix fun i j ↦ continuous_apply_apply i j
  have hc : IsClosed (Axes m : Set (Matrix (Fin m) (Fin m) ℝ)) := by
    have eq : (Axes m : Set (Matrix (Fin m) (Fin m) ℝ)) = {x | x * xᵀ = 1} := by
      ext x
      exact mem_orthogonalGroup_iff _ _
    rw [eq]
    exact isClosed_eq (continuous_id.matrix_mul continuous_id.matrix_transpose) continuous_const
  apply (isCompact_iff_compactSpace (s := (Axes m : Set (Matrix (Fin m) (Fin m) ℝ)))).mp
  apply (hbox.image hf).of_isClosed_subset hc
  intro x hx
  have b (i j : Fin m) := abs_le.mp ((axes_contraction (⟨x,hx⟩ : Axes m)).1.abs_entry_le_one i j)
  exact ⟨fun i j ↦ x i j, ⟨fun i j ↦ (b i j).1, fun i j ↦ (b i j).2⟩,rfl⟩

variable (C : Matrix (Fin m) (Fin k) ℝ) (D : Matrix (Fin m) (Fin n) ℝ)

theorem continuous_entries :
    Continuous (fun pq : Axes m × Axes k ↦ entrySum (inAxes pq.1 C pq.2)) := by
  have hp : Continuous (fun pq : Axes m × Axes k ↦ pq.1.val) := continuous_fst.subtype_val
  have hq : Continuous (fun pq : Axes m × Axes k ↦ pq.2.val) := continuous_snd.subtype_val
  have h := (hp.matrix_transpose.matrix_mul (continuous_const (y := C))).matrix_mul hq
  exact continuous_finsetSum _ fun i _ ↦ continuous_finsetSum _ fun j _ ↦ (h.matrix_elem i j).abs

private theorem uniform {α : Type*} [TopologicalSpace α] [CompactSpace α] [Nonempty α]
    (c : ℝ) (f : α → ℝ) (hc : Continuous f) (h : ∀ x, c < f x) :
    ∃ ε : ℝ, 0 < ε ∧ ∀ x, c + ε ≤ f x := by
  obtain ⟨x,_,hl⟩ := isCompact_univ.exists_isMinOn Set.univ_nonempty hc.continuousOn
  refine ⟨f x - c,sub_pos.mpr (h x),fun y ↦ ?_⟩
  exact le_trans (by linarith : c + (f x - c) ≤ f x) (hl (Set.mem_univ y))

theorem strict_gap (h : ¬ Compatible C D) :
    ∃ ε : ℝ, 0 < ε ∧ ∀ (P : Axes m) (Q : Axes k), blockSum C D + ε ≤ blockEntries C D P Q := by
  let := compact_axes m
  let := compact_axes k
  let f (pq : Axes m × Axes k) := blockEntries C D pq.1 pq.2
  have hc : Continuous f := continuous_finsetSum _ fun j _ ↦ continuous_entries (proj D j * C)
  have gt (x : Axes m × Axes k) : blockSum C D < f x :=
    (block_bound C D x.1 x.2).lt_of_ne fun e ↦ h (necessary C D x.1 x.2 e.symm)
  obtain ⟨ε,hε,he⟩ := uniform _ f hc gt
  exact ⟨ε,hε,fun P Q ↦ he (P,Q)⟩

end SharedAxes.Endpoint
