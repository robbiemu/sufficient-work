module

public import KVReads.Halfspace.Geometry.SignCells
public import Mathlib.Data.Fintype.Pi

/-!
# Counting sign classes, including their boundaries

Restrict the affine tests to a translate of a linear subspace. Deleting
one test leaves at most three refinements of each old word. Each word
that gains any refinements is realized on the new zero plane. Unless
there are no gains, this restriction lowers the dimension.
-/

@[expose] public section

namespace KVReads.Halfspace.Geometry.Arrangement

open Finset Matrix

variable {d v : ℕ}

/-- The finite set of words realizable on an affine space is used only in
the counting proof. The writer computes just the actual rows' words. -/
noncomputable def patterns (F : Tests d v) (o : Space d) (W : Direction d) : Finset (Word v) := by
  classical
  exact univ.filter fun t => ∃ x, x - o ∈ W ∧ word F x = t

theorem mem_patterns {F : Tests d v} {o : Space d} {W : Direction d} {t : Word v} :
    t ∈ patterns F o W ↔ ∃ x, x - o ∈ W ∧ word F x = t := by
  classical
  simp [patterns]

variable (F : Tests d (v+1)) (o : Space d) (W : Direction d)

noncomputable def fiber (t : Word v) : Finset (Word (v+1)) :=
  (patterns F o W).filter fun s => vecTail s = t

noncomputable def gains : Finset (Word v) :=
  (patterns (vecTail F) o W).filter fun t => 1 < (fiber F o W t).card

theorem same_word {s t : Word (v+1)} (ht : vecTail s = vecTail t) (hh : s 0 = t 0) :
    s = t :=
  (cons_head_tail s).symm.trans
    ((vecCons_inj.mpr ⟨hh, ht⟩).trans (cons_head_tail t))

theorem fiber_le_three (t : Word v) : (fiber F o W t).card ≤ 3 := by
  have h : (fiber F o W t).card ≤ (univ : Finset Ordering).card := by
    refine card_le_card_of_injOn (fun s => s 0) (fun s _ => mem_univ _) ?_
    intro s hs u hu he
    exact same_word ((mem_filter.mp hs).2.trans (mem_filter.mp hu).2.symm) he
  exact h.trans_eq (by decide)

theorem count_step :
    (patterns F o W).card ≤ (patterns (vecTail F) o W).card + 2 * (gains F o W).card := by
  have ht : Set.MapsTo vecTail (patterns F o W : Set (Word (v+1)))
      (patterns (vecTail F) o W : Set (Word v)) := by
    intro s hs
    obtain ⟨x, hx, rfl⟩ := mem_patterns.mp hs
    exact mem_patterns.mpr ⟨x, hx, rfl⟩
  rw [card_eq_sum_card_fiberwise ht]
  calc
    _ ≤ ∑ t ∈ patterns (vecTail F) o W, (1 + if 1 < (fiber F o W t).card then 2 else 0) := by
      refine sum_le_sum fun t _ => ?_
      change (fiber F o W t).card ≤ _
      have := fiber_le_three F o W t
      split <;> omega
    _ = _ := by
      rw [sum_add_distrib, ← sum_filter, sum_const, sum_const, smul_eq_mul,
        smul_eq_mul, mul_one, mul_comm _ 2]
      rfl

theorem gain_on_cut {t : Word v} (ht : t ∈ gains F o W) :
    cut W (F 0) < W ∧ ∃ z, z - o ∈ W ∧ eval (F 0) z = 0 ∧ word (vecTail F) z = t := by
  obtain ⟨s, hs, u, hu, hn⟩ := one_lt_card.mp (mem_filter.mp ht).2
  obtain ⟨hs, hst⟩ := mem_filter.mp hs
  obtain ⟨hu, hut⟩ := mem_filter.mp hu
  obtain ⟨x, hx, rfl⟩ := mem_patterns.mp hs
  obtain ⟨y, hy, rfl⟩ := mem_patterns.mp hu
  have htail : word (vecTail F) x = word (vecTail F) y := hst.trans hut.symm
  have hne : side (eval (F 0) x) ≠ side (eval (F 0) y) :=
    fun he => hn (same_word htail he)
  obtain ⟨a, b, ha, hb, hs, hz⟩ := side_ne_zero_mix hne
  exact ⟨cut_lt hx hy hne, a • x + b • y, combo_mem hx hy hs,
    (eval_combo _ _ _ hs).trans hz, (word_combo htail ha hb hs).trans hst⟩

theorem gains_restrict (hg : (gains F o W).Nonempty) :
    Module.finrank ℚ (cut W (F 0)) < Module.finrank ℚ W ∧
    ∃ z, gains F o W ⊆ patterns (vecTail F) z (cut W (F 0)) := by
  obtain ⟨_, ht⟩ := hg
  obtain ⟨hd, z, hz, he, _⟩ := gain_on_cut F o W ht
  refine ⟨Submodule.finrank_lt_finrank_of_lt hd, z, ?_⟩
  intro t ht
  obtain ⟨_, y, hy, hy0, hyt⟩ := gain_on_cut F o W ht
  exact mem_patterns.mpr ⟨y, cut_mem hy hz hy0 he, hyt⟩

end KVReads.Halfspace.Geometry.Arrangement
