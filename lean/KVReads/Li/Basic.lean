module

public import KVReads.Li.Weight
public import KVReads.Li.Index.Basic

/-! # The complete-scan reference

A test is a head at a particular, preassigned level. It can repeat a query.
The index must return individual original addresses, even for equal rows.
The dense expressions in this file are a specification, never a paid input. -/

@[expose] public section

namespace KVReads.Li

open Finset

abbrev Address (B m : ℕ) := Fin B × Fin m
abbrev Coordinates := Fin 128 → ℚ
abbrev Keys (B m : ℕ) := Address B m → Coordinates
abbrev Queries (H : ℕ) := Fin H → Coordinates
abbrev Scores (B m H : ℕ) := Fin H → Address B m → ℚ
abbrev Window (B m : ℕ) := Fin B → Finset (Fin m)

variable {B m H : ℕ}

/-- Concatenate the given block lists with their original block tags.
The dependent sum is disjoint by construction. -/
def addresses (lists : Window B m) : Finset (Address B m) :=
  (univ.sigma lists).map (Equiv.sigmaEquivProd _ _).toEmbedding

@[simp] theorem mem_addresses {lists : Window B m} {a : Address B m} :
    a ∈ addresses lists ↔ a.2 ∈ lists a.1 := by
  simp [addresses, Equiv.sigmaEquivProd]

theorem address_count (lists : Window B m) :
    (addresses lists).card = ∑ j, (lists j).card := by
  simp [addresses, card_sigma]

/-- All 128 rational coordinates enter the original score. -/
def scores (K : Keys B m) (Q : Queries H) : Scores B m H :=
  fun h a => Index.dot (Q h) (K a)

/-- A separate block witness prevents the global maximum from concealing an
incorrect bound elsewhere in the index. -/
structure Maxima (s : Scores B m H) (peak : Fin B → Fin H → ℚ) : Prop where
  upper : ∀ j h i, s h (j,i) ≤ peak j h
  attained : ∀ j h, ∃ i, s h (j,i) = peak j h

variable [NeZero B] [NeZero m]

/-- The full scan's maximum is used only in the mathematical reference. -/
noncomputable def maximum (s : Scores B m H) (h : Fin H) :=
  univ.sup' univ_nonempty (s h)

noncomputable def deficit (s : Scores B m H) (h : Fin H) (a : Address B m) :=
  maximum s h - s h a

noncomputable def weights (s : Scores B m H) (h : Fin H) (a : Address B m) :=
  Weight.exactWeight (deficit s h a)

noncomputable def mass (s : Scores B m H) (h : Fin H) := ∑ a, weights s h a

theorem score_le (s : Scores B m H) (h : Fin H) (a : Address B m) :
    s h a ≤ maximum s h := le_sup' (s h) (mem_univ a)

theorem deficit_nonneg (s : Scores B m H) (h : Fin H) (a : Address B m) :
    0 ≤ deficit s h a := sub_nonneg.mpr (score_le s h a)

theorem weight_pos (s : Scores B m H) (h : Fin H) (a : Address B m) :
    0 < weights s h a := Weight.positive _

theorem max_witness (s : Scores B m H) (h : Fin H) : ∃ a, maximum s h = s h a := by
  obtain ⟨a, _, he⟩ := exists_mem_eq_sup' univ_nonempty (s h)
  exact ⟨a, he⟩

theorem mass_ge_one (s : Scores B m H) (h : Fin H) : 1 ≤ mass s h := by
  obtain ⟨a, ha⟩ := max_witness s h
  have hw : weights s h a = 1 := by simp [weights, deficit, ha]
  exact hw.ge.trans (single_le_sum (fun i _ => (weight_pos s h i).le) (mem_univ a))

end KVReads.Li
