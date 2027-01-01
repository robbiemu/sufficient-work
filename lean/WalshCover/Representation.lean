module

public import WalshCover.Observation
public import WalshCover.Representation.Matroid

/-! Circuit covers of `[A | I]` are equivalent to hitting every nonzero dependence. -/

@[expose] public section

namespace WalshCover

open Matrix

variable {ι : Type} [Fintype ι] [DecidableEq ι] (A : Matrix ι ι ℝ)

/-- The two blocks with coefficient vectors `f` and `g` contribute `Af + g`. -/
private theorem column_combination (c : ι ⊕ ι → ℝ) :
    Fintype.linearCombination ℝ (column A) c = A.mulVec (c ∘ Sum.inl) + c ∘ Sum.inr := by
  rw [Fintype.linearCombination_apply, Fintype.sum_sum_type]
  change (∑ i, (c ∘ Sum.inl) i • Aᵀ i) +
    (∑ i, (c ∘ Sum.inr) i • (1 : Matrix ι ι ℝ)ᵀ i) = _
  rw [← vecMul_eq_sum, ← vecMul_eq_sum, vecMul_transpose, vecMul_transpose, one_mulVec]

/-- A dependent set contains the support of a relation `(f, -Af)` with `f ≠ 0`. -/
theorem columnMatroid_dep_iff (I : Set (ι ⊕ ι)) :
    (columnMatroid A).Dep I ↔
      ∃ f : ι → ℝ, f ≠ 0 ∧ Function.support (Sum.elim f (-A.mulVec f)) ⊆ I := by
  rw [Matroid.dep_iff, columnMatroid_ground, and_iff_left (Set.subset_univ I),
    columnMatroid_indep_iff, linearDepOn_iff',
    (Finsupp.linearEquivFunOnFinite ℝ ℝ (ι ⊕ ι)).symm.surjective.exists]
  simp only [Finsupp.mem_supported', Finsupp.linearEquivFunOnFinite_symm_apply,
    Finsupp.linearCombination_eq_fintype_linearCombination_apply, LinearEquiv.map_ne_zero_iff,
    ← Function.support_subset_iff', column_combination, add_eq_zero_iff_neg_eq]
  constructor
  · rintro ⟨c, hs, heq, hc⟩
    refine ⟨c ∘ Sum.inl, ?_, ?_⟩
    · intro h
      rw [h, mulVec_zero, neg_zero] at heq
      exact hc (funext (Sum.rec (congrFun h) (congrFun heq.symm)))
    · have h : Sum.elim (c ∘ Sum.inl) (c ∘ Sum.inr) = c := by
        funext i
        cases i <;> rfl
      rwa [heq, h]
  · rintro ⟨f, hf, hs⟩
    exact ⟨_, hs, rfl, fun h => hf (congrArg (· ∘ Sum.inl) h)⟩

/-- An edge in each circuit is equivalent to an edge from `supp f` to `supp (Af)`
for each nonzero vector `f`. No invertibility assumption is needed. -/
theorem covers_iff (N : ι → Finset ι) : Covers (columnMatroid A) N ↔ Hits A N := by
  constructor
  · intro h f hf
    have hd := (columnMatroid_dep_iff A _).mpr ⟨f, hf, Set.Subset.rfl⟩
    obtain ⟨C, hC, hcir⟩ := hd.exists_isCircuit_subset
    obtain ⟨x, y, hxy, hx, hy⟩ := h C hcir
    exact ⟨x, y, hxy, hC hx, neg_ne_zero.mp (hC hy)⟩
  · intro h C hcir
    obtain ⟨f, hf, hs⟩ := (columnMatroid_dep_iff A C).mp hcir.dep
    obtain ⟨x, y, hxy, hx, hy⟩ := h f hf
    exact ⟨x, y, hxy, hs hx, hs (neg_ne_zero.mpr hy)⟩

end WalshCover
