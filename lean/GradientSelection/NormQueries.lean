module

public import Mathlib.Basic.Real.Basic
public import Mathlib.Data.Finset.Card
public import Mathlib.Data.Fintype.Card
public import Mathlib.Order.Prod.Lex.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/-! Exact query certificates for a positive stratum with independent norm floors. -/

@[expose] public section

open Prod.Lex

namespace GradientSelection

variable {N : ℕ}

/-- Descending score, with smaller candidate ID first. -/
noncomputable def normKey (q d : Fin N → ℝ) (i : Fin N) : ℝ ×ₗ (Fin N)ᵒᵈ :=
  toLex (q i / d i, OrderDual.toDual i)

def StrictCutoff {K : Type*} [LT K] (S : Finset (Fin N)) (key : Fin N → K) : Prop :=
  ∀ i ∈ S, ∀ j ∉ S, key j < key i

/-- The observed norms certify membership exactly when all consistent panels have this cutoff. -/
def NormQueriesCertify (q L d : Fin N → ℝ) (S queried : Finset (Fin N)) : Prop :=
  ∀ e : Fin N → ℝ, (∀ i, L i ≤ e i) → (∀ i ∈ queried, e i = d i) →
    StrictCutoff S (normKey q e)

noncomputable def requiredNormQueries (q L d : Fin N → ℝ)
    (S : Finset (Fin N)) (cut : Fin N) : Finset (Fin N) := by
  classical
  exact Finset.univ.filter fun i ↦ i ∈ S ∨ normKey q d cut < normKey q L i

private theorem normKey_id_eq {q d e : Fin N → ℝ} {i j : Fin N}
    (h : normKey q d i = normKey q e j) : i = j := by
  exact OrderDual.toDual.injective (congrArg (Prod.snd ∘ ofLex) h)

private theorem normKey_mono_d {q d e : Fin N → ℝ} {i : Fin N}
    (hq : 0 < q i) (hd : 0 < d i) (h : d i ≤ e i) : normKey q e i ≤ normKey q d i := by
  unfold normKey
  rw [Prod.Lex.toLex_le_toLex]
  exact (lt_or_eq_of_le (div_le_div_of_nonneg_left hq.le hd h)).imp id
    (fun he ↦ ⟨he, le_rfl⟩)

private theorem normKey_of_lower_score {q d e : Fin N → ℝ} {i j : Fin N}
    (h : q i / d i < q j / e j) : normKey q d i < normKey q e j :=
  Prod.Lex.toLex_lt_toLex.mpr (Or.inl h)

private theorem normKey_update_same (q d : Fin N → ℝ) (i : Fin N) (x : ℝ) :
    normKey q (Function.update d i x) i = toLex (q i / x, OrderDual.toDual i) := by
  simp [normKey]

private theorem normKey_update_ne (q d : Fin N → ℝ) {i j : Fin N} (h : i ≠ j) (x : ℝ) :
    normKey q (Function.update d j x) i = normKey q d i := by
  simp [normKey, Function.update_of_ne h]

/-- Each winner and each outsider that can beat the true cutoff is indispensable.
Querying precisely those rows is sufficient. -/
theorem normQueriesCertify_iff_required_subset
    (q L d : Fin N → ℝ) (S queried : Finset (Fin N)) (cut : Fin N)
    (hq : ∀ i, 0 < q i) (hL : ∀ i, 0 < L i) (hd : ∀ i, L i ≤ d i)
    (hS : StrictCutoff S (normKey q d)) (hout : ∃ j, j ∉ S)
    (hcut : cut ∈ S) (hmin : ∀ i ∈ S, normKey q d cut ≤ normKey q d i) :
    NormQueriesCertify q L d S queried ↔ requiredNormQueries q L d S cut ⊆ queried := by
  classical
  have hreq (i : Fin N) : i ∈ requiredNormQueries q L d S cut ↔
      i ∈ S ∨ normKey q d cut < normKey q L i := by simp [requiredNormQueries]
  constructor
  · intro hc i hi
    by_contra hread
    have updateConsistent (x : ℝ) (hx : L i ≤ x) :
        StrictCutoff S (normKey q (Function.update d i x)) := by
      apply hc
      · intro j
        by_cases hji : j = i
        · subst j
          simpa using hx
        · simpa [Function.update_of_ne hji] using hd j
      · intro j hj
        have hji : j ≠ i := by
          intro e
          subst j
          exact hread hj
        exact Function.update_of_ne hji x d
    by_cases hiS : i ∈ S
    · obtain ⟨j, hj⟩ := hout
      have hji : j ≠ i := fun e ↦ hj (e.symm ▸ hiS)
      have hjs : 0 < q j / d j := div_pos (hq j) ((hL j).trans_le (hd j))
      let x := max (L i) (q i / (q j / d j)) + 1
      have hxL : L i ≤ x := by
        dsimp [x]
        linarith [le_max_left (L i) (q i / (q j / d j))]
      have hx : q i / (q j / d j) < x := by
        dsimp [x]
        linarith [le_max_right (L i) (q i / (q j / d j))]
      have hxpos := (hL i).trans_le hxL
      have hlt : q i / x < q j / d j := by
        rw [div_lt_iff₀ hxpos]
        rw [div_lt_iff₀ hjs] at hx
        simpa only [mul_comm] using hx
      have hlt' : normKey q (Function.update d i x) i < normKey q (Function.update d i x) j := by
        rw [normKey_update_same, normKey_update_ne q d hji]
        exact Prod.Lex.toLex_lt_toLex.mpr (Or.inl hlt)
      exact (not_lt_of_gt hlt') (updateConsistent x hxL i hiS j hj)
    · have hiOpt := ((hreq i).mp hi).resolve_left hiS
      have hci : cut ≠ i := fun e ↦ hiS (e ▸ hcut)
      have hlt' : normKey q (Function.update d i (L i)) cut <
          normKey q (Function.update d i (L i)) i := by
        rw [normKey_update_ne q d hci, normKey_update_same]
        exact hiOpt
      exact (not_lt_of_gt hlt') (updateConsistent (L i) le_rfl cut hcut i hiS)
  · intro hsub e he hobs i hi j hj
    have hiq : i ∈ queried := hsub ((hreq i).mpr (Or.inl hi))
    have hki : normKey q e i = normKey q d i := by simp [normKey, hobs i hiq]
    rw [hki]
    by_cases hjq : j ∈ queried
    · simpa [normKey, hobs j hjq] using hS i hi j hj
    have hopt : normKey q L j ≤ normKey q d cut := le_of_not_gt fun h ↦
      hjq (hsub ((hreq j).mpr (Or.inr h)))
    have hoptStrict : normKey q L j < normKey q d cut :=
      lt_of_le_of_ne hopt (fun h ↦ hj ((normKey_id_eq h).symm ▸ hcut))
    exact ((normKey_mono_d (hq j) (hL j) (he j)).trans_lt hoptStrict).trans_le (hmin i hi)

/-- The indispensable queries are the descending optimistic-key prefix that reaches the cutoff. -/
theorem requiredNormQueries_eq_optimistic_prefix
    (q L d : Fin N → ℝ) (S : Finset (Fin N)) (cut : Fin N)
    (hq : ∀ i, 0 < q i) (hL : ∀ i, 0 < L i) (hd : ∀ i, L i ≤ d i)
    (hcut : cut ∈ S) (hmin : ∀ i ∈ S, normKey q d cut ≤ normKey q d i) :
    ∀ i, i ∈ requiredNormQueries q L d S cut ↔ normKey q d cut ≤ normKey q L i := by
  classical
  intro i
  simp only [requiredNormQueries, Finset.mem_filter, Finset.mem_univ, true_and]
  constructor
  · rintro (hiS | hi)
    · exact (hmin i hiS).trans (normKey_mono_d (hq i) (hL i) (hd i))
    · exact hi.le
  · intro hi
    rcases lt_or_eq_of_le hi with hlt | heq
    · exact Or.inr hlt
    · exact Or.inl (normKey_id_eq heq ▸ hcut)

/-- No earlier descending prefix can certify, and this prefix achieves the optimal query count. -/
theorem minimumNormQueries
    (q L d : Fin N → ℝ) (S : Finset (Fin N)) (cut : Fin N)
    (hq : ∀ i, 0 < q i) (hL : ∀ i, 0 < L i) (hd : ∀ i, L i ≤ d i)
    (hS : StrictCutoff S (normKey q d)) (hout : ∃ j, j ∉ S)
    (hcut : cut ∈ S) (hmin : ∀ i ∈ S, normKey q d cut ≤ normKey q d i) :
    let R := requiredNormQueries q L d S cut
    NormQueriesCertify q L d S R ∧
      (∀ queried, NormQueriesCertify q L d S queried → R.card ≤ queried.card) ∧
      (∀ i ∈ R, ∀ j ∉ R, normKey q L j < normKey q L i) := by
  have hcert := normQueriesCertify_iff_required_subset q L d S
  have hprefix := requiredNormQueries_eq_optimistic_prefix q L d S cut hq hL hd hcut hmin
  refine ⟨(hcert _ cut hq hL hd hS hout hcut hmin).mpr Finset.Subset.rfl, ?_, ?_⟩
  · intro queried hq'
    exact Finset.card_le_card ((hcert queried cut hq hL hd hS hout hcut hmin).mp hq')
  · intro i hi j hj
    exact (lt_of_not_ge (mt (hprefix j).mpr hj)).trans_le ((hprefix i).mp hi)

/-- Negating the positive score magnitudes and reversing ID priority gives
the complementary discard order in the negative stratum. -/
noncomputable def discardedMagnitudeKey (q d : Fin N → ℝ) (i : Fin N) : ℝ ×ₗ Fin N :=
  toLex (-(q i / d i), i)

theorem negativeStratum_discard_order (q d : Fin N → ℝ) (i j : Fin N) :
    normKey q d i < normKey q d j ↔ discardedMagnitudeKey q d j < discardedMagnitudeKey q d i := by
  rw [normKey, normKey, discardedMagnitudeKey, discardedMagnitudeKey,
    Prod.Lex.toLex_lt_toLex, Prod.Lex.toLex_lt_toLex]
  change q i / d i < q j / d j ∨ (q i / d i = q j / d j ∧ j < i) ↔
    -(q j / d j) < -(q i / d i) ∨ (-(q j / d j) = -(q i / d i) ∧ j < i)
  rw [neg_lt_neg_iff, neg_inj, eq_comm (a := q j / d j)]

end GradientSelection
