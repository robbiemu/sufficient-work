module

public import Mathlib.Analysis.Real.Sqrt
public import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Topology.Order.Compact
import Mathlib.Topology.Instances.Real.Lemmas
import Mathlib.Tactic.FunProp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The order-cardinality-minus-one elementary symmetric mean inequality.
The proof uses two-coordinate averaging on the nonnegative simplex. -/

@[expose] public section

open scoped BigOperators
open Finset

namespace FixedGridQuantization

variable {n : Type*} [Fintype n] [DecidableEq n]

noncomputable def eraseProducts (a : n → ℝ) : ℝ :=
  ∑ i, ∏ j ∈ Finset.univ.erase i, a j

private theorem pair_partition {i j : n} (hij : i ≠ j) :
    let s := (Finset.univ.erase i).erase j
    (Finset.univ : Finset n) = insert i (insert j s) ∧
    i ∉ s ∧ j ∉ s ∧ (Finset.univ.erase i) = insert j s ∧
    (Finset.univ.erase j) = insert i s := by
  dsimp only
  refine ⟨?_, by simp, by simp, ?_, ?_⟩ <;>
    ext k <;> by_cases hki : k = i <;> by_cases hkj : k = j <;>
    simp_all [Finset.mem_erase, Finset.mem_insert]

private theorem sum_pair {i j : n} (hij : i ≠ j) (a : n → ℝ) :
    let s := (Finset.univ.erase i).erase j
    (∑ k, a k) = a i + a j + ∑ k ∈ s, a k := by
  dsimp only
  let s := (Finset.univ.erase i).erase j
  obtain ⟨hfull, hi, hj, _, _⟩ := pair_partition hij
  change i ∉ s at hi
  change j ∉ s at hj
  have hi' : i ∉ insert j s := by simp [hij, hi]
  calc
    ∑ k, a k = ∑ k ∈ insert i (insert j s), a k :=
      congrArg (fun t : Finset n ↦ ∑ k ∈ t, a k) hfull
    _ = _ := by rw [Finset.sum_insert hi', Finset.sum_insert hj, add_assoc]

private theorem eraseProducts_pair {i j : n} (hij : i ≠ j) (a : n → ℝ) :
    let s := (Finset.univ.erase i).erase j
    eraseProducts a =
      (a i + a j) * (∏ k ∈ s, a k) +
        a i * a j * (∑ k ∈ s, ∏ l ∈ s.erase k, a l) := by
  dsimp only
  let s := (Finset.univ.erase i).erase j
  obtain ⟨_, hi, hj, hEi, hEj⟩ := pair_partition hij
  change i ∉ s at hi
  change j ∉ s at hj
  change _ = insert j s at hEi
  change _ = insert i s at hEj
  have hErase (k : n) (hk : k ∈ s) :
      Finset.univ.erase k = insert i (insert j (s.erase k)) := by
    have hki : k ≠ i := fun he ↦ hi (he ▸ hk)
    have hkj : k ≠ j := fun he ↦ hj (he ▸ hk)
    ext l
    simp only [s, Finset.mem_insert, Finset.mem_erase, Finset.mem_univ, and_true]
    by_cases hli : l = i
    · simp [hli, hki.symm]
    by_cases hlj : l = j
    · simp [hlj, hkj.symm]
    · simp [hli, hlj]
  have hterm (k : n) (hk : k ∈ s) :
      (∏ l ∈ Finset.univ.erase k, a l) = a i * a j * (∏ l ∈ s.erase k, a l) := by
    rw [hErase k hk, Finset.prod_insert, Finset.prod_insert, mul_assoc]
    · exact fun hm ↦ hj ((Finset.mem_erase.mp hm).2)
    · simp only [Finset.mem_insert, not_or]
      exact ⟨hij, fun hm ↦ hi ((Finset.mem_erase.mp hm).2)⟩
  have hpi : (∏ l ∈ Finset.univ.erase i, a l) = a j * ∏ l ∈ s, a l := by
    rw [hEi, Finset.prod_insert hj]
  have hpj : (∏ l ∈ Finset.univ.erase j, a l) = a i * ∏ l ∈ s, a l := by
    rw [hEj, Finset.prod_insert hi]
  calc
    eraseProducts a =
        (∏ l ∈ Finset.univ.erase i, a l) + (∏ l ∈ Finset.univ.erase j, a l) +
          ∑ k ∈ s, ∏ l ∈ Finset.univ.erase k, a l := sum_pair hij _
    _ = _ := by
      rw [hpi, hpj, Finset.sum_congr rfl hterm, ← Finset.mul_sum]
      ring

private noncomputable def averagePair (a : n → ℝ) (i j : n) : n → ℝ :=
  Function.update (Function.update a i ((a i + a j) / 2)) j ((a i + a j) / 2)

omit [Fintype n] in
private theorem averagePair_at_i (a : n → ℝ) {i j : n} (hij : i ≠ j) :
    averagePair a i j i = (a i + a j) / 2 := by simp [averagePair, Function.update_of_ne hij]

omit [Fintype n] in
private theorem averagePair_at_j (a : n → ℝ) (i j : n) :
    averagePair a i j j = (a i + a j) / 2 := by simp [averagePair]

omit [Fintype n] in
private theorem averagePair_off (a : n → ℝ) {i j k : n} (hi : k ≠ i) (hj : k ≠ j) :
    averagePair a i j k = a k := by simp [averagePair, Function.update_of_ne hi, Function.update_of_ne hj]

private theorem averagePair_properties {i j : n} (hij : i ≠ j) (a : n → ℝ)
    (ha : ∀ k, 0 ≤ a k) (hne : a i ≠ a j) :
    let b := averagePair a i j
    (∀ k, 0 ≤ b k) ∧ (∑ k, b k) = (∑ k, a k) ∧
      eraseProducts a ≤ eraseProducts b ∧ (∑ k, b k ^ 2) < (∑ k, a k ^ 2) := by
  dsimp only
  let s := (Finset.univ.erase i).erase j
  let b := averagePair a i j
  have hb_i : b i = (a i + a j) / 2 := averagePair_at_i a hij
  have hb_j : b j = (a i + a j) / 2 := averagePair_at_j a i j
  have hb_off (k : n) (hk : k ∈ s) : b k = a k := by
    have h' := Finset.mem_erase.mp hk
    exact averagePair_off a (Finset.mem_erase.mp h'.2).1 h'.1
  have hsum (f : ℝ → ℝ) : ∑ k ∈ s, f (b k) = ∑ k ∈ s, f (a k) :=
    Finset.sum_congr rfl fun k hk ↦ congrArg f (hb_off k hk)
  have hprod (t : Finset n) (ht : t ⊆ s) : ∏ k ∈ t, b k = ∏ k ∈ t, a k :=
    Finset.prod_congr rfl fun k hk ↦ hb_off k (ht hk)
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro k
    change 0 ≤ b k
    by_cases hi : k = i
    · subst k
      rw [hb_i]
      exact div_nonneg (add_nonneg (ha i) (ha j)) (by positivity)
    by_cases hj : k = j
    · subst k
      rw [hb_j]
      exact div_nonneg (add_nonneg (ha i) (ha j)) (by positivity)
    · have he : b k = a k := averagePair_off a hi hj
      rw [he]
      exact ha k
  · change (∑ k, b k) = ∑ k, a k
    rw [sum_pair hij b, sum_pair hij a, hb_i, hb_j]
    have sum_eq : (∑ k ∈ s, b k) = ∑ k ∈ s, a k := hsum id
    change _ + _ + (∑ k ∈ s, b k) = _ + _ + ∑ k ∈ s, a k
    rw [sum_eq]
    ring
  · rw [eraseProducts_pair hij a, eraseProducts_pair hij b]
    change (a i + a j) * (∏ k ∈ s, a k) + a i * a j * _ ≤
      (b i + b j) * (∏ k ∈ s, b k) + b i * b j * _
    rw [hprod s Finset.Subset.rfl, hb_i, hb_j]
    have hh : (∑ k ∈ s, ∏ l ∈ s.erase k, b l) = ∑ k ∈ s, ∏ l ∈ s.erase k, a l :=
      Finset.sum_congr rfl fun k _ ↦ hprod (s.erase k) (Finset.erase_subset _ _)
    rw [hh]
    have hsum_nonneg : 0 ≤ ∑ k ∈ s, ∏ l ∈ s.erase k, a l :=
      Finset.sum_nonneg fun _ _ ↦ Finset.prod_nonneg fun l _ ↦ ha l
    have hpair : a i * a j ≤ ((a i + a j) / 2) ^ 2 := by nlinarith [sq_nonneg (a i - a j)]
    have hcomp := mul_le_mul_of_nonneg_right hpair hsum_nonneg
    rw [show (a i + a j) / 2 + (a i + a j) / 2 = a i + a j by ring]
    exact add_le_add le_rfl (by simpa only [pow_two] using hcomp)
  · rw [sum_pair hij (fun k ↦ b k ^ 2), sum_pair hij (fun k ↦ a k ^ 2), hb_i, hb_j]
    rw [hsum (fun t ↦ t ^ 2)]
    have hpos := sq_pos_of_ne_zero (sub_ne_zero.mpr hne)
    nlinarith [hpos]

private theorem continuous_eraseProducts : Continuous (eraseProducts (n := n)) := by
  unfold eraseProducts
  fun_prop

omit [DecidableEq n] in
private theorem continuous_sqSum : Continuous (fun a : n → ℝ ↦ ∑ k, a k ^ 2) := by
  fun_prop

/-- Maclaurin's inequality for the mean of products omitting a single coordinate. -/
theorem eraseProducts_mean_le [Nonempty n] (a : n → ℝ) (ha : ∀ k, 0 ≤ a k) :
    eraseProducts a / Fintype.card n ≤ ((∑ k, a k) / Fintype.card n) ^ (Fintype.card n - 1) := by
  classical
  let S : ℝ := ∑ k, a k
  let simplex : Set (n → ℝ) := {x | (∀ k, 0 ≤ x k) ∧ (∑ k, x k) = S}
  have ha_mem : a ∈ simplex := ⟨ha, rfl⟩
  have hsum_cont : Continuous (fun x : n → ℝ ↦ ∑ k, x k) := by fun_prop
  have hsimplex_closed : IsClosed simplex := by
    have hnn : IsClosed {x : n → ℝ | ∀ k, 0 ≤ x k} := by
      have hset : {x : n → ℝ | ∀ k, 0 ≤ x k} =
          ⋂ k : n, (fun x : n → ℝ ↦ x k) ⁻¹' Set.Ici (0 : ℝ) := by ext x; simp
      rw [hset]
      apply isClosed_iInter
      intro k
      have hc : Continuous (fun x : n → ℝ ↦ x k) := continuous_apply k
      exact isClosed_Ici.preimage hc
    exact hnn.inter (isClosed_eq hsum_cont continuous_const)
  have hsimplex_compact : IsCompact simplex := by
    have hbox : IsCompact (Set.pi (Set.univ : Set n) (fun _ ↦ Set.Icc (0 : ℝ) S)) :=
      isCompact_univ_pi (fun _ ↦ isCompact_Icc)
    apply hbox.of_isClosed_subset hsimplex_closed
    intro x hx k _
    refine ⟨hx.1 k, ?_⟩
    rw [← hx.2]
    exact Finset.single_le_sum (fun l _ ↦ hx.1 l) (Finset.mem_univ k)
  obtain ⟨z, hz, hmax⟩ := hsimplex_compact.exists_isMaxOn ⟨a, ha_mem⟩
    continuous_eraseProducts.continuousOn
  let maximizers := simplex ∩ {x | eraseProducts x = eraseProducts z}
  have hmax_closed : IsClosed maximizers :=
    hsimplex_closed.inter (isClosed_eq continuous_eraseProducts continuous_const)
  have hmax_compact : IsCompact maximizers :=
    hsimplex_compact.of_isClosed_subset hmax_closed Set.inter_subset_left
  obtain ⟨x, hx, hmin⟩ := hmax_compact.exists_isMinOn ⟨z, hz, rfl⟩
    continuous_sqSum.continuousOn
  have hconstant (i j : n) : x i = x j := by
    by_contra hne
    have hij : i ≠ j := fun h ↦ hne (congrArg x h)
    obtain ⟨hb0, hbsum, hobj, hsq⟩ := averagePair_properties hij x hx.1.1 hne
    have hbs : averagePair x i j ∈ simplex := ⟨hb0, hbsum.trans hx.1.2⟩
    have hbmax : averagePair x i j ∈ maximizers := by
      refine ⟨hbs, le_antisymm (hmax hbs) (hx.2 ▸ hobj)⟩
    exact (not_lt_of_ge (hmin hbmax)) hsq
  let c := x (Classical.choice inferInstance)
  have hc (i : n) : x i = c := hconstant i _
  have hk : (Fintype.card n : ℝ) ≠ 0 := by exact_mod_cast Fintype.card_ne_zero
  have hmean : S / Fintype.card n = c := by
    rw [← hx.1.2]
    simp only [hc, Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
    exact mul_div_cancel_left₀ c hk
  have hobj : eraseProducts x = (Fintype.card n : ℝ) * c ^ (Fintype.card n - 1) := by
    unfold eraseProducts
    simp only [hc, Finset.prod_const, Finset.card_erase_of_mem (Finset.mem_univ _),
      Finset.card_univ, Finset.sum_const, nsmul_eq_mul]
  change eraseProducts a / Fintype.card n ≤ (S / Fintype.card n) ^ _
  rw [hmean]
  have hax := (hmax ha_mem).trans_eq hx.2.symm
  rw [hobj] at hax
  apply (div_le_iff₀ (by exact_mod_cast Fintype.card_pos)).2
  simpa only [mul_comm] using hax

end FixedGridQuantization
