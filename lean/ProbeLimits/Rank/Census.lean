module

public import ProbeLimits.Rank.Marks
public import Mathlib.Algebra.Polynomial.Coeff

/-! The bivariate product counts the actual subsets missed by a probe set. The only
numerical inputs from the archived lower census are its five class sizes and its
lower bound over feasible thirteen-probe histograms. -/

@[expose] public section

namespace ProbeLimits.Rank

open Finset Polynomial

abbrev Bivariate := Polynomial (Polynomial ℕ)

/-- The monomial `x^t y^s`, with the outer degree counting marks. -/
noncomputable def term (t s : ℕ) : Bivariate := monomial t (monomial s 1)

noncomputable def histogramPolynomial (n : Fin 8 → ℕ) : Bivariate :=
  ∏ j, (1 + term 1 j.val) ^ (8 - n j)

noncomputable def coefficient (p : Bivariate) (c : MarkClass) : ℕ :=
  (p.coeff c.size).coeff c.score

private theorem term_product (marks : Finset Row) :
    ∏ i ∈ marks, term 1 (bin i).val = term marks.card (binSum marks) := by
  induction marks using Finset.induction_on with
  | empty => simp [term, binSum]
  | @insert i marks hi ih =>
    rw [prod_insert hi, ih, card_insert_of_notMem hi]
    simp only [term, binSum, sum_insert hi, monomial_mul_monomial, mul_one]
    rw [Nat.add_comm 1]

private theorem histogram_product (probes : Finset Row) :
    histogramPolynomial (histogram probes) = ∏ i ∈ probesᶜ, (1 + term 1 (bin i).val) := by
  unfold histogramPolynomial
  rw [← prod_fiberwise' probesᶜ bin (fun j ↦ 1 + term 1 j.val)]
  apply prod_congr rfl
  intro j _
  rw [prod_const]
  exact congrArg ((1 + term 1 j.val) ^ ·) (histogram_compl probes j).symm

/-- Expanding the product chooses any subset of the unprobed IDs. Extracting the
two degrees retains exactly the chosen table line. -/
theorem coefficient_eq_missed (probes : Finset Row) (c : MarkClass) :
    coefficient (histogramPolynomial (histogram probes)) c =
      (probesᶜ.powerset.filter (fun marks ↦ Eligible marks c)).card := by
  rw [histogram_product, prod_one_add (f := fun i ↦ term 1 (bin i).val) probesᶜ]
  simp_rw [term_product]
  unfold coefficient
  simp only [finsetSum_coeff]
  rw [card_eq_sum_ones, sum_filter]
  apply sum_congr rfl
  intro marks _
  by_cases ht : marks.card = c.size <;> by_cases hs : binSum marks = c.score <;>
    simp [term, ht, hs, Eligible]

theorem miss_mass_eq (probes : Finset Row) :
    mass probesᶜ = ∑ l, (markClass l).weight *
      coefficient (histogramPolynomial (histogram probes)) (markClass l) := by
  unfold mass markWeight
  rw [sum_comm]
  apply sum_congr rfl
  intro l _
  rw [coefficient_eq_missed, sum_ite, sum_const_zero, add_zero, sum_const, Nat.nsmul_eq_mul,
    Nat.mul_comm]

/-- The two facts discharged by `lowerCensus` using kernel-checked bin enumeration. -/
structure LowerCensus : Prop where
  class_counts : ∀ l, coefficient (histogramPolynomial (fun _ ↦ 0)) (markClass l) =
    (markClass l).count
  minimum : ∀ n : Fin 8 → ℕ, (∀ j, n j ≤ 8) → ∑ j, n j = 13 →
    231449819300 ≤ ∑ l, (markClass l).weight * coefficient (histogramPolynomial n) (markClass l)

theorem total_mass (census : LowerCensus) : mass univ = 4611371862904 := by
  have h := miss_mass_eq (∅ : Finset Row)
  have he : histogram ∅ = fun _ ↦ 0 := by funext j; simp [histogram]
  simpa only [compl_empty, he, census.class_counts,
    markClass_arithmetic.2] using h

theorem missed_mass (census : LowerCensus) {probes : Finset Row} (h : probes.card = 13) :
    231449819300 ≤ mass probesᶜ := by
  rw [miss_mass_eq]
  exact census.minimum (histogram probes) (histogram_le probes) ((histogram_sum probes).trans h)

end ProbeLimits.Rank
