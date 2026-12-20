module

public import WalshSigns.Scan.Rough.Walk
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Extract the two endpoint conclusions from the potential. One live grid point
would exceed the entire potential budget, and the two exponential terms of a row
control opposite tails of its signed sum. -/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Rough

open CappedEnergy (IsSign)

variable {R ι : Type} [Fintype R] [Fintype ι]
  {L q t : ℕ} {θ : ℝ} {c : R → ι → ℝ} {s : State R ι}

theorem Invariant.gap_le (hs : Invariant q θ c t s) (i : ι) :
    s.w * (1 - s.y i ^ 2) ≤ potential θ s := by
  have hw := (Real.exp_pos _).le.trans hs.weight
  refine (mul_le_mul_of_nonneg_left ?_ hw).trans (le_add_of_nonneg_left ?_)
  · exact Finset.single_le_sum (f := fun j => 1 - s.y j ^ 2)
      (fun j _ => sub_nonneg.mpr (hs.grid j).sq_le) (Finset.mem_univ i)
  · exact Finset.sum_nonneg fun _ _ =>
      add_nonneg (Real.exp_pos _).le (Real.exp_pos _).le

theorem Invariant.row_le (hs : Invariant q θ c t s) (r : R) :
    term θ (s.x r) (s.V r) + term (-θ) (s.x r) (s.V r) ≤ potential θ s := by
  have hw := (Real.exp_pos _).le.trans hs.weight
  refine le_trans ?_ (le_add_of_nonneg_right ?_)
  · exact Finset.single_le_sum
      (f := fun j => term θ (s.x j) (s.V j) + term (-θ) (s.x j) (s.V j))
      (fun _ _ => add_nonneg (Real.exp_pos _).le (Real.exp_pos _).le) (Finset.mem_univ r)
  · exact mul_nonneg hw (Finset.sum_nonneg fun j _ => sub_nonneg.mpr (hs.grid j).sq_le)

private theorem gap_large (hq : 0 < q) (hq' : (q : ℝ) < Real.exp (11 * L)) :
    Real.exp L < Real.exp (((12 * L * q ^ 2 : ℕ) : ℝ) * (1 / (q : ℝ)) ^ 2) * (1 / q) := by
  have h : ((12 * L * q ^ 2 : ℕ) : ℝ) * (1 / (q : ℝ)) ^ 2 = L + 11 * (L : ℝ) := by
    push_cast
    field_simp
    ring
  rw [h, Real.exp_add, ← mul_div_assoc, mul_one, lt_div_iff₀ (by positivity : (0 : ℝ) < q)]
  exact mul_lt_mul_of_pos_left hq' (Real.exp_pos _)

theorem Invariant.frozen (hs : Invariant q θ c (12 * L * q ^ 2) s)
    (hq : 0 < q) (hq' : (q : ℝ) < Real.exp (11 * L))
    (hsize : 2 * (Fintype.card R : ℝ) + Fintype.card ι ≤ Real.exp L) :
    ∀ i, IsSign (s.y i) := by
  intro i
  apply Grid.sign_of_frozen
  intro hl
  have hw := (Real.exp_pos _).le.trans hs.weight
  have low := mul_le_mul hs.weight ((hs.grid i).gap hq hl) (by positivity) hw
  exact (gap_large hq hq').not_ge (low.trans ((hs.gap_le i).trans (hs.bound.trans hsize)))

private theorem upper_of_term {x V a : ℝ} (ha : 0 < a)
    (hV : V ≤ 144 * a * (1 / (10 ^ 4 * a ^ 4)))
    (hx : term (4 * a ^ 2) x V ≤ Real.exp a) :
    x ≤ 1 / (2 * a) := by
  have he := Real.exp_le_exp.mp hx
  have hm := mul_le_mul_of_nonneg_left hV (sq_nonneg (4 * a ^ 2))
  have h₁ : (4 * a ^ 2) ^ 2 * (144 * a * (1 / (10 ^ 4 * a ^ 4))) = 2304 / 10000 * a := by
    field_simp
    ring
  have h₂ : 4 * a ^ 2 * (1 / (2 * a)) = 2 * a := by
    field_simp
    ring
  apply le_of_mul_le_mul_left _ (by positivity : 0 < 4 * a ^ 2)
  linarith only [he, hm, h₁, h₂, ha]

theorem Invariant.discrepancy (hs : Invariant q (temperature L) c t s)
    (hL : 0 < L) (hsize : 2 * (Fintype.card R : ℝ) + Fintype.card ι ≤ Real.exp L)
    (r : R) (hV : s.V r ≤ 144 * L * (1 / (10 ^ 4 * (L : ℝ) ^ 4))) :
    |∑ i, c r i * s.y i| ≤ 1 / (2 * (L : ℝ)) := by
  have h := (hs.row_le r).trans (hs.bound.trans hsize)
  have hpos : 0 < (L : ℝ) := by positivity
  rw [← hs.exactSum]
  apply abs_le.mpr
  constructor
  · apply neg_le.mp
    apply upper_of_term hpos hV
    have hx : term (-(temperature L)) (s.x r) (s.V r) ≤ Real.exp L :=
      (le_add_of_nonneg_left (Real.exp_pos _).le).trans h
    simpa only [temperature, term, neg_mul, mul_neg, neg_sq] using hx
  · exact upper_of_term hpos hV ((le_add_of_nonneg_right (Real.exp_pos _).le).trans h)

end WalshSigns.Scan.Rough
