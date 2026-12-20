module

public import WalshSigns.Scan.Outer.Walk
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! # Averaging the two orientations

A live coordinate loses one squared tick in expectation. A frozen coordinate
has zero gap. Across constraints, the signed linear terms cancel and the
common direction makes the remaining weighted quadratic term nonpositive.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Outer

open CappedEnergy

variable {m d : ℕ} {p : Params} {A : Table d} {u : Bank m d}
  {st : State m d} {out : Direction m d}

theorem gaps_pair (p : Params) (y s : Fin d → ℝ) (hs : ∀ j, IsSign (s j)) :
    gaps (shift p y s 1) + gaps (shift p y s (-1)) ≤ 2 * (1 - p.h ^ 2) * gaps y := by
  unfold gaps
  rw [← Finset.sum_add_distrib, Finset.mul_sum]
  apply Finset.sum_le_sum
  intro j _
  simpa only [shift, one_mul, neg_one_mul, Params.h] using Grid.gap_pair p.K (y j) (hs j)

theorem State.penalty_nonneg (hy : ∀ j, Grid.On p.K (st.y j)) (hf : 0 < st.factor) :
    0 ≤ st.penalty :=
  mul_nonneg (by positivity : 0 ≤ st.factor / (10 * d))
    (Finset.sum_nonneg fun j _ => sub_nonneg.mpr (hy j).sq_le)

theorem State.penalty_pair (hp : p.Valid m d) (hd : 0 < d) (hf : 0 < st.factor)
    (hs : ∀ j, IsSign (out.signs j)) :
    (st.candidate p out 1).penalty + (st.candidate p out (-1)).penalty ≤ 2 * st.penalty := by
  simp only [penalty, candidate]
  rw [← mul_add]
  have hf' : 0 ≤ st.factor * p.scale / (10 * d) :=
    div_nonneg (mul_pos hf hp.scale_pos).le (by positivity)
  refine (mul_le_mul_of_nonneg_left (gaps_pair p st.y out.signs hs) hf').trans_eq ?_
  have hs' := sub_pos.mpr hp.h_sq
  unfold Params.scale
  field_simp

theorem State.weight_pair (spec : Spec p A u st.y st.W out) :
    (∑ r, (st.candidate p out 1).W r) + (∑ r, (st.candidate p out (-1)).W r) ≤
      2 * (1 + p.growth) * ∑ r, st.W r := by
  calc
    _ = 2 * (1 + p.growth) * (∑ r, st.W r) +
        p.h ^ 2 * (∑ r, st.W r * (out.z r ^ 2 - out.v r)) := by
      rw [← Finset.sum_add_distrib, Finset.mul_sum, Finset.mul_sum,
        ← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun r _ => ?_
      simp only [candidate, G]
      ring
    _ ≤ _ := add_le_of_nonpos_right (mul_nonpos_of_nonneg_of_nonpos (sq_nonneg _) spec.weighted)

theorem State.orient_potential (hp : p.Valid m d) (hd : 0 < d)
    (hy : ∀ j, Grid.On p.K (st.y j)) (hf : 0 < st.factor) (spec : Spec p A u st.y st.W out) :
    (st.orient p out).potential ≤ (1 + p.growth) * st.potential := by
  have htot : (st.candidate p out 1).potential + (st.candidate p out (-1)).potential ≤
      2 * (1 + p.growth) * st.potential := by
    unfold potential
    linarith only [st.weight_pair spec, st.penalty_pair hp hd hf spec.signs,
      mul_nonneg hp.growth_pos.le (st.penalty_nonneg hy hf)]
  unfold orient
  dsimp only
  split <;> linarith

end WalshSigns.Scan.Outer
