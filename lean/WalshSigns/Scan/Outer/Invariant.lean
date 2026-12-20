module

public import WalshSigns.Scan.Outer.Potential
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! # Induction through the last step

The factor in the grid penalty is updated once per step. Its value at the
last step certifies that no coordinate is live. Every final constraint
weight is bounded by the same potential.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Outer

open CappedEnergy

variable {m d t : ℕ} {p : Params} {A : Table d} {u : Bank m d}
  {st : State m d} {out : Direction m d} {choose : Oracle m d}

structure Invariant (p : Params) (A : Table d) (u : Bank m d) (t : ℕ) (st : State m d) :
    Prop where
  grid : ∀ j, Grid.On p.K (st.y j)
  weights : ∀ r, 0 < st.W r
  bound : ∀ r, estimate p A u st.y r ≤ count m d * st.W r
  factor : st.factor = p.scale ^ t

theorem count_pos (hm : 0 < m) (hd : 0 < d) : 0 < count m d := by
  unfold count
  positivity

theorem count_eq (m d : ℕ) : (Fintype.card (Row m d) : ℝ) = count m d := by
  simp only [Row, Label, count, Fintype.card_prod, Fintype.card_bool, Fintype.card_fin,
    Nat.cast_mul, Nat.cast_ofNat]
  ring

theorem start_invariant (hm : 0 < m) (hd : 0 < d) :
    Invariant p A u 0 (start m d) := by
  have hc := count_pos hm hd
  refine ⟨fun _ => Grid.on_zero _, fun _ => one_div_pos.mpr hc, ?_, (pow_zero _).symm⟩
  intro r
  simp only [estimate, start, mul_zero, add_zero, Finset.prod_const_one]
  rw [mul_one_div, div_self hc.ne']

theorem start_potential (hm : 0 < m) (hd : 0 < d) :
    (start m d).potential = 11 / 10 := by
  have hc := count_pos hm hd
  simp only [State.potential, State.penalty, gaps, start, zero_pow (by decide : 2 ≠ 0),
    sub_zero, Finset.sum_const, Finset.card_univ, nsmul_eq_mul, count_eq, Fintype.card_fin]
  field_simp
  ring

theorem Invariant.factor_pos (hp : p.Valid m d) (hi : Invariant p A u t st) :
    0 < st.factor := hi.factor.symm ▸ pow_pos hp.scale_pos _

/-- Either orientation preserves the pointwise estimator invariant. -/
theorem Invariant.candidate (hp : p.Valid m d) (hA : ∀ i j, IsSign (A i j))
    (hi : Invariant p A u t st) (spec : Spec p A u st.y st.W out)
    {b : ℝ} (hb : IsSign b) : Invariant p A u (t + 1) (st.candidate p out b) := by
  refine ⟨shift_on hp hi.grid spec.signs hb,
    fun r => mul_pos (hi.weights r) (spec.G_pos hp hA hi.grid hb r), ?_, ?_⟩
  · intro r
    refine (spec.estimate_le hp hA hi.grid hb r).trans ?_
    exact (mul_le_mul_of_nonneg_right (hi.bound r) (spec.G_pos hp hA hi.grid hb r).le).trans_eq
      (mul_assoc _ _ _)
  · change st.factor * p.scale = p.scale ^ (t + 1)
    rw [hi.factor, pow_succ]

theorem Invariant.orient (hp : p.Valid m d) (hA : ∀ i j, IsSign (A i j))
    (hi : Invariant p A u t st) (spec : Spec p A u st.y st.W out) :
    Invariant p A u (t + 1) (st.orient p out) := by
  unfold State.orient
  dsimp only
  split
  · exact hi.candidate hp hA spec (Or.inl rfl)
  · exact hi.candidate hp hA spec (Or.inr rfl)

theorem evolve_spec (hp : p.Valid m d) (hm : 0 < m) (hd : 0 < d)
    (hA : ∀ i j, IsSign (A i j)) (hu : ∀ i, energy (u i) ≤ 1)
    (good : Good choose A p) (t : ℕ) :
    Invariant p A u t (evolve p choose u t) ∧
      (evolve p choose u t).potential ≤ (1 + p.growth) ^ t * (11 / 10) := by
  induction t with
  | zero =>
    rw [evolve, start_potential hm hd, pow_zero, one_mul]
    exact ⟨start_invariant hm hd, le_rfl⟩
  | succ t ih =>
    obtain ⟨hi, hpot⟩ := ih
    have spec := propose_spec hp hm hd hA hu hi.grid hi.weights good
    rw [evolve, step]
    refine ⟨hi.orient hp hA spec, ?_⟩
    refine (State.orient_potential hp hd hi.grid (hi.factor_pos hp) spec).trans ?_
    rw [pow_succ', mul_assoc]
    exact mul_le_mul_of_nonneg_left hpot (add_nonneg zero_le_one hp.growth_pos.le)

theorem execute_spec (hp : p.Valid m d) (hm : 0 < m) (hd : 0 < d)
    (hA : ∀ i j, IsSign (A i j)) (hu : ∀ i, energy (u i) ≤ 1) (good : Good choose A p) :
    Invariant p A u p.T (execute p choose u) ∧ (execute p choose u).potential < 3 / 2 := by
  obtain ⟨hi, hpot⟩ := evolve_spec hp hm hd hA hu good p.T
  exact ⟨⟨hi.grid, hi.weights, hi.bound, hi.factor⟩, hpot.trans_lt hp.growth_limit⟩

theorem Invariant.weight_lt (hp : p.Valid m d) (hi : Invariant p A u t st)
    (hpot : st.potential < 3 / 2) (r : Row m d) : st.W r < 3 / 2 := by
  calc
    _ ≤ ∑ i, st.W i := Finset.single_le_sum (fun i _ => (hi.weights i).le) (Finset.mem_univ r)
    _ ≤ st.potential := le_add_of_nonneg_right (st.penalty_nonneg hi.grid (hi.factor_pos hp))
    _ < _ := hpot

theorem Invariant.endpoints (hp : p.Valid m d) (hd : 0 < d) (hi : Invariant p A u p.T st)
    (hpot : st.potential < 3 / 2) (j : Fin d) : IsSign (st.y j) := by
  apply Grid.sign_of_frozen
  intro hl
  have hgap : p.h ≤ gaps st.y :=
    ((hi.grid j).gap hp.K_pos hl).trans
      (Finset.single_le_sum (f := fun k => 1 - st.y k ^ 2)
        (fun k _ => sub_nonneg.mpr (hi.grid k).sq_le) (Finset.mem_univ j))
  have hpen : 3 / 2 < st.penalty := by
    unfold State.penalty
    rw [hi.factor]
    exact (hp.gap_limit hd).trans_le (mul_le_mul_of_nonneg_left hgap
      (div_nonneg (pow_pos hp.scale_pos _).le (by positivity)))
  have h : st.penalty ≤ st.potential :=
    le_add_of_nonneg_left (Finset.sum_nonneg fun r _ => (hi.weights r).le)
  exact (not_lt.mpr h) (hpot.trans hpen)

end WalshSigns.Scan.Outer
