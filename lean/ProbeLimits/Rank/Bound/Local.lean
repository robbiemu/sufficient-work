module

public import ProbeLimits.Rank.Bound.Recurrences
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The graph-only bound. One child merely omits the pivot. For the other, each
deleted edge touches a neighbor, so the edge loss is bounded by the squared degree. -/

@[expose] public section

namespace ProbeLimits.Rank.Bound

open Finset

variable {light : ℕ → ℕ} {avoid : ℕ → ℕ → ℕ} {hit F : Three}

private theorem endpoints {x y L J p U : ℚ} (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hp : p * (x + y) ≤ y) (hJ : J ≤ U) (hm : (1 - p)*L + p*J ≤ U) :
    L*x + J*y ≤ U * (x+y) := by
  rcases le_total L J with h|h
  · rw [mul_add]
    exact add_le_add (mul_le_mul_of_nonneg_right (h.trans hJ) hx)
      (mul_le_mul_of_nonneg_right hJ hy)
  · have ht := mul_le_mul_of_nonneg_left hp (sub_nonneg.mpr h)
    have hu := mul_le_mul_of_nonneg_right hm (add_nonneg hx hy)
    linarith only [ht,hu]

def LocalAt (F : Three) (m : ℕ) : Prop :=
  ∀ {s D k l : ℕ} {e : Edges} {a b : Pool},
    s ≤ 7 → D ≤ 63 → s ≤ k → s ≤ l → Inside a → Inside b → Disjoint a b →
    On e (a ∪ b) → Cap e D → m ≤ e.card → mass e a b k l ≤ rate (F s m D) * volume a b k l

theorem erase_pivot {v : Row} {a b : Pool} (hv : v ∈ a) (hd : Disjoint a b) :
    (a ∪ b).erase v = a.erase v ∪ b := by
  rw [erase_union_distrib, erase_eq_of_notMem (disjoint_left.mp hd hv)]

private theorem choose_left (prob : Odds light avoid hit) (tbl : LocalCheck light avoid F)
    {m s D k l : ℕ} {e : Edges} {a b : Pool} {v : Row} (ind : ∀ t < m, LocalAt F t)
    (bound : m ≤ 505) (pos : 1 ≤ s) (small : s ≤ 7) (dc : D ≤ 63) (hk : s ≤ k+1)
    (hl : s ≤ l) (ha : Inside a) (hb : Inside b) (hd : Disjoint a b)
    (onG : On e (a ∪ b)) (cap : Cap e D) (hm : e.card = m) (hv : v ∈ a)
    (pivot : Cap e (deg e v)) (pd : 0 < deg e v) (dd : deg e v ≤ m)
    (dens : 2*m ≤ 64*deg e v) :
    mass e a b (k+1) l ≤ rate (F s m D) * volume a b (k+1) l := by
  let d := deg e v
  let N := adjacent e v
  let u := a.erase v
  have sub : u ⊆ a := erase_subset ..
  have ns : N ⊆ u ∪ b := (erase_pivot hv hd) ▸ onG.adj_subset v
  have nc : N.card = d := onG.adj_card v
  have bd : d ≤ 63 := (cap v).trans dc
  let L := rate (F s (m-d) d)
  let J := rate (avoid s d) * rate (F (s-1) (m-d^2) d)
  have miss : mass e u b (k+1) l ≤ L * volume u b (k+1) l := by
    have hc := onG.delete_card v
    rw [erase_pivot hv hd,hm] at hc
    rw [← mass_restrict (s := u ∪ b) subset_union_left subset_union_right]
    exact ind (m-d) (Nat.sub_lt (by omega) pd) small bd hk hl (ha.mono sub) hb
      (hd.mono_left sub) (onG.induced _) (pivot.sub (restrict_subset ..)) hc.ge
  have take : mass e (u \ N) (b \ N) k l ≤
      rate (F (s-1) (m-d^2) d) * volume (u \ N) (b \ N) k l := by
    have hc := onG.delete_closed v pivot
    rw [erase_pivot hv hd,union_sdiff_distrib,hm] at hc
    rw [← mass_restrict (s := (u \ N) ∪ (b \ N)) subset_union_left subset_union_right]
    exact ind (m-d^2) (Nat.sub_lt (by omega) (pow_pos pd 2)) (by omega) bd
      (by omega) (by omega) (ha.mono (sdiff_subset.trans sub)) (hb.mono sdiff_subset)
      (hd.mono (sdiff_subset.trans sub) sdiff_subset) (onG.induced _)
      (pivot.sub (restrict_subset ..)) hc
  have avoid_le := prob.localAvoid ha hb hd hv ns pos small hk hl
  rw [nc] at avoid_le
  have join : wt v * mass e (u \ N) (b \ N) k l ≤ J * (wt v * volume u b k l) := by
    apply (mul_le_mul_of_nonneg_left (take.trans
      (mul_le_mul_of_nonneg_left avoid_le (rate_nonneg _))) (wt_nn v)).trans
    exact le_of_eq (by dsimp only [J,u,N]; ring)
  have low : rate (light s) * (volume u b (k+1) l + wt v * volume u b k l) ≤
      wt v * volume u b k l := by
    rw [← volume_split hv, volume, volume, ← mul_assoc, ← mul_assoc]
    exact mul_le_mul_of_nonneg_right (prob.lower ha hv pos small hk) (size_nn b l)
  have step := tbl.step s m d pos small bound pd dd bd dens
  apply (mass_split e hv b k l).trans
  apply (add_le_add miss join).trans
  apply (endpoints (vol_nn ..) (mul_nonneg (wt_nn _) (vol_nn ..)) low step.1 step.2).trans
  rw [← volume_split hv]
  exact mul_le_mul_of_nonneg_right (tbl.mono s m d D small bound (cap v) dc) (vol_nn ..)

/-- The graph calculation is independent of inversion order and of the available labels.
It holds for any remaining pools satisfying the two lower bounds on draw counts. -/
theorem graph_bound (prob : Odds light avoid hit) (tbl : LocalCheck light avoid F)
    {m : ℕ} (bound : m ≤ 505) : LocalAt F m := by
  induction m using Nat.strong_induction_on with
  | ind m ih =>
    intro s D k l e a b small dc hk hl ha hb hd onE cap plenty
    by_cases idle : s = 0 ∨ m = 0
    · apply (mass_le_volume ..).trans
      exact le_mul_of_one_le_left (vol_nn ..) (tbl.initial s m D small bound dc idle)
    obtain ⟨g,sg,hg⟩ := exists_subset_card_eq plenty
    have onG := onE.sub sg
    obtain ⟨v,hv,top,pd,dm,_,dens⟩ := onG.pivot (by omega)
    have h64 : (a ∪ b).card ≤ 64 := by simpa using card_le_univ (a ∪ b)
    have lower := dens.trans (Nat.mul_le_mul_right _ h64)
    rw [hg] at lower dm
    have ind : ∀ t < m, LocalAt F t := fun t ht ↦ ih t ht (by omega)
    apply (mass_antitone sg a b k l).trans
    rcases mem_union.mp hv with hv|hv
    · cases k with
      | zero => omega
      | succ k =>
        exact choose_left prob tbl ind bound (by omega) small dc hk hl ha hb hd
          onG (cap.sub sg) hg hv top pd dm lower
    · rw [mass_symm, volume_symm]
      rw [union_comm] at onG
      cases l with
      | zero => omega
      | succ l =>
        exact choose_left prob tbl ind bound (by omega) small dc hl hk hb ha hd.symm
          onG (cap.sub sg) hg hv top pd dm lower

end ProbeLimits.Rank.Bound
