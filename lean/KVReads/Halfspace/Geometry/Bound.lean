module

public import KVReads.Halfspace.Geometry.Counts

/-! The arrangement recurrence and its explicit binomial bound. -/

@[expose] public section

namespace KVReads.Halfspace.Geometry.Arrangement

open Finset Matrix

def bound (v r : ℕ) : ℕ := ∑ j ∈ range (r+1), 2^j * v.choose j

@[simp] theorem bound_empty (r : ℕ) : bound 0 r = 1 := by
  rw [bound, sum_range_succ']
  simp

@[simp] theorem bound_point (v : ℕ) : bound v 0 = 1 := by simp [bound]

theorem bound_step (v r : ℕ) :
    bound (v+1) (r+1) = bound v (r+1) + 2 * bound v r := by
  unfold bound
  rw [sum_range_succ', sum_range_succ' (fun j => 2^j * v.choose j) (r+1),
    add_right_comm, mul_sum, ← sum_add_distrib]
  refine congrArg₂ (· + ·) (sum_congr rfl ?_) (by simp)
  intro j _
  rw [Nat.choose_succ_succ, pow_succ]
  ring

theorem bound_mono (v r : ℕ) : bound v r ≤ bound (v+1) r := by
  cases r with
  | zero => simp
  | succ r => rw [bound_step]; exact Nat.le_add_right _ _

theorem bound_pow (v r : ℕ) : bound v r ≤ (1 + 2 * v)^r := by
  induction v generalizing r with
  | zero => simp
  | succ v ih =>
    cases r with
    | zero => simp
    | succ r =>
      rw [bound_step]
      calc
        _ ≤ (1 + 2 * v)^(r+1) + 2 * (1 + 2 * v)^r :=
          Nat.add_le_add (ih _) (Nat.mul_le_mul_left _ (ih _))
        _ = (1 + 2 * (v+1)) * (1 + 2 * v)^r := by ring
        _ ≤ _ := by
          rw [pow_succ']
          exact Nat.mul_le_mul_left _ (Nat.pow_le_pow_left (by omega) _)

theorem patterns_bound {d v r : ℕ} (F : Tests d v) (o : Space d) (W : Direction d)
    (hr : Module.finrank ℚ W ≤ r) : (patterns F o W).card ≤ bound v r := by
  induction v generalizing o W r with
  | zero =>
    rw [bound_empty]
    exact card_le_one.mpr fun _ _ _ _ => funext fun i => Fin.elim0 i
  | succ v ih =>
    have hc := ih (vecTail F) o W hr
    apply (count_step F o W).trans
    by_cases hg : (gains F o W).Nonempty
    · obtain ⟨hd, z, hsub⟩ := gains_restrict F o W hg
      cases r with
      | zero => omega
      | succ r =>
        have hlow : Module.finrank ℚ (cut W (F 0)) ≤ r := by omega
        have hsmall := (card_le_card hsub).trans (ih (vecTail F) z _ hlow)
        rw [bound_step]
        exact Nat.add_le_add hc (Nat.mul_le_mul_left _ hsmall)
    · rw [not_nonempty_iff_eq_empty.mp hg, card_empty, mul_zero, add_zero]
      exact hc.trans (bound_mono v r)

end KVReads.Halfspace.Geometry.Arrangement
