module

public import WalshSigns.Run
import Mathlib.Tactic

/-! Exact-real unit-operation counts for the run with materialized tables. -/

@[expose] public section

namespace WalshSigns

theorem depth_le_width (k : ℕ) : k + 1 ≤ 2 ^ k := by
  induction k with
  | zero => decide
  | succ k ih => rw [pow_succ]; omega

namespace Selected

variable {m k : ℕ}

theorem merge_work (temperature : ℝ) (w : Vector ℝ m) (l r : Selected m k) :
    (merge temperature w l r).work = l.work + r.work +
      mergeAllowance m k (18 * m * (2 ^ k - 1) + k) := by
  change l.work + r.work + mergeAllowance m k
    (Prefix.treeBuildOps (prefixCells temperature w l r) + (prefixRun temperature w l r).realOps) = _
  rw [prefixRun_ops]

theorem merge_work_le (hm : 0 < m) (temperature : ℝ) (w : Vector ℝ m) (l r : Selected m k) :
    (merge temperature w l r).work ≤ l.work + r.work + 33 * m * 2 ^ k := by
  have hk : k ≤ m * 2 ^ k := (Nat.le_succ _).trans ((depth_le_width k).trans
    (Nat.le_mul_of_pos_left _ hm))
  rw [merge_work]
  apply Nat.add_le_add_left
  unfold mergeAllowance
  calc
    14 * m * 2 ^ k + (18 * m * (2 ^ k - 1) + k) ≤
        14 * m * 2 ^ k + (18 * m * 2 ^ k + m * 2 ^ k) := by
      gcongr
      exact Nat.sub_le _ _
    _ = 33 * m * 2 ^ k := by ring

end Selected

variable {m : ℕ}

theorem selectPrepared_work_le (hm : 0 < m) (temperature : ℝ) {k : ℕ}
    (w : Vector ℝ m) (prepared : Prepared m k) :
    (selectPrepared temperature w prepared).work ≤ 35 * m * 2 ^ k * k := by
  induction prepared generalizing w with
  | leaf => simp [selectPrepared]
  | @branch k a b _ ha hb =>
    let wLeft := w.zipWith (· * ·) b.initial
    let l := selectPrepared temperature wLeft a
    let wRight := w.zipWith (· * ·) l.means
    let r := selectPrepared temperature wRight b
    change (Selected.merge temperature w l r).work + 2 * m ≤ _
    have hmWidth : 2 * m ≤ 2 * m * 2 ^ k := Nat.le_mul_of_pos_right _ (by positivity)
    calc
      (Selected.merge temperature w l r).work + 2 * m ≤
          l.work + r.work + 33 * m * 2 ^ k + 2 * m :=
        Nat.add_le_add_right (Selected.merge_work_le hm temperature w l r) _
      _ ≤ 35 * m * 2 ^ k * k + 35 * m * 2 ^ k * k + 33 * m * 2 ^ k + 2 * m * 2 ^ k :=
        Nat.add_le_add (Nat.add_le_add_right (Nat.add_le_add (ha wLeft) (hb wRight)) _) hmWidth
      _ ≤ 35 * m * 2 ^ k * (k + 1) + 35 * m * 2 ^ k * (k + 1) := by
        calc
          _ = 35 * m * 2 ^ k * k + 35 * m * 2 ^ k * k + 35 * m * 2 ^ k := by ring
          _ ≤ 35 * m * 2 ^ k * k + 35 * m * 2 ^ k * k + (35 * m * 2 ^ k + 35 * m * 2 ^ k) := by
            omega
          _ = _ := by ring
      _ = 35 * m * 2 ^ (k + 1) * (k + 1) := by rw [pow_succ]; ring

theorem inputOutputWork_eq (m k : ℕ) : inputOutputWork m k = 7 * m * 2 ^ k + 2 * m + 1 := by
  have hd : 0 < 2 ^ k := pow_pos (by decide) _
  have h : 2 ^ k - 1 + 1 = 2 ^ k := Nat.sub_add_cancel hd
  unfold inputOutputWork
  calc
    _ = 6 * m * 2 ^ k + m * (2 ^ k - 1 + 1) + 2 * m + 1 := by ring
    _ = _ := by rw [h]; ring

/-- The charged unit-cost exact-real work bound includes normalization, temperature
setup, and the output. Natural-number indices and storage operations are separate. -/
theorem runWalsh_work_le (hm : 0 < m) (k : ℕ) (x : Fin m → Bits k → ℝ) :
    (runWalsh k x).work ≤ 35 * m * 2 ^ k * (k + 1) := by
  let out := runWalshWith (crestTemperature m (2 ^ k)) k (fun _ => 1) x
  change out.selected.work + inputOutputWork m k + 5 ≤ _
  have hw : out.selected.work ≤ 35 * m * 2 ^ k * k := by
    dsimp only [out]
    rw [runWalshWith_selected]
    exact selectPrepared_work_le hm _ _ _
  have hd : 1 ≤ m * 2 ^ k := Nat.mul_pos hm (pow_pos (by decide) _)
  have hmWidth : m ≤ m * 2 ^ k := Nat.le_mul_of_pos_right _ (pow_pos (by decide) _)
  rw [inputOutputWork_eq]
  calc
    _ ≤ 35 * m * 2 ^ k * k + (7 * m * 2 ^ k + 2 * m + 1) + 5 :=
      Nat.add_le_add_right (Nat.add_le_add_right hw _) _
    _ ≤ 35 * m * 2 ^ k * k + (7 * m * 2 ^ k + 2 * (m * 2 ^ k) + m * 2 ^ k) +
        5 * (m * 2 ^ k) := by omega
    _ = 35 * m * 2 ^ k * k + 15 * (m * 2 ^ k) := by ring
    _ ≤ 35 * m * 2 ^ k * k + 35 * (m * 2 ^ k) := by gcongr; decide
    _ = _ := by ring

end WalshSigns
