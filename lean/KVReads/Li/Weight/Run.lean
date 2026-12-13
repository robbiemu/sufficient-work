module

public import KVReads.Li.Weight.Round

/-! # The executable lower endpoint and its receipt

A zero deficit needs no series. Otherwise the program computes the ceiling
root, including its charge, before inspecting the tail cutoff. -/

@[expose] public section

namespace KVReads.Li.Weight

open Halfspace.Coefficient
open SharedMarks.ChargedExp (schoolbook schoolbook_le)

def frame (δ : ℚ) (p : ℕ) := δ.num.natAbs.size + 2*δ.den.size + 3*p + 20

def setup (δ : ℚ) (p : ℕ) := 16 * (frame δ p + 2)^2

def reducedRun (j p : ℕ) : ℕ × ℕ :=
  let s := polynomial j (bits p)
  let u := squareRun (down s (bits p)) (bits p) (steps p)
  (truncate u.1 p, downCost s (bits p) + u.2 + schoolbook u.1 (2^(steps p+3)))

def run (δ : ℚ) (p : ℕ) : ℕ × ℕ :=
  if δ = 0 then (2^p, setup δ p)
  else
    let j := ceilingRun (δ.num.natAbs * 2^(p+3)) (128 * δ.den^2)
    if j.1 ≤ 2^bits p then
      let r := reducedRun j.1 p
      (r.1, setup δ p + (j.2 + r.2))
    else (0, setup δ p + j.2)

def lower (δ : ℚ) (p : ℕ) := (run δ p).1

@[simp] theorem lower_zero (p : ℕ) : lower 0 p = 2^p := by simp [lower, run]

private theorem reducedRun_result (j p : ℕ) : (reducedRun j p).1 = finish j p := by
  simp only [reducedRun, finish, start, squareRun_result]

/-- Equation (2), including both the cutoff and the final shift. -/
theorem lower_bounds {δ : ℚ} (hδ : 0 ≤ δ) (p : ℕ) :
    (lower δ p:ℝ) / 2^p ≤ exactWeight δ ∧
      exactWeight δ - (lower δ p:ℝ) / 2^p ≤ 2 / 2^p := by
  by_cases hz : δ = 0
  · subst δ
    simp [div_self]
    positivity
  simp only [lower, run, hz, ↓reduceIte]
  split
  · rename_i h
    rw [reducedRun_result]
    exact finish_bounds hδ h
  · rename_i h
    rw [Nat.cast_zero, zero_div, sub_zero]
    exact ⟨(positive δ).le, (tail hδ h).trans
      (div_le_div_of_nonneg_right (by norm_num) (by positivity))⟩

theorem lower_le {δ : ℚ} (hδ : 0 ≤ δ) (p : ℕ) : lower δ p ≤ 2^p := by
  have h := (lower_bounds hδ p).1.trans (le_one hδ)
  rw [div_le_one (by positivity)] at h
  exact_mod_cast h

private theorem root_work {δ : ℚ} {p w : ℕ} (hw : frame δ p ≤ w) :
    (ceilingRun (δ.num.natAbs * 2^(p+3)) (128 * δ.den^2)).2 ≤
      (4*w+5)*(3*w+2)^2 := by
  unfold frame at hw
  apply ceilingRun_work
  · refine (Nat.mul_lt_mul_of_pos_right (Nat.lt_size_self δ.num.natAbs)
      (show 0 < 2^(p+3) by positivity)).trans_le ?_
    rw [← pow_add]
    exact Nat.pow_le_pow_right (by decide) (by omega)
  · refine (Nat.mul_le_mul_left 128 (Nat.pow_le_pow_left (Nat.lt_size_self δ.den).le 2)).trans ?_
    rw [show 128 = (2:ℕ)^7 by decide, ← pow_mul, ← pow_add]
    exact Nat.pow_le_pow_right (by decide) (by omega)

private theorem reduced_work {j p w : ℕ} (hj : j ≤ 2^bits p) (hw : bits p + 1 ≤ w) :
    (reducedRun j p).2 ≤ taylorCap w + w*(2*(2*w+2)^2) + (w+2)^2 := by
  have ht := downCost_le hw hj
  obtain ⟨hu, hs⟩ := squareRun_work (start_le hj) (steps p)
  have hh : steps p + 3 ≤ w := by unfold bits at hw; omega
  have hs' : (squareRun (start j p) (bits p) (steps p)).2 ≤ w * (2*(2*w+2)^2) := by
    apply hs.trans
    have : bits p ≤ w := by omega
    have : steps p ≤ w := by omega
    gcongr
  have hd := schoolbook_le
    (hu.trans (Nat.pow_le_pow_right (by decide) (show bits p ≤ w by omega)))
    (Nat.pow_le_pow_right (by decide : 0 < 2) hh)
  exact Nat.add_le_add (Nat.add_le_add ht hs') hd

/-- The same computation pays even for the test on the far tail. -/
theorem run_work {δ : ℚ} {p w : ℕ} (hw : frame δ p ≤ w) :
    (run δ p).2 ≤ arithmeticCap w := by
  have hs : setup δ p ≤ 16*(w+2)^2 := by unfold setup; gcongr
  have hb : bits p + 1 ≤ w := by unfold frame at hw; unfold bits; have := steps_le p; omega
  have hr := root_work hw
  rw [run]
  split
  · exact hs.trans (Nat.le_add_right ..)
  dsimp only
  split
  · rename_i h
    have ht := reduced_work h hb
    dsimp only [arithmeticCap]
    omega
  · dsimp only [arithmeticCap]
    omega

end KVReads.Li.Weight
