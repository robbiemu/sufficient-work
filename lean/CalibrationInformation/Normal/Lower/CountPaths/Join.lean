module

public import CalibrationInformation.Normal.Lower.PathSpec
public import CalibrationInformation.Normal.Bank.Products
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Count aligned baseline sites along a possibly backtracking path. Every
step starts another full early-column interval. All starts have the public
residue modulo 256, so an upward step cannot skip an intermediate site. -/

@[expose] public section

noncomputable section

namespace CalibrationInformation.Normal.Lower

open Finset

namespace Paths

variable {t : Bool} (p : Paths t)

/-- Length of the early-column interval in steps of 256. -/
def span : ℕ := 1199*(52*76)*2^80

def start (w : Word) (i : Fin 513) : ℤ := baseline t (p.source w i)

def travel (w : Word) (i : Fin 513) : ℤ := (p.start w i - p.start w 0)/256

theorem travel_exact (w : Word) (i : Fin 513) :
    256 * p.travel w i = p.start w i - p.start w 0 := by
  have hi := total_baseline_grid t (p.consistent w i)
  have h₀ := total_baseline_grid t (p.consistent w 0)
  have hd : 256 ∣ p.start w i - p.start w 0 := by
    have h := dvd_sub hi h₀
    rw [sub_sub_sub_cancel_right] at h
    exact h
  exact Int.mul_ediv_cancel' hd

theorem step (w : Word) (k : Fin 512) :
    p.travel w k.succ ≤ p.travel w k.castSucc + span := by
  have hs := (abs_le.mp (p.adjacent w k)).2
  change p.start w k.succ - p.start w k.castSucc ≤ 700*(52*76)*2^88 at hs
  have bound : (700:ℤ)*(52*76)*2^88 ≤ 256 * span := by decide +kernel
  linarith only [hs,bound,p.travel_exact w k.succ,p.travel_exact w k.castSucc]

private theorem join {m a : ℕ} (pos : Fin (m+1) → ℤ) (h₀ : pos 0 = 0)
    (step : ∀ i : Fin m, pos i.succ ≤ pos i.castSucc + a) (i : Fin (m+1))
    (j : ℤ) (hj : 0 ≤ j) (upper : j ≤ pos i + a) :
    ∃ k, ∃ n : Fin (a+1), j = pos k + n.val := by
  induction i using Fin.induction with
  | zero =>
    exact ⟨0,⟨j.toNat,by omega⟩,by simp only [h₀,zero_add,Int.toNat_of_nonneg hj]⟩
  | succ i ih =>
    by_cases h : j ≤ pos i.castSucc + a
    · exact ih h
    · have := step i
      exact ⟨i.succ,⟨(j-pos i.succ).toNat,by omega⟩,by dsimp; omega⟩

/-- The signed displacement is used in the mean estimate. Negative total
length gives an empty contribution, and may only improve that estimate. -/
def count (w : Word) : ℕ := (p.travel w 512 + span).toNat

theorem attain (w : Word) (j : Fin (p.count w)) :
    ∃ x, Consistent t x ∧ gain t x = labelledGain t w ∧
      baseline t x = p.start w 0 + 256 * j.val := by
  have hu : (j.val : ℤ) ≤ p.travel w 512 + span := by
    have hj : j.val < (p.travel w 512 + span).toNat := j.isLt
    omega
  have hz : p.travel w 0 = 0 := by simp [travel]
  obtain ⟨k,n,he⟩ := join (p.travel w) hz (p.step w) 512 j.val (Int.natCast_nonneg _) hu
  obtain ⟨x,hc,hg,hb⟩ := p.interval w k n
  refine ⟨x,hc,hg,?_⟩
  change baseline t x = p.start w k + 256 * n.val at hb
  linarith only [he,hb,p.travel_exact w k]

end Paths

end CalibrationInformation.Normal.Lower
