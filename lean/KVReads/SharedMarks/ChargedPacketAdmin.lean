module

public import KVReads.SharedMarks.ChargedPacketCoupling

/-! Bookkeeping uses only visited lists and rank scans. This allowance covers
local list walks for the payload and mark caches, addressed fields, and
head-state updates. Four operations per rank step cover its registers. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedPacketReader

open ChargedGrid ChargedFixedTariffs ChargedSeedCall ChargedDiscovery ChargedBits
open ChargedPayloadWork (sum_map_le_mul)

def workWidth (H V n d : ℕ) : ℕ := addressWidth (n+1)+H+V+d+4

def visitAdmin {L S T : Type} (H : ℕ) (v : Visit L S T) : ℕ :=
  let b := max v.old.length (max v.paid.length (v.ranks.length - 1))
  96*(H+1)^2*(b+2)^2

def bookWork {H V n d k : ℕ} (visits : VisitLog H V n d k) (attempts : AttemptLog k) : ℕ :=
  ((visits.map (visitAdmin H)).sum + 4*(attempts.map GapAttempt.rankSteps).sum) *
    workWidth H V n d ^ 2

theorem bookWork_le {H V n d k : ℕ} (δ : ℚ) (K : ℕ)
    (log : VisitLog H V n d k) (attempts : AttemptLog k)
    (hbound : ∀ v ∈ log, v.old.length ≤ addressCap (n+1) K ∧
      v.ranks.length ≤ addressCap (n+1) K + 1 ∧ v.paid.length ≤ addressCap (n+1) K)
    (hrank : (attempts.map GapAttempt.rankSteps).sum =
      (log.map (fun v => (v.ranks.map (fun r => (scanRank v.old r).2)).sum)).sum) :
    let P : Structure := { shape H V d k δ with maxK := K }
    bookWork log attempts ≤ log.length * bookTariff P (n+1) := by
  let A := addressCap (n+1) K
  let fee := fun v : Visit (Fin (k+1)) (CachedState H n d V k) (PurchasedFrame H V n) =>
    (v.ranks.map (fun r => (scanRank v.old r).2)).sum
  have hadmin (v) (hv : v ∈ log) : visitAdmin H v ≤ 96*(H+1)^2*(A+2)^2 := by
    obtain ⟨ho,hr,hp⟩ := hbound v hv
    have hm : max v.old.length (max v.paid.length (v.ranks.length - 1)) ≤ A :=
      max_le ho (max_le hp (by change v.ranks.length ≤ A+1 at hr; omega))
    exact Nat.mul_le_mul_left _ (Nat.pow_le_pow_left (Nat.add_le_add_right hm 2) 2)
  have hstep (v) (hv : v ∈ log) : fee v ≤ (A+2)^2 := by
    obtain ⟨ho,hr,_⟩ := hbound v hv
    refine (sum_map_le_mul v.ranks (fun r => (scanRank v.old r).2) hr
      (fun r _ => (lift_checks_le v.old r).trans ho)).trans ?_
    nlinarith only [Nat.zero_le A]
  have ha := sum_map_le_mul log (visitAdmin H) le_rfl hadmin
  have hs := sum_map_le_mul log fee le_rfl hstep
  have hnon : 1 ≤ (H+1)^2 := Nat.one_le_pow _ _ (Nat.succ_le_succ (Nat.zero_le _))
  have he : 96*(H+1)^2*(A+2)^2+4*(A+2)^2 ≤ 100*(H+1)^2*(A+2)^2 := by
    calc
      96*(H+1)^2*(A+2)^2+4*(A+2)^2 ≤ 96*(H+1)^2*(A+2)^2+4*(H+1)^2*(A+2)^2 := by
        apply Nat.add_le_add_left
        have h := Nat.mul_le_mul_right ((A+2)^2) (Nat.mul_le_mul_left 4 hnon)
        simpa only [Nat.mul_one] using h
      _ = _ := by ring
  dsimp only
  rw [bookWork,hrank]
  calc
    _ ≤ (log.length*(96*(H+1)^2*(A+2)^2)+4*(log.length*(A+2)^2))*workWidth H V n d^2 :=
      Nat.mul_le_mul_right _ (Nat.add_le_add ha (Nat.mul_le_mul_left 4 hs))
    _ = log.length*(96*(H+1)^2*(A+2)^2+4*(A+2)^2)*workWidth H V n d^2 := by ring
    _ ≤ _ := by
      unfold bookTariff workWidth
      change log.length*(96*(H+1)^2*(A+2)^2+4*(A+2)^2)*_ ≤ log.length*((100*(H+1)^2*(A+2)^2)*_)
      rw [← Nat.mul_assoc]
      exact Nat.mul_le_mul_right _ (Nat.mul_le_mul_left _ he)

end KVReads.SharedMarks.ChargedPacketReader
