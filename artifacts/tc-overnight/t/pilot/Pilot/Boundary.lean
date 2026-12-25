module

public import Pilot.Registered

@[expose] public section

namespace Pilot

/-- With the exact top set, every cross comparison agrees. -/
theorem perfect_head {k m : Nat} {is os : List Nat} {stat : Statistic}
    (hs : Between stat) (P : Panel k m is os) (perfect : misses k is = 0)
    (s t a : Nat) : passes stat is os s t a = draws k m s t := by
  have left := List.countP_eq_zero.mp (show is.countP (missed k) = 0 from perfect)
  have right := List.countP_eq_zero.mp (P.balance.trans perfect)
  have clean : ∀ i ∈ is, ∀ o ∈ os, ¬o < i := by
    intro i hi o ho
    have lo := left i hi
    have up := right o ho
    simp only [missed, winner, decide_eq_true_eq] at lo up
    omega
  have w := pilots_one is os s t
  rw [P.insiders, P.outsiders] at w
  rw [← w]
  apply pilots_congr
  intro u hu v hv
  have zero : inversions u v = 0 := by
    have eq : ∀ o ∈ v, hits u o = 0 := by
      intro o ho
      apply List.countP_eq_zero.mpr
      intro i hi h
      exact clean i (hu.subset hi) o (hv.subset ho) (of_decide_eq_true h)
    simpa [inversions, total_const] using
      (total_congr (xs := v) (f := hits u) (g := fun _ => 0) eq)
  have bound := (hs u v (P.sorted.sublist hv)).2
  rw [zero] at bound
  simp [indicator, Nat.eq_zero_of_le_zero bound]

private theorem one_sum (n s : Nat) :
    mass (n+1) 1 s 0 + mass (n+1) 1 s 1 = choose (n+1) s := by
  cases s <;> simp [mass, pascal]

private theorem one_selected (n s : Nat) :
    (n+1) * mass (n+1) 1 s 1 = s * choose (n+1) s := by
  cases s <;> simp [mass, selected_count, show choose 1 1 = 1 by rfl]

private theorem clean_or_both (k m s t : Nat) :
    lowerTail (k+1) (m+1) 1 s t 0 + mass (k+1) 1 s 1 * mass (m+1) 1 t 1 =
    draws (k+1) (m+1) s t := by
  simp [lowerTail, productLaw, histogram, show List.range (1+1) = [0, 1] by rfl, indicator]
  rw [Nat.add_assoc, ← Nat.mul_add, one_sum m t, ← Nat.add_mul, one_sum k s, draws]

/-- Exact-set test, written without division. With one miss the worst clean
fraction is one minus the product of the two sampling fractions. -/
theorem one_miss (k m s t : Nat) :
    (k+1)*(m+1) * lowerTail (k+1) (m+1) 1 s t 0 + (s*t) * draws (k+1) (m+1) s t =
    (k+1)*(m+1) * draws (k+1) (m+1) s t := by
  have e := congrArg ((k+1)*(m+1) * ·) (clean_or_both k m s t)
  simp only [Nat.mul_add ((k+1)*(m+1))] at e
  rw [Nat.mul_mul_mul_comm (k+1) (m+1) (mass ..) (mass ..),
    one_selected, one_selected, Nat.mul_mul_mul_comm s _ t] at e
  exact e

end Pilot
