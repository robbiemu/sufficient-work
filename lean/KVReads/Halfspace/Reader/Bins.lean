module

public import KVReads.Halfspace.Reader.Basic

/-! # Exact thresholds and telescoping signed aggregates -/

@[expose] public section

namespace KVReads.Halfspace

set_option exponentiation.threshold 532

def threshold (a : ℤ) (j : ℕ) := a - (edge j:ℤ) + 1

def deficit (a z : ℤ) := (a-z).toNat

/-- Strict on the right, inclusive on the left. The one-unit adjustment
in the paid predicate accounts for an integer dot exactly at the edge. -/
theorem threshold_iff {a z : ℤ} (hz : z ≤ a) (j : ℕ) :
    threshold a j ≤ z ↔ deficit a z / step < j := by
  rw [Nat.div_lt_iff_lt_mul step_pos]
  unfold threshold edge deficit
  omega

namespace Bin

variable {n d : ℕ}

/-- The row assignment is used only on the proof side. -/
def slot (s : Fin n → ℤ) (a : ℤ) (i : Fin n) := deficit a (s i) / step

def seen (b : Fin n → ℕ) (j : ℕ) : ℕ := ∑ i, if b i < j then 1 else 0

def subtotal (b : Fin n → ℕ) (j : ℕ) (u : Fin n → ℤ) : ℤ :=
  ∑ i, if b i < j then u i else 0

def weighted (b : Fin n → ℕ) (j p : ℕ) (u : Fin n → ℤ) : ℤ :=
  ∑ i, if b i < j then (binWeight (b i) p:ℤ) * u i else 0

theorem seen_eq (b : Fin n → ℕ) (j : ℕ) :
    seen b j = (Finset.univ.filter (fun i => b i < j)).card := by
  simp [seen]

theorem seen_le (b : Fin n → ℕ) (j : ℕ) : seen b j ≤ n := by
  rw [seen_eq]
  exact (Finset.card_filter_le _ _).trans (Finset.card_fin n).le

theorem seen_mono (b : Fin n → ℕ) (j : ℕ) : seen b j ≤ seen b (j+1) := by
  rw [seen_eq, seen_eq]
  exact Finset.card_le_card (Finset.monotone_filter_right _ fun _ _ h => Nat.lt_succ_of_lt h)

theorem subtotal_same (b : Fin n → ℕ) {j : ℕ} (he : seen b j = seen b (j+1))
    (u : Fin n → ℤ) : subtotal b (j+1) u = subtotal b j u := by
  rw [seen_eq, seen_eq] at he
  have sub : Finset.univ.filter (fun i => b i < j) ⊆
      Finset.univ.filter (fun i => b i < j+1) :=
    Finset.monotone_filter_right _ fun _ _ h => Nat.lt_succ_of_lt h
  simp only [subtotal, ← Finset.sum_filter, Finset.eq_of_subset_of_card_le sub he.ge]

theorem subtotal_one (b : Fin n → ℕ) (j : ℕ) :
    subtotal b j (fun _ => 1) = seen b j := by simp [subtotal, seen]

/-- One subtraction and one multiplication per signed aggregate. The
constant payload one is the identical calculation for the denominator. -/
theorem weighted_step (b : Fin n → ℕ) (j p : ℕ) (u : Fin n → ℤ) :
    weighted b (j+1) p u =
      weighted b j p u + (binWeight j p:ℤ) * (subtotal b (j+1) u - subtotal b j u) := by
  unfold weighted subtotal
  rw [← Finset.sum_sub_distrib, Finset.mul_sum, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  rcases lt_trichotomy (b i) j with h | h | h
  · simp [h, Nat.lt_succ_of_lt h]
  · simp [h]
  · simp [not_lt.mpr h.le, not_le.mpr h]

theorem weighted_same (b : Fin n → ℕ) {j : ℕ} (he : seen b j = seen b (j+1))
    (p : ℕ) (u : Fin n → ℤ) : weighted b (j+1) p u = weighted b j p u := by
  rw [weighted_step, subtotal_same b he u, sub_self, mul_zero, add_zero]

theorem weighted_final (s : Fin n → ℤ) (a : ℤ) (p : ℕ) (u : Fin n → ℤ) :
    weighted (slot s a) (binCount p) p u =
      ∑ i, (coefficient (deficit a (s i)) p:ℤ) * u i := by
  refine Finset.sum_congr rfl fun i _ => ?_
  change (if slot s a i < binCount p then (binWeight (slot s a i) p:ℤ) * u i else 0) =
    ((if slot s a i < binCount p then binWeight (slot s a i) p else 0 : ℕ):ℤ) * u i
  split <;> simp

variable {s : Fin n → ℤ} {a : ℤ} {V : Fin n → Fin d → ℤ} {ask : ℤ → Reply d}

theorem count_eq (ha : Answers s V ask) (hm : IsPeak s a) (j : ℕ) :
    (ask (threshold a j)).count = seen (slot s a) j := by
  rw [ha.count]
  refine Finset.sum_congr rfl fun i _ => ?_
  exact if_congr (threshold_iff (hm.upper i) j) rfl rfl

theorem sum_eq (ha : Answers s V ask) (hm : IsPeak s a) (j : ℕ) (r : Fin d) :
    (ask (threshold a j)).sum r = subtotal (slot s a) j (fun i => V i r) := by
  rw [ha.sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  exact if_congr (threshold_iff (hm.upper i) j) rfl rfl

end Bin
end KVReads.Halfspace
