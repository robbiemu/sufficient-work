module

public import KVReads.Halfspace.Reader.Basic

/-! # Buying the maximum with half-open integer bisection -/

@[expose] public section

namespace KVReads.Halfspace

variable {n d : ℕ}

/-- The left endpoint and the charges incurred to find it. -/
structure Search where
  peak : ℤ
  tally : Tally

/-- The invariant interval starts at `lo` and has length `2^k`. -/
def bisect (ask : ℤ → Reply d) : ℕ → ℤ → Search
  | 0, lo => ⟨lo, .empty⟩
  | k+1, lo =>
    let mid := lo + 2^k
    let r := ask mid
    let rest := bisect ask k (if 0 < r.count then mid else lo)
    ⟨rest.peak, (Tally.one mid r).combine rest.tally⟩

def findPeak (ask : ℤ → Reply d) (b : ℕ) := bisect ask (b+1) (-(2:ℤ)^b)

variable {s : Fin n → ℤ} {V : Fin n → Fin d → ℤ} {ask : ℤ → Reply d} {v : ℝ}

theorem bisect_exact (h : Answers s V ask) {a : ℤ} (hm : IsPeak s a)
    (k : ℕ) (lo : ℤ) (hl : lo ≤ a) (hu : a < lo + 2^k) :
    (bisect ask k lo).peak = a := by
  induction k generalizing lo with
  | zero => rw [pow_zero] at hu; rw [bisect]; dsimp only; omega
  | succ k ih =>
    rw [pow_succ] at hu
    rw [bisect]
    simp only [h.positive hm]
    split <;> apply ih <;> omega

theorem findPeak_exact (h : Answers s V ask) (hn : 0 < n) {b : ℕ} (hr : InRange s b) :
    IsPeak s (findPeak ask b).peak := by
  obtain ⟨a, hm⟩ := peak_exists s hn
  obtain ⟨i, hi⟩ := hm.attained
  have hb := hr i
  rw [hi] at hb
  rw [findPeak, bisect_exact h hm _ _ hb.1 (by rw [pow_succ]; omega)]
  exact hm

theorem bisect_cost (hp : Paid v ask) (k : ℕ) (lo : ℤ) :
    (bisect ask k lo).tally.calls = k ∧ Tally.Within v (bisect ask k lo).tally := by
  induction k generalizing lo with
  | zero => exact ⟨rfl, Tally.empty_within _⟩
  | succ k ih =>
    let mid := lo + 2^k
    obtain ⟨hc, hw⟩ := ih (if 0 < (ask mid).count then mid else lo)
    rw [bisect]
    exact ⟨(congrArg (1 + ·) hc).trans (Nat.add_comm _ _), (hp mid).combine hw⟩

theorem findPeak_cost (hp : Paid v ask) (b : ℕ) :
    (findPeak ask b).tally.calls = b+1 ∧ Tally.Within v (findPeak ask b).tally :=
  bisect_cost hp _ _

end KVReads.Halfspace
