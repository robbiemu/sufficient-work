module

public import KVReads.Halfspace.Reader.Receipt

/-!
# Charging the actual sequence of halfspace probes

The receipt retains a list of integer thresholds in order. Entries are
repeated when the same threshold is queried again. The fee function is for
accounting, outside the reader. We prove that its sum over this trace is
bounded by the resources of the very nodes and labels visited by the run.
-/

@[expose] public section

namespace KVReads.Halfspace

variable {n d b w : ℕ} {ask : ℤ → Reply d}

namespace Tally

def cost (x : Tally) (fee : ℤ → ℕ) : ℕ := (x.cuts.map fee).sum

def units (x : Tally) := x.visits + x.inspections

structure Traced (ask : ℤ → Reply d) (w : ℕ) (x : Tally) : Prop where
  length : x.cuts.length = x.calls
  fits : ∀ t ∈ x.cuts, t.natAbs ≤ 2^w
  accounted : x.cost (fun t => (ask t).visits + (ask t).inspections) = x.units

theorem empty_traced : Traced ask w empty := by
  constructor <;> simp [empty, cost, units]

theorem one_traced {t : ℤ} (ht : t.natAbs ≤ 2^w) :
    Traced ask w (one t (ask t)) := by
  constructor <;> simp [one, cost, units, ht]

theorem Traced.combine {x y : Tally} (hx : Traced ask w x) (hy : Traced ask w y) :
    Traced ask w (x.combine y) := by
  constructor
  · simp only [Tally.combine, List.length_append, hx.length, hy.length]
  · intro t ht
    rcases List.mem_append.mp ht with ht | ht
    · exact hx.fits _ ht
    · exact hy.fits _ ht
  · have a := hx.accounted
    have b := hy.accounted
    simp only [Tally.combine, cost, List.map_append, List.sum_append, units] at a b ⊢
    rw [a, b]
    omega

/-- Pay only reached cutoffs, including all repeated probes and empty bins. -/
theorem Traced.cost_le {x : Tally} {fee : ℤ → ℕ} {price : ℕ} (hx : Traced ask w x)
    (hfee : ∀ t : ℤ, t.natAbs ≤ 2^w → fee t ≤
      ((ask t).visits + (ask t).inspections) * price) :
    x.cost fee ≤ x.units * price := by
  rw [← hx.accounted]
  unfold cost
  have hf := hx.fits
  generalize x.cuts = cuts at hf ⊢
  induction cuts with
  | nil => simp
  | cons t cuts ih =>
    simp only [List.map_cons, List.sum_cons]
    rw [add_mul]
    exact Nat.add_le_add (hfee t (hf t (by simp))) (ih (fun u hu => hf u (by simp [hu])))

end Tally

/-- Width common to the maximum search, the shifted thresholds, all
unweighted and weighted sums, and the dimension-128 input headers. -/
def queryBits (n b : ℕ) := b + n.size + precision n + 540

private theorem bisect_trace (ask : ℤ → Reply d) (w k : ℕ) (lo : ℤ)
    (hl : -(2:ℤ)^w ≤ lo) (hu : lo + 2^k ≤ (2:ℤ)^w) :
    Tally.Traced ask w (bisect ask k lo).tally := by
  induction k generalizing lo with
  | zero => exact Tally.empty_traced
  | succ k ih =>
    rw [pow_succ] at hu
    have hk : 0 < (2:ℤ)^k := by positivity
    let mid := lo + 2^k
    have hm : mid.natAbs ≤ 2^w := by
      have h : |mid| ≤ (2:ℤ)^w := abs_le.mpr (by dsimp [mid]; constructor <;> omega)
      rw [← Int.natCast_natAbs] at h
      exact_mod_cast h
    rw [bisect]
    exact (Tally.one_traced hm).combine
      (ih (if 0 < (ask mid).count then mid else lo)
        (by unfold mid; split <;> omega) (by unfold mid; split <;> omega))

theorem peak_trace (ask : ℤ → Reply d) (n b : ℕ) :
    Tally.Traced ask (queryBits n b) (findPeak ask b).tally := by
  have h : (2:ℤ)^b ≤ 2^queryBits n b :=
    pow_le_pow_right₀ (by norm_num) (by unfold queryBits; omega)
  exact bisect_trace _ _ _ _ (by omega) (by rw [pow_succ]; omega)

theorem threshold_fits {a : ℤ} (ha : a.natAbs ≤ 2^b) {j : ℕ}
    (hj : j ≤ binCount (precision n)) : (threshold a j).natAbs ≤ 2^queryBits n b := by
  have he := Coefficient.edge_lt hj
  let w := b + n.size + precision n + 538
  have h₁ : 2^b ≤ 2^w := Nat.pow_le_pow_right (by decide) (by dsimp [w]; omega)
  have h₂ : 2^(precision n+271) ≤ 2^w :=
    Nat.pow_le_pow_right (by decide) (by dsimp [w]; omega)
  rw [show queryBits n b = w+2 by unfold queryBits w; omega, pow_add]
  have : 0 < 2^w := by positivity
  unfold threshold
  omega

theorem scan_trace (ask : ℤ → Reply d) {a : ℤ} (ha : a.natAbs ≤ 2^b)
    (j : ℕ) (hj : j ≤ binCount (precision n)) :
    Tally.Traced ask (queryBits n b) (Scan.scan ask a n (precision n) j).tally := by
  induction j with
  | zero => exact Tally.empty_traced
  | succ j ih =>
    have h := ih (Nat.le_of_succ_le hj)
    rw [Scan.scan]
    split
    · exact h
    · rw [Scan.take_tally]
      exact h.combine (Tally.one_traced (threshold_fits ha hj))

theorem issue_trace {s : Fin n → ℤ} {V : Fin n → Fin d → ℤ} (ha : Answers s V ask)
    (hn : 0 < n) (hr : InRange s b) :
    Tally.Traced ask (queryBits n b) (issue ask n b).tally := by
  obtain ⟨i, hi⟩ := (findPeak_exact ha hn hr).attained
  have hm : (findPeak ask b).peak.natAbs ≤ 2^b := by
    have h := hr i
    rw [hi] at h
    have h' := abs_le.mpr ⟨h.1, h.2.le⟩
    rw [← Int.natCast_natAbs] at h'
    exact_mod_cast h'
  exact (peak_trace _ _ _).combine (scan_trace ask hm _ le_rfl)

end KVReads.Halfspace
