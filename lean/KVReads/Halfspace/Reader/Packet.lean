module

public import KVReads.Halfspace.Reader.Local

/-!
# Receipt length and counters

The saved diagnostics comprise two scalar traces (search, then bins),
one list of occupied records and a constant number of fixed vectors.
All work counters, including the sum of the paid conversions, fit in the
same conservative wire format. Temporary Taylor registers have their own
separate bound in `Coefficient.Work`.
-/

@[expose] public section

namespace KVReads.Halfspace

variable {d n b w : ℕ} {ask : ℤ → Reply d}

namespace Tally

private theorem sum_le (cuts : List ℤ) (f : ℤ → ℕ) (cap : ℕ)
    (h : ∀ t ∈ cuts, f t ≤ cap) :
    (cuts.map f).sum ≤ cuts.length * cap := by
  induction cuts with
  | nil => simp
  | cons t ts ih =>
    simp only [List.map_cons, List.sum_cons, List.length_cons, Nat.succ_mul, add_comm _ cap]
    exact Nat.add_le_add (h t (by simp)) (ih (fun u hu => h u (by simp [hu])))

/-- The partial totals are monotone. The number of visits plus inspections
in the full trace therefore suffices to allocate both counters. -/
theorem Traced.units_le {x : Tally} (hx : Traced ask w x)
    (h : ∀ t : ℤ, t.natAbs ≤ 2^w →
      (ask t).visits ≤ 2^(w+2) ∧ (ask t).inspections ≤ 2^(w+2)) :
    x.units ≤ x.calls * 2^(w+3) := by
  rw [← hx.accounted, ← hx.length]
  apply sum_le
  intro t ht
  rw [pow_succ, mul_two]
  exact Nat.add_le_add (h t (hx.fits t ht)).1 (h t (hx.fits t ht)).2

end Tally

/-- At least two spare bits remain in the signed slot even at this endpoint. -/
def counterSize (w : ℕ) := 8*w+32

theorem counter_room (w : ℕ) : counterSize w + 2 ≤ Wire.wordBits (4*w) := by
  unfold counterSize Wire.wordBits Wire.margin
  omega

private theorem unit_slots (n b : ℕ) :
    probes n b * 2^(queryBits n b+3) ≤ 2^counterSize (queryBits n b) := by
  let w := queryBits n b
  have hp : probes n b ≤ 2^(7+(w+1)) := by
    rw [pow_add]
    exact ((Nat.le_succ _).trans (probes_le n b)).trans
      (Nat.mul_le_mul (by decide) Nat.lt_two_pow_self.le)
  refine (Nat.mul_le_mul_right _ hp).trans ?_
  rw [← pow_add]
  exact Nat.pow_le_pow_right (by decide) (by unfold counterSize w; omega)

private theorem work_slots (w : ℕ) :
    4194304 * (w+1)^6 + 262144 * (w+1)^2 ≤ 2^counterSize w := by
  have h : 4194304 * (w+1)^6 + 262144 * (w+1)^2 ≤ 2^23 * (w+1)^6 := by
    have h2 : (w+1)^2 ≤ (w+1)^6 := Nat.pow_le_pow_right (Nat.succ_pos w) (by decide)
    rw [show (2:ℕ)^23 = 8388608 by decide]
    omega
  refine h.trans ((Nat.mul_le_mul_left (2^23)
    (Nat.pow_le_pow_left (Nat.lt_two_pow_self (n := w+1)).le 6)).trans ?_)
  rw [← pow_mul, ← pow_add]
  exact Nat.pow_le_pow_right (by decide) (by unfold counterSize; omega)

/-- Three packets cover totals, vector state, words and conversion counts.
Reserve another packet per list element, including alignment. -/
def Receipt.storage (r : Receipt d) (n b : ℕ) : ℕ :=
  (3 + r.tally.cuts.length + r.bins.occupied.length) * Wire.fixedBits (4*queryBits n b)

def receiptConstant := 203 * (1024 * Wire.margin * 4)

/-- Physical size of the complete recorded query, excluding temporary
arithmetic scratch and the optional in-call page cache. -/
theorem storage_le {v : ℝ} {r : Receipt d} (hp : ProbesPaid n b v r)
    (hx : Tally.Traced ask (queryBits n b) r.tally) :
    r.storage n b ≤ receiptConstant * (queryBits n b + 1)^2 := by
  have h : 3 + r.tally.cuts.length + r.bins.occupied.length ≤ 203 * (queryBits n b+1) := by
    have hc := hx.length.trans_le hp.calls
    have ho : r.bins.occupied.length ≤ probes n b :=
      (hp.occupied.trans hp.bins).trans (Nat.le_add_left ..)
    have := probes_le n b
    omega
  have hb := (Wire.fixedBits_le (le_refl (4*queryBits n b))).trans
    (Nat.mul_le_mul_left _ (show 4*queryBits n b+1 ≤ 4*(queryBits n b+1) by omega))
  refine (Nat.mul_le_mul h hb).trans_eq ?_
  unfold receiptConstant
  ring

/-- Bounds on the non-data counters actually retained by a head. -/
structure Counters (n b : ℕ) (r : Receipt d) : Prop where
  visits : r.tally.units ≤ 2^counterSize (queryBits n b)
  arithmetic : r.bins.coefficientWork + r.roundWork ≤ 2^counterSize (queryBits n b)
  storage : r.storage n b ≤ receiptConstant * (queryBits n b+1)^2

theorem counter_bounds {v : ℝ} {s : Fin n → ℤ} {V : Fin n → Fin d → ℤ}
    (ha : Answers s V ask) (hn : 0 < n) (hr : InRange s b) (hd : d ≤ 128)
    (hv : ∀ i j, (V i j).natAbs ≤ 255 * 2^253)
    (hp : ProbesPaid n b v (issue ask n b))
    (hx : Tally.Traced ask (queryBits n b) (issue ask n b).tally)
    (hc : ∀ t : ℤ, t.natAbs ≤ 2^queryBits n b →
      (ask t).visits ≤ 2^(queryBits n b+2) ∧ (ask t).inspections ≤ 2^(queryBits n b+2)) :
    Counters n b (issue ask n b) := by
  exact ⟨(hx.units_le hc).trans ((Nat.mul_le_mul_right _ hp.calls).trans (unit_slots n b)),
    (Nat.add_le_add (scan_price hp) (conversion_price ha hn hr hd hv)).trans (work_slots _),
    storage_le hp hx⟩

end KVReads.Halfspace
