module

public import KVReads.Li.Index.Tariff

/-!
# The query receipt

In addition to the full integer reader, each head pays three aligned
packets for the rational query, the addressed source, and the answer.
The return packet carries the ID and exact rational score. Repeated
source addresses are charged again. All arithmetic around the integer
batch is covered by the same three fixed-packet tariffs.
-/

@[expose] public section

namespace KVReads.Li.Index

open Halfspace.Wire (fixedBits fixedCost fixedConstant margin)

variable {m H b : ℕ} {K : Fin m → Fin 128 → ℚ} {Q : Fin H → Fin 128 → ℚ}
    {db : Block b K} {r : Receipt m H}

def lines (db : Block b K) (Q : Fin H → Fin 128 → ℚ) (r : Receipt m H) : ℕ :=
  let a := queryArray b m Q
  Halfspace.Transfer.lines db.directory (indexed a) r.batch + H*3*(frame b m + margin)

def transferBits (db : Block b K) (Q : Fin H → Fin 128 → ℚ) (r : Receipt m H) : ℕ :=
  let a := queryArray b m Q
  Halfspace.Transfer.bits db.directory (indexed a) r.batch + H*3*fixedBits (frame b m)

noncomputable section

def work (db : Block b K) (Q : Fin H → Fin 128 → ℚ) (r : Receipt m H) : ℕ :=
  Halfspace.callWork db.directory.forest (queries b m Q)
    (Halfspace.searchBits db.directory (queries b m Q)) r.batch + H*3*fixedCost (frame b m)

def queryConstant (H : ℕ) : ℝ :=
  (Halfspace.callConstant H + (H*3*fixedConstant : ℕ)) * 1600^6

def queryLimit (H m b : ℕ) : ℝ :=
  queryConstant H * (m:ℝ)^Halfspace.alpha * ((b + m.size + 1 : ℕ):ℝ)^6

theorem queryConstant_nonneg (H : ℕ) : 0 ≤ queryConstant H := by
  have := Halfspace.callConstant_nonneg H
  unfold queryConstant
  positivity

theorem Batch.transferred (ok : Batch db Q r) :
    1024 * lines db Q r = transferBits db Q r ∧ transferBits db Q r ≤ work db Q r := by
  obtain ⟨_, h, h', _⟩ := Halfspace.Certified.transfers (db := db.directory) ok
  constructor
  · unfold queries at h
    simp only [lines, transferBits, Nat.mul_add, h, fixedBits, Nat.mul_left_comm 1024]
  · exact Nat.add_le_add h' (Nat.mul_le_mul_left _ (Nat.le_add_right ..))

theorem frame_power (b m e : ℕ) :
    ((frame b m + 1 : ℕ):ℝ)^e ≤ (1600:ℝ)^e * ((b + m.size + 1 : ℕ):ℝ)^e := by
  rw [← mul_pow]
  exact pow_le_pow_left₀ (by positivity) (by exact_mod_cast frame_le b m) e

private theorem extra_le (hm : 0 < m) (H b : ℕ) :
    ((H*3*fixedCost (frame b m) : ℕ):ℝ) ≤
      ((H*3*fixedConstant : ℕ):ℝ) * (m:ℝ)^Halfspace.alpha * ((frame b m + 1 : ℕ):ℝ)^6 := by
  have hx := Nat.mul_le_mul_left (H*3) (packet_work (e := 6) (by decide) b m)
  rw [← Nat.mul_assoc] at hx
  calc
    _ ≤ ((H*3*fixedConstant : ℕ):ℝ) * ((frame b m + 1 : ℕ):ℝ)^6 := by exact_mod_cast hx
    _ ≤ _ := mul_le_mul_of_nonneg_right
      (le_mul_of_one_le_right (by positivity) (Halfspace.one_le_potential hm)) (by positivity)

theorem Batch.work_le (ok : Batch db Q r) (hm : 0 < m)
    (hk : ∀ i, Fits b (K i)) (hq : ∀ h, Fits b (Q h)) :
    (work db Q r : ℝ) ≤ queryLimit H m b := by
  have hc := ok.bill.trans (Halfspace.callLimit_mono (batch_width hk hq) H m)
  rw [work, Nat.cast_add]
  refine (add_le_add hc (extra_le hm H b)).trans ?_
  unfold Halfspace.callLimit frame
  rw [← add_mul, ← add_mul]
  have hn := Halfspace.callConstant_nonneg H
  refine (mul_le_mul_of_nonneg_left (frame_power b m 6) (by positivity)).trans_eq ?_
  unfold queryLimit queryConstant
  ring

/-- The complete integer trace and the source reread share one receipt. -/
structure Certified (db : Block b K) (Q : Fin H → Fin 128 → ℚ)
    (r : Receipt m H) : Prop extends Recovered b K Q r where
  batch : Batch db Q r
  operands : ∀ h, Operands b m (Q h) (K (r.row h)) (r.integerPeak h) (r.peak h)
  aligned : 1024 * lines db Q r = transferBits db Q r
  transfers : 1024 * lines db Q r ≤ work db Q r
  bill : (work db Q r : ℝ) ≤ queryLimit H m b

theorem checked_read (db : Block b K) (Q : Fin H → Fin 128 → ℚ) (hm : 0 < m)
    (hk : ∀ i, Fits b (K i)) (hq : ∀ h, Fits b (Q h)) :
    Certified db Q (read db Q hm) := by
  have hb := paid_batch db Q hm
  have hr := recovered db Q hm hk hq
  obtain ⟨aligned, transfer⟩ := hb.transferred
  exact ⟨hr, hb, hr.operands hk hq, aligned, aligned.trans_le transfer, hb.work_le hm hk hq⟩

end
end KVReads.Li.Index
