module

public import KVReads.Halfspace.Tree.Traversal

/-!
# Bit work and aligned space of the published forest

The query charge includes every live directory slot, even a vacant bit,
then the charges of exactly the occupied roots. Storage includes every
packed page and entry, with the geometric packets rounded up individually.
The certificate includes width checks for the signed output and counters.
-/

@[expose] public section

namespace KVReads.Halfspace

open Finset

variable {n d e m w B : ℕ} {K V : Fin n → Fin d → ℤ}

def spaceConstant : ℕ := 6 * recordConstant

namespace Forest

theorem slots_small (f : Forest K V e m) : f.slots ≤ 2*m := by
  by_cases zero : m = 0
  · rw [f.no_slots zero]
    exact Nat.zero_le _
  · have depth : Nat.clog 2 m ≤ m := Nat.clog_le_of_le_pow (Nat.lt_two_pow_self).le
    exact f.storage.2.trans (by omega)

private theorem merge_slot {cost localCost tail a b c d rate : ℕ}
    (step : cost ≤ rate) (here : localCost ≤ (a+b)*rate)
    (above : tail ≤ (c+d)*rate) :
    cost + localCost + tail ≤ (1+a+c+(b+d))*rate := by
  exact (Nat.add_le_add (Nat.add_le_add step here) above).trans_eq (by ring)

private theorem skip_slot {cost tail a b rate : ℕ} (step : cost ≤ rate)
    (above : tail ≤ (a+b)*rate) : cost + tail ≤ (1+a+b)*rate :=
  Wire.one_more step above

private theorem stored_slot {cost localCost tail a b c d rate : ℕ}
    (step : cost ≤ rate) (here : localCost ≤ (a+b)*rate) (entries : b+1 = a)
    (above : tail ≤ (2*c+d)*rate) :
    cost + localCost + tail ≤ (2*(a+c)+(1+d))*rate := by
  calc
    _ ≤ rate + (a+b)*rate + (2*c+d)*rate :=
      Nat.add_le_add (Nat.add_le_add step here) above
    _ = (1+(a+b)+(2*c+d))*rate := by ring
    _ ≤ _ := Nat.mul_le_mul_right _ (by omega)

namespace Published

variable {f : Forest K V e m}

theorem chargeAt_le (ok : f.Published) (Q : Fin d → ℤ) (T : ℤ) (hd : d ≤ 128)
    (hk : ∀ i j, (K i j).natAbs ≤ 2^B)
    (hq : ∀ j, (Q j).natAbs ≤ 2^B) (ht : T.natAbs ≤ 2^B) (hw : w ≤ B) :
    f.chargeAt w Q T ≤ ((f.read Q T).visits + (f.read Q T).inspections) * rangeUnit B := by
  induction ok with
  | empty => exact Nat.zero_le _
  | skip _ ih =>
    simp only [chargeAt, read, combine, Reply.empty, Nat.add_zero, Nat.zero_add]
    exact skip_slot (Wire.fixed_range hw) ih
  | slot _ block ih =>
    simp only [chargeAt, read, combine]
    exact merge_slot (Wire.fixed_range hw) (block.chargeAt_le Q T hd hk hq ht hw) ih

theorem storedAt_le (ok : f.Published) (hd : d ≤ 128)
    (hk : ∀ i j, (K i j).natAbs ≤ 2^B) (hw : w ≤ B) :
    f.storedAt w ≤ (2*f.pages + f.slots) * spaceUnit B := by
  induction ok with
  | empty => exact Nat.zero_le _
  | skip _ ih =>
    simp only [storedAt, pages, slots]
    refine (skip_slot (Wire.fixed_space hw) ih).trans ?_
    exact Nat.mul_le_mul_right _ (by omega)
  | @slot _ _ _ _ b _ block ih =>
    simp only [storedAt, pages, slots]
    exact stored_slot (Wire.fixed_space hw) (block.storedAt_le hd hk hw) b.construction.1 ih

end Published

variable {f : Forest K V e n}

/-- This includes all subset sums that might be read or accumulated. -/
theorem storage_certificate (ok : f.Published) (hd : d ≤ 128) (hn : n ≤ 2^B)
    (hk : ∀ i j, (K i j).natAbs ≤ 2^B)
    (hv : ∀ i j, (V i j).natAbs ≤ 255 * 2^253) :
    (∀ s : Finset (Fin n), (aggregate V s).count ≤ 2^(B+1) ∧
      ∀ j, (lookup (aggregate V s).sum j).natAbs ≤ 2^(B+262)) ∧
    f.space ≤ n * spaceConstant * (B+1) := by
  constructor
  · intro s
    have hs : s.card ≤ n := by simpa only [Fintype.card_fin] using s.card_le_univ
    exact Wire.aggregate_fits hv (hs.trans (hn.trans (Nat.pow_le_pow_right
      (by decide) (Nat.le_succ _))))
  · have cap : 2*f.pages + f.slots ≤ 6*n := by
      have := f.storage.1
      have := f.slots_small
      omega
    calc
      _ ≤ _ := ok.storedAt_le hd hk (f.backingWidth_le hn hk)
      _ ≤ 6*n * spaceUnit B := Nat.mul_le_mul_right _ cap
      _ = _ := by
        unfold spaceUnit spaceConstant
        ring

theorem space_bound (ok : f.Published) (hd : d ≤ 128) (hn : n ≤ 2^B)
    (hk : ∀ i j, (K i j).natAbs ≤ 2^B)
    (hv : ∀ i j, (V i j).natAbs ≤ 255 * 2^253) :
    f.space ≤ n * spaceConstant * (B+1) :=
  (storage_certificate ok hd hn hk hv).2

/-- The exact answer and the visit and inspection counters fit the
specified operand widths. The final inequality is about a charge on
this traversal, including repeated, separately aligned transfers. -/
theorem range_certificate (ok : f.Published) (Q : Fin d → ℤ) (T : ℤ)
    (hd : d ≤ 128) (hn : n ≤ 2^B) (hk : ∀ i j, (K i j).natAbs ≤ 2^B)
    (hv : ∀ i j, (V i j).natAbs ≤ 255 * 2^253)
    (hq : ∀ j, (Q j).natAbs ≤ 2^B) (ht : T.natAbs ≤ 2^B) :
    let reply := f.read Q T
    reply.count ≤ 2^B ∧
    (∀ j, (reply.sum j).natAbs ≤ 2^(B+262)) ∧
    reply.visits ≤ 2^(B+2) ∧ reply.inspections ≤ 2^(B+2) ∧
    f.charge Q T ≤ (reply.visits + reply.inspections) * rangeConstant * (B+1)^rangeExponent := by
  have answer := f.exact Q T
  let hits := univ.filter fun i => T ≤ dot Q (K i)
  have size : hits.card ≤ n := by simpa only [Fintype.card_fin] using hits.card_le_univ
  have paid : f.pages + f.slots ≤ 2^(B+2) := by
    have := f.storage.1
    have := f.slots_small
    rw [pow_add]
    omega
  refine ⟨?_, ?_, (f.visits_le Q T).trans paid, (f.inspections_le Q T).trans
    ((Nat.le_add_right ..).trans paid), ?_⟩
  · rw [answer.count, full_intervalRows, ← sum_filter, sum_const_nat (m := 1)
      (fun _ _ => rfl), Nat.mul_one]
    exact size.trans hn
  · intro j
    rw [answer.sum, full_intervalRows, ← sum_filter]
    exact Wire.signed_sum hv (size.trans (hn.trans
      (Nat.pow_le_pow_right (by decide) (Nat.le_succ _)))) j
  · rw [Nat.mul_assoc]
    exact ok.chargeAt_le Q T hd hk hq ht (max_le (f.backingWidth_le hn hk) (Wire.queryWidth_le hn hq ht))

theorem range_bound (ok : f.Published) (Q : Fin d → ℤ) (T : ℤ)
    (hd : d ≤ 128) (hn : n ≤ 2^B) (hk : ∀ i j, (K i j).natAbs ≤ 2^B)
    (hv : ∀ i j, (V i j).natAbs ≤ 255 * 2^253)
    (hq : ∀ j, (Q j).natAbs ≤ 2^B) (ht : T.natAbs ≤ 2^B) :
    f.charge Q T ≤ ((f.read Q T).visits + (f.read Q T).inspections) *
      rangeConstant * (B+1)^rangeExponent :=
  (range_certificate ok Q T hd hn hk hv hq ht).2.2.2.2

end Forest

end KVReads.Halfspace
