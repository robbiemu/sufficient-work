module

public import KVReads.Halfspace.Reader.Queries

/-!
# Operands of the cumulative-to-bin loop

Use the row specification only to bound registers. The implementation uses
two cumulative replies and never reconstructs a row list. The denominator
is the same integer operation as one coordinate with all values equal to one.
-/

@[expose] public section

namespace KVReads.Halfspace

set_option exponentiation.threshold 540

variable {n d p j b : ℕ}

namespace Bin

/-- The operand bounds also hold for signed values of either sign in the
same bin. No positivity or lower bound on a partial total is used here. -/
private theorem partial_bounds (a : Fin n → ℕ) (j p : ℕ) {V : Fin n → Fin d → ℤ}
    (hv : ∀ i k, (V i k).natAbs ≤ 255 * 2^253) :
    seen a j ≤ 2^n.size ∧
    (weighted a j p (fun _ => 1)).natAbs ≤ 2^(n.size+p) ∧
    ∀ k, (subtotal a j (fun i => V i k)).natAbs ≤ 2^(n.size+261) ∧
      (weighted a j p (fun i => V i k)).natAbs ≤ 2^(n.size+p+261) := by
  let c (i) := if a i < j then binWeight (a i) p else 0
  let u (i) := if a i < j then 1 else 0
  have hc (i) : c i ≤ 2^p := by
    unfold c
    split
    · exact slow_le (edge (a i+1)) p
    · exact Nat.zero_le _
  have hu (i) : u i ≤ 2^0 := by unfold u; split <;> decide
  obtain ⟨ht, hx⟩ := emitSums_inputs hv hc
  have hs := (emitSums_inputs hv hu).2
  refine ⟨(seen_le a j).trans (Nat.lt_size_self n).le, ?_, fun k => ⟨?_, ?_⟩⟩
  · have he : weighted a j p (fun _ => 1) = ((∑ i, c i : ℕ):ℤ) := by
      simp [weighted, c]
    rw [he, Int.natAbs_natCast]
    exact ht
  · simpa [subtotal, u, ite_mul] using hs k
  · simpa [weighted, c, ite_mul] using hx k

end Bin

namespace Scan

/-- The three elementary signed operations in one changed component. -/
structure Cell (w : ℕ) (acc old new : ℤ) (c : ℕ) : Prop where
  previous : acc.natAbs ≤ 2^w
  left : old.natAbs ≤ 2^w
  right : new.natAbs ≤ 2^w
  factor : c ≤ 2^w
  difference : (new - old).natAbs ≤ 2^w
  product : ((c:ℤ) * (new - old)).natAbs ≤ 2^w
  result : (acc + (c:ℤ) * (new - old)).natAbs ≤ 2^w

private theorem cell_of_bounds {acc old new : ℤ} {c t w : ℕ}
    (ha : acc.natAbs ≤ 2^(t+p)) (hl : old.natAbs ≤ 2^t) (hr : new.natAbs ≤ 2^t)
    (hc : c ≤ 2^p) (hw : t+p+2 ≤ w) : Cell w acc old new c := by
  have hd : (new - old).natAbs ≤ 2^(t+1) := by
    rw [pow_succ, mul_two]
    exact (Int.natAbs_sub_le ..).trans (Nat.add_le_add hr hl)
  have hp : ((c:ℤ) * (new - old)).natAbs ≤ 2^(t+p+1) := by
    rw [Int.natAbs_mul, Int.natAbs_natCast, show t+p+1 = p+(t+1) by omega, pow_add]
    exact Nat.mul_le_mul hc hd
  have hs : (acc + (c:ℤ) * (new - old)).natAbs ≤ 2^(t+p+2) := by
    rw [pow_succ, mul_two]
    exact (Int.natAbs_add_le ..).trans
      (Nat.add_le_add (ha.trans (Nat.pow_le_pow_right (by decide) (by omega))) hp)
  exact ⟨ha.trans (Nat.pow_le_pow_right (by decide) (by omega)),
    hl.trans (Nat.pow_le_pow_right (by decide) (by omega)),
    hr.trans (Nat.pow_le_pow_right (by decide) (by omega)),
    hc.trans (Nat.pow_le_pow_right (by decide) (by omega)),
    hd.trans (Nat.pow_le_pow_right (by decide) (by omega)),
    hp.trans (Nat.pow_le_pow_right (by decide) (by omega)),
    hs.trans (Nat.pow_le_pow_right (by decide) hw)⟩

variable {s : Fin n → ℤ} {a : ℤ} {V : Fin n → Fin d → ℤ} {ask : ℤ → Reply d}

/-- Includes every step that could change the accumulator, even the
hypothetical update in a bin skipped on equal counts. -/
theorem cells (ha : Answers s V ask) (hm : IsPeak s a)
    (hv : ∀ i k, (V i k).natAbs ≤ 255 * 2^253) (j b : ℕ) :
    let p := precision n
    let x := scan ask a n p j
    let r := ask (threshold a (j+1))
    let c := (binRun j p).1
    Cell (queryBits n b) x.total x.seen r.count c ∧
      ∀ k, Cell (queryBits n b) (lookup x.numerator k) (lookup x.sums k) (r.sum k) c := by
  have hx := scan_agrees ha hm (precision n) j
  obtain ⟨hc, ht, hs⟩ := Bin.partial_bounds (Bin.slot s a) j (precision n) hv
  obtain ⟨hc', _, hs'⟩ := Bin.partial_bounds (Bin.slot s a) (j+1) (precision n) hv
  have hw : (binRun j (precision n)).1 ≤ 2^precision n := by
    rw [binRun_result]
    exact slow_le (edge (j+1)) (precision n)
  dsimp only
  constructor
  · rw [hx.total, hx.count, Bin.count_eq ha hm]
    exact cell_of_bounds (t := n.size) (p := precision n) ht
      (by rw [Int.natAbs_natCast]; exact hc) (by rw [Int.natAbs_natCast]; exact hc') hw
      (by unfold queryBits; omega)
  · intro k
    rw [hx.numerator, hx.sums, Bin.sum_eq ha hm]
    have ht := (hs k).2
    rw [show n.size+precision n+261 = n.size+261+precision n by omega] at ht
    exact cell_of_bounds (t := n.size+261) (p := precision n) ht
      (hs k).1 (hs' k).1 hw (by unfold queryBits; omega)

private theorem take_occupied (x : Scan d) (t : ℤ) (r : Reply d) (j p : ℕ) :
    (take x t r j p).occupied =
      if x.seen = r.count then x.occupied
      else ⟨j, r.count - x.seen, binWeight j p⟩ :: x.occupied := by
  unfold take
  split <;> simp only [binRun_result]

/-- Only changed counts reach the compact diagnostic list. -/
theorem occupied_fields (ha : Answers s V ask) (hm : IsPeak s a) (p j : ℕ) :
    ∀ r ∈ (scan ask a n p j).occupied,
      r.bin < j ∧ 0 < r.rows ∧ r.rows ≤ n ∧ r.coeff ≤ 2^p := by
  induction j with
  | zero => simp [scan, start]
  | succ j ih =>
    have old (r) (hr : r ∈ (scan ask a n p j).occupied) :=
      And.intro (Nat.lt_succ_of_lt (ih r hr).1) (ih r hr).2
    rw [scan]
    split
    · exact old
    · rw [take_occupied]
      split
      · exact old
      · rename_i hne
        have hs := (scan_agrees ha hm p j).count
        have hc := Bin.count_eq ha hm (j+1)
        rw [hs, hc] at hne ⊢
        intro r hr
        rcases List.mem_cons.mp hr with rfl | h
        · have hmj := Bin.seen_mono (Bin.slot s a) j
          have hlj := Bin.seen_le (Bin.slot s a) (j+1)
          exact ⟨Nat.lt_succ_self j, Nat.sub_pos_of_lt (lt_of_le_of_ne hmj hne),
            (Nat.sub_le _ _).trans hlj, slow_le (edge (j+1)) p⟩
        · exact old r h

end Scan

end KVReads.Halfspace
