module

public import KVReads.Halfspace.Geometry.Mask
public import KVReads.Halfspace.Geometry.Existence
public import KVReads.Halfspace.Geometry.Addresses
public import KVReads.Halfspace.Geometry.WriterWork

/-!
# Checked geometry for integer halfspace sums

* `Mask.build_valid` and `Mask.Valid.iff` cover removal of common
  coordinates and the exact shift of the inclusive integer threshold.
* `reject_lt_half` and `exists_sample` apply to the actual writer test.
  `charged_writer` prices all attempted intersections and pair tests.
  `signature_binomial` and `fanout` bound the resulting sign classes.
* `charged_support` links the first successful in-cell simplex to the
  query charge. `Checked.accept`, `Checked.reject` and `Checked.mixed`
  apply to the decisions made with that support. Child entries are paid
  by `labelPrice_le`. The recursive composition lives in the tree proof.
-/

@[expose] public section

namespace KVReads.Halfspace.Geometry

variable {R : Type} {d t : ℕ}

private theorem ops_charge {bits events b ops : ℕ} (h : ops ≤ events * eventSteps) :
    bits + ops * (128 * bitWidth b ^ 3) ≤ charge bits events b := by
  rw [charge, eventFee, ← Nat.mul_assoc events]
  exact Nat.add_le_add_left (Nat.mul_le_mul_right _ h) _

private theorem writer_charge {m bits events b ops : ℕ}
    (h : ops ≤ m * events * eventSteps) :
    ops * (128 * bitWidth b ^ 3) ≤ m * charge bits events b := by
  rw [charge, Nat.mul_add, ← Nat.mul_assoc m events, eventFee,
    ← Nat.mul_assoc (m * events)]
  exact (Nat.mul_le_mul_right _ h).trans (Nat.le_add_left _ _)

/-- Both successful and rejected samples receive this charge. No
assumption on the pair test enters the bit-work bound. -/
theorem charged_writer (K : R → Key d) (rows : Finset R) (s : List (Key d))
    (hd : d ≤ 128) (hlen : s.length ≤ 2^27) (hm : 0 < rows.card) (hsize : rows.card ≤ 2^t)
    (hk : ∀ i ∈ rows, ∀ j, (K i j).natAbs ≤ 2^t)
    (hs : ∀ k ∈ s, ∀ j, (k j).natAbs ≤ 2^t) :
    let h := publish s
    let b := writerHeight K rows h
    writerOps d rows.card s.length h.vertices.length (planeSystems s) *
      (128 * bitWidth b ^ 3) ≤ writerPrice K rows s ∧
    writerPrice K rows s ≤ rows.card * (costConstant * (t+1)^costExponent) := by
  intro h b
  refine ⟨?_, writerPrice_le K rows s hd hlen hm hsize hk hs⟩
  simp only [writerPrice, max_eq_right (Nat.succ_le_of_lt hm)]
  exact writer_charge (writer_ops_le hd hm _ _ _)

/-- A successful query support, all candidate operand bounds, and the
operation charge on precisely the tested prefix. The first inequality
exhibits the cell and linear-system arithmetic covered by the tariff.
The tariff also includes setup, full tuple enumeration and local storage. -/
theorem charged_support (s : List (Key d)) (Q : Key d) (T : ℤ) (hd : d ≤ 128)
    (hlen : s.length ≤ 2^27) (hs : ∀ k ∈ s, ∀ j, (k j).natAbs ≤ 2^t)
    (hq : ∀ j, (Q j).natAbs ≤ 2^t) (ht : T.natAbs ≤ 2^t) :
    let h := publish s
    let z := query Q T
    let b := queryHeight h Q T
    Supports h z (support h z) ∧
    (∀ c ∈ candidates (cell h z), SystemWidths b z c) ∧
    (∃ (before : List (Candidate d)) (hit : Candidate d) (after : List (Candidate d)),
      candidates (cell h z) = before ++ hit :: after ∧
      (∀ u ∈ before, simplexTest z u = false) ∧ simplexTest z hit = true ∧
      support h z = (List.ofFn hit.2).toFinset ∧
      headerBits h + (h.sample.length * h.vertices.length * signOps d +
        testedOps (before ++ [hit])) * (128 * bitWidth b ^ 3) ≤ nodePrice h Q T) ∧
    nodePrice h Q T ≤ costConstant * (t+1)^costExponent := by
  intro h z b
  refine ⟨publish_support s Q T, candidate_widths h Q T hd, ?_,
    nodePrice_le s Q T hd hlen hs hq ht⟩
  obtain ⟨before, hit, after, hlist, hm, hh, he, _⟩ := support_trace s Q T
  refine ⟨before, hit, after, hlist, hm, hh, he, ?_⟩
  unfold nodePrice
  exact ops_charge (bits := headerBits h) (b := b) (query_ops_le (h := h) (Q := Q) (T := T) hd hlist)

end KVReads.Halfspace.Geometry
