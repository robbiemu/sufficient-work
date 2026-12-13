module

public import KVReads.Halfspace.Geometry.Prices

/-!
# Effective local geometric costs

For a single precision parameter `t`, the two record sizes are linear in
`t+1`. The bit tariff for query setup and each label is cubic in `t+1`.
The writer includes a full pass over all rows for every relevant vertex
pair. These are local costs for the geometric fields of the index.
-/

@[expose] public section

namespace KVReads.Halfspace.Geometry

variable {R : Type} {d t : ℕ}

theorem nodePrice_le (s : List (Key d)) (Q : Key d) (T : ℤ) (hd : d ≤ 128)
    (hlen : s.length ≤ 2^27) (hs : ∀ k ∈ s, ∀ j, (k j).natAbs ≤ 2^t)
    (hq : ∀ j, (Q j).natAbs ≤ 2^t) (ht : T.natAbs ≤ 2^t) :
    nodePrice (publish s) Q T ≤ costConstant * (t+1)^costExponent := by
  have hv := publish_cap s hd hlen
  apply charge_le (headerBits_le s hd hlen hs)
  · exact (nodeEvents_mono hlen hv (querySystems_le Q T hd hv)).trans caps.1
  · exact max_le (headerHeight_le s hd hs)
      ((max_le (keyHeight_le hq) (log_le ht)).trans (source_bound _))

theorem labelPrice_le (s : List (Key d)) (k : Key d) (hd : d ≤ 128)
    (hlen : s.length ≤ 2^27) (hs : ∀ k ∈ s, ∀ j, (k j).natAbs ≤ 2^t) :
    labelPrice (publish s) (signature (publish s) k) ≤ costConstant * (t+1)^costExponent := by
  have hv := publish_cap s hd hlen
  apply charge_le (labelBits_le s k hd hlen hs)
  · exact (labelEvents_mono hv ((label_card_le _ k).trans
      (Nat.mul_le_mul_left _ hv))).trans caps.2.1
  · exact (max_le le_rfl (labelHeight_le _ k)).trans (headerHeight_le s hd hs)

theorem signaturePrice_le (s : List (Key d)) (k : Key d) (hd : d ≤ 128)
    (hlen : s.length ≤ 2^27) (hs : ∀ k ∈ s, ∀ j, (k j).natAbs ≤ 2^t)
    (hk : ∀ j, (k j).natAbs ≤ 2^t) :
    signaturePrice (publish s) k ≤ costConstant * (t+1)^costExponent := by
  apply charge_le (labelBits_le s k hd hlen hs)
  · exact (signatureEvents_mono (publish_cap s hd hlen)).trans caps.2.2.1
  · exact max_le (headerHeight_le s hd hs) ((keyHeight_le hk).trans (source_bound _))

theorem writerPrice_le (K : R → Key d) (rows : Finset R) (s : List (Key d))
    (hd : d ≤ 128) (hlen : s.length ≤ 2^27) (hm : 0 < rows.card) (hsize : rows.card ≤ 2^t)
    (hk : ∀ i ∈ rows, ∀ j, (K i j).natAbs ≤ 2^t)
    (hs : ∀ k ∈ s, ∀ j, (k j).natAbs ≤ 2^t) :
    writerPrice K rows s ≤ rows.card * (costConstant * (t+1)^costExponent) := by
  simp only [writerPrice, max_eq_right (Nat.succ_le_of_lt hm)]
  apply Nat.mul_le_mul_left
  apply charge_le (headerBits_le s hd hlen hs)
  · exact (writerEvents_mono hlen (publish_cap s hd hlen) (planeSystems_le s hd hlen)).trans
      caps.2.2.2
  · exact max_le (headerHeight_le s hd hs) ((max_le (log_le hsize)
      (Finset.sup_le fun i hi => keyHeight_le (hk i hi))).trans (source_bound _))

end KVReads.Halfspace.Geometry
