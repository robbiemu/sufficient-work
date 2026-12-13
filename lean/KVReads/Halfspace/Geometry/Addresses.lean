module

public import KVReads.Halfspace.Geometry.Prices

/-!
# Local address width

Bound even the pessimistic allocation of one scratch slot per local step.
The writer streams rows and reuses the per-row workspace. Addresses for
the external tree and original rows are counted outside this local array.
All powers stay symbolic, including the number of candidate tuples.
-/

@[expose] public section

namespace KVReads.Halfspace.Geometry

private structure Within (n b : ℕ) : Prop where
  le : n ≤ 2^b

private theorem Within.mul {n m b c : ℕ} (hn : Within n b) (hm : Within m c) :
    Within (n*m) (b+c) := ⟨(Nat.mul_le_mul hn.le hm.le).trans_eq (pow_add 2 b c).symm⟩

private theorem Within.pow {n b : ℕ} (hn : Within n b) (k : ℕ) :
    Within (n^k) (b*k) := ⟨(Nat.pow_le_pow_left hn.le k).trans_eq (pow_mul 2 b k).symm⟩

private theorem Within.mono {n b c : ℕ} (hn : Within n b) (h : b ≤ c) : Within n c :=
  ⟨hn.le.trans (Nat.pow_le_pow_right (by decide) h)⟩

private theorem Within.add {n m b c : ℕ} (hn : Within n b) (hm : Within m c) :
    Within (n+m) (max b c + 1) := by
  constructor
  rw [pow_succ, Nat.mul_two]
  exact Nat.add_le_add (hn.mono (le_max_left _ _)).le (hm.mono (le_max_right _ _)).le

private theorem Within.address {n i b c : ℕ} (hn : Within n b) (hi : i ≤ n) (h : b < c) :
    i < 2^c := (hi.trans hn.le).trans_lt (Nat.pow_lt_pow_right (by decide) h)

private theorem unit_bound : Within 1 0 := ⟨le_rfl⟩
private theorem axis_bound : Within 131 8 := ⟨by decide⟩

private theorem events_bound : Within eventCap 500000 := by
  have hs : Within sampleCap 27 := ⟨le_rfl⟩
  have hv : Within vertexCap 3612 := ⟨le_rfl⟩
  have h2 : Within 2 1 := ⟨le_rfl⟩
  have h4 : Within 4 2 := ⟨le_rfl⟩
  have hz : Within 0 0 := ⟨Nat.zero_le _⟩
  have hbase := (unit_bound.add (((unit_bound.add hs).add hv).pow 2)).add (hs.mul hv)
  have hnode := hbase.add (axis_bound.mul (hv.pow 130))
  have hlabel := ((unit_bound.add hv).add (h2.mul hv)).pow 2
  have hsig := (h2.mul hv).add (((unit_bound.add hv).add (h4.mul hv)).pow 2)
  have hwriter := (((hbase.add hz).add ((hv.add unit_bound).pow 2)).add
    ((hv.pow 2).mul (hs.add unit_bound))).add hsig
  unfold eventCap writerEvents signatureEvents nodeEvents labelEvents candidateCap
  exact (((hnode.add hlabel).add hsig).add hwriter).mono (by decide)

private theorem steps_bound : Within eventSteps 4096 := by
  have h4 : Within 4 2 := ⟨le_rfl⟩
  have h32 : Within 32 5 := ⟨le_rfl⟩
  have h64 : Within 64 6 := ⟨le_rfl⟩
  have hf : Within (Nat.factorial 130) (8 * 130) :=
    ⟨(Nat.factorial_le_pow _).trans (((show Within 130 8 from ⟨by decide⟩).pow 130).le)⟩
  have det := (h32.mul (axis_bound.pow 5)).mul ((hf.add unit_bound).pow 2)
  have sq := (h4.mul axis_bound).mul (det.add (axis_bound.pow 3))
  have work := (h64.mul (axis_bound.pow 3)).mul (sq.add (axis_bound.pow 4))
  unfold eventSteps squareSteps determinantSteps
  exact work.mono (by decide)

/-- The explicit million-bit local address field dominates this very
large finite enumeration without evaluating a single giant power. -/
theorem local_address_lt {i : ℕ} (hi : i ≤ eventCap * eventSteps) : i < 2^localBits :=
  (events_bound.mul steps_bound).address (c := localBits) hi (by decide)

end KVReads.Halfspace.Geometry
