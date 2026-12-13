module

public import KVReads.Halfspace.Geometry.Signatures
public import KVReads.Halfspace.Geometry.Writer

/-! Dimension-only bounds for the actual vertex list and child labels. -/

@[expose] public section

namespace KVReads.Halfspace.Geometry

variable {d : ℕ}

theorem tuple_bound (s : ℕ) (hd : d ≤ 128) (len : s ≤ 2^27) :
    (s + 2 * (d+1)) ^ (d+1) ≤ 2^3612 := by
  calc
    _ ≤ (2^28)^(d+1) := Nat.pow_le_pow_left (by omega) _
    _ = 2^(28*(d+1)) := (Nat.pow_mul _ _ _).symm
    _ ≤ _ := Nat.pow_le_pow_right (by decide) (by omega)

theorem vertex_bound (sample : List (Key d)) (hd : d ≤ 128) (len : sample.length ≤ 2^27) :
    (publish sample).vertices.length ≤ 2^3612 :=
  (publish_length sample).trans (tuple_bound _ hd len)

private theorem fanout_constant {v : ℕ} (hd : d ≤ 128) (hv : v ≤ 2^3612) :
    2 * (1 + 2 * v)^d < 2^463000 := by
  have bump (k : ℕ) (h : v ≤ 2^k) : 1 + 2 * v ≤ 2^(2+k) := by
    rw [Nat.pow_add]
    have := Nat.one_le_pow k 2 (by decide)
    omega
  have ha := bump 3612 hv
  calc
    _ ≤ 2 * (2^(2+3612))^d := Nat.mul_le_mul_left _ (Nat.pow_le_pow_left ha _)
    _ = 2^(1 + (2+3612)*d) := by rw [Nat.pow_add 2 1, pow_one, pow_mul]
    _ < _ := Nat.pow_lt_pow_right (by decide) (by omega)

/-- Even splitting every class once fits the fanout allowance. -/
theorem fanout {R : Type} (K : R → Key d) (rows : Finset R) (sample : List (Key d))
    (hd : d ≤ 128) (len : sample.length ≤ 2^27) :
    2 * (rows.image fun i => signature (publish sample) (K i)).card ≤ 2^463000 :=
  (Nat.mul_le_mul_left _ (signature_count K rows _)).trans
    (fanout_constant hd (vertex_bound sample hd len)).le

end KVReads.Halfspace.Geometry
