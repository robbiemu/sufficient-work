module

public import KVReads.Halfspace.Sampling.First
public import KVReads.Halfspace.Sampling.Tape

/-! Exact bounded rejection sampling of one row index from fair bits. -/

@[expose] public section

namespace KVReads.Halfspace.Sampling

variable {m : ℕ}

/-- A word outside the row range is rejected, never reduced modulo m. -/
def cell (m : ℕ) (x : BitVec (Nat.clog 2 m)) : Option (Fin m) :=
  if h : x.toNat < m then some ⟨x.toNat, h⟩ else none

def row (m : ℕ) (t : RowTape m) : Option (Fin m) := firstResult (cell m) t

theorem cell_some_iff (x : BitVec (Nat.clog 2 m)) (i : Fin m) :
    cell m x = some i ↔ x.toNat = i.val := by
  unfold cell
  split
  · simp [Fin.ext_iff]
  · have := i.isLt
    simp
    omega

/-- Exactly one word represents any prescribed valid index. -/
theorem chance_cell_some (i : Fin m) :
    chance (fun x => cell m x = some i) = 1 / (2:ℝ)^(Nat.clog 2 m) := by
  have he : Nat.card {x // cell m x = some i} = 1 := by
    rw [Nat.card_eq_one_iff_unique]
    constructor
    · refine ⟨fun x y => Subtype.ext (BitVec.eq_of_toNat_eq ?_)⟩
      exact ((cell_some_iff _ _).mp x.property).trans ((cell_some_iff _ _).mp y.property).symm
    · refine ⟨BitVec.ofNat _ i.val, (cell_some_iff _ _).mpr ?_⟩
      rw [BitVec.toNat_ofNat, Nat.mod_eq_of_lt (i.isLt.trans_le (Nat.le_pow_clog (by decide) _))]
  rw [chance, he, word_card]
  push_cast
  rfl

theorem chance_cell_fail (hm : 0 < m) : chance (fun x => cell m x = none) ≤ 1/2 := by
  have h (x) : cell m x ≠ none ↔ ∃ i, cell m x = some i := by
    rw [Option.ne_none_iff_isSome, Option.isSome_iff_exists]
  have hgood := chance_partition _ (fun i x => cell m x = some i) h
    (fun _ _ _ hi hj => Option.some.inj (hi.symm.trans hj)) chance_cell_some
  rw [chance_not (fun x => cell m x = none), Fintype.card_fin] at hgood
  have hp : (2:ℝ)^Nat.clog 2 m ≤ (m:ℝ) * 2 := by exact_mod_cast word_space_le hm
  have hhalf : 1/2 ≤ (m:ℝ) * (1 / (2:ℝ)^Nat.clog 2 m) := by
    rw [← mul_div_assoc, mul_one, le_div_iff₀ (by positivity)]
    linarith
  linarith

theorem chance_row_fail (hm : 0 < m) : chance (fun t => row m t = none) ≤ (1/2)^28 := by
  unfold row
  rw [firstResult_fail]
  exact pow_le_pow_left₀ (chance_nonneg _) (chance_cell_fail hm) _

theorem chance_row_uniform (i j : Fin m) :
    chance (fun t => row m t = some i) = chance (fun t => row m t = some j) :=
  firstResult_uniform _ _ _ _ ((chance_cell_some i).trans (chance_cell_some j).symm)

end KVReads.Halfspace.Sampling
