module

public import KVReads.Halfspace.Geometry.Sample
public import KVReads.Halfspace.Sampling.Existence

/-! Existence and rejection probability for the geometric writer itself. -/

@[expose] public section

namespace KVReads.Halfspace.Geometry

variable {R : Type} [DecidableEq R] {d : ℕ} (K : R → Key d) (rows : Finset R)

/-- The sampler indexes original row IDs with replacement. Every numbering
of the node gives the same rejection bound for the executed pair test. -/
theorem reject_lt_half (hm : 0 < rows.card) (hd : d ≤ 128) (e : Fin rows.card ≃ rows) :
    Sampling.chance (fun ω : Sampling.Draw rows.card Sampling.sampleSize =>
      ¬PairCheck K rows (publish (drawKeys (fun i => K (e i)) ω))) < 1/2 := by
  let k := fun i => K (e i)
  have h := Sampling.reject_lt_half hm (Nat.succ_pos d) (by omega)
    (intersection k) (separates k)
  refine lt_of_eq_of_lt (Sampling.chance_congr ?_) h
  intro ω
  rw [← pairCheck_reindex K rows e, ← passes_iff_pairCheck]
  simp [k]

/-- A bounded exhaustive search over ID tuples always has a successful
writer input, including when the node consists of repeated keys. -/
theorem exists_sample (hm : 0 < rows.card) (hd : d ≤ 128) :
    ∃ ids : List R, ids.length = 2^27 ∧ (∀ i ∈ ids, i ∈ rows) ∧
      PairCheck K rows (publish (ids.map K)) := by
  apply exists_sample_of_passes K rows rows.equivFin.symm
  exact Sampling.exists_passing hm (Nat.succ_pos d) (by omega) _ _

end KVReads.Halfspace.Geometry
