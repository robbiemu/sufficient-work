module

public import KVReads.Moments.Alternation
public import KVReads.Moments.Alternation.NodalWeights
public import KVReads.Moments.Replication

/-! The alternating Lagrange witness gives two indistinguishable attention histories. -/

@[expose] public section

namespace KVReads.Moments

theorem indistinguishable_pair {r : ℕ} {a b t : ℝ} {E : Type*} [NormedAddCommGroup E]
    [NormedSpace ℝ E] (e : E) (he : ‖e‖ = 1) (ht : 0 ≤ t) (htE : t < bestError r a b) :
    ∃ H : History a b E, (∀ j : Fin (r + 1), H.moment j = 0) ∧
      H.opposite.observe r = H.observe r ∧ 0 < H.scale ∧ t < ‖H.output‖ / H.scale := by
  obtain ⟨c, hc⟩ := (bestError_isLeast r a b).1
  obtain ⟨s, hmono, σ, hσ, halt⟩ := bestError_alternates hc (ht.trans_lt htE)
  let x (i : Fin (r + 2)) : ℝ := s i
  obtain ⟨hnz, hnull, _, hid⟩ := signedNodalWeight_spec x hmono c (bestError r a b) σ hσ halt
  have hmass : 0 < ∑ i, |signedNodalWeight x σ i| * Real.exp (x i) :=
    Finset.sum_pos (fun i _ ↦ mul_pos (abs_pos.mpr (hnz i)) (Real.exp_pos _)) Finset.univ_nonempty
  have hgap : t * (∑ i, |signedNodalWeight x σ i| * Real.exp (x i)) <
      ∑ i, signedNodalWeight x σ i * Real.exp (x i) := by
    rw [hid]
    exact mul_lt_mul_of_pos_right htE hmass
  exact indistinguishable_pair_of_weights e he ht s (signedNodalWeight x σ) hnull hgap

end KVReads.Moments
