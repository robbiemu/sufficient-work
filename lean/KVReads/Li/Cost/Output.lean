module

public import KVReads.Li.Cost.Evaluations

/-! # Charging the actual FP32 words

All integer coefficients are in the scaled units of the selected level.
The reductions use the explicit addresses in each answer. -/

@[expose] public section

namespace KVReads.Li.Cost

open Finset
open Halfspace (precision lookup lookup_ofFn)

variable {B m H b : ℕ} [NeZero B] [NeZero m] {db : Cache b B m}
  {Q : Queries H} {f : Policy H} {p : Plan B m H}

theorem scaled_bounds (hp : Ready db Q f p) (h : Fin H) :
    let w := tariffBits B m H b f.bits
    (p.grid h).s ≤ 2^w ∧ ∀ a,
      scaled (scores (source db) Q) p.summary p.grid h a ≤ 2^w := by
  obtain ⟨hs,hk⟩ := grid_bounds hp.sound f b h
  simp only [hp.chosen]
  refine ⟨hs.trans (Nat.pow_le_pow_right (by decide) (by unfold tariffBits; omega)), ?_⟩
  intro a
  rw [scaled, hp.sound.exact]
  apply (Nat.mul_le_mul (Weight.lower_le (deficit_nonneg (scores (source db) Q) h a)
    (precision (B*m))) hk).trans
  rw [← pow_add]
  exact Nat.pow_le_pow_right (by decide) (by unfold precision tariffBits operandBits; omega)

omit [NeZero B] [NeZero m] in
private theorem count_size (R S : Finset (Address B m)) :
    (R.card + S.card).size ≤ (B*m).size + 1 := by
  have hr : R.card ≤ B*m := by simpa [Address] using card_le_univ R
  have hs : S.card ≤ B*m := by simpa [Address] using card_le_univ S
  rw [Nat.size_le, pow_succ]
  have := Nat.lt_size_self (B*m)
  omega

private theorem per_word {n w u : ℕ} (hw : 4096*1024 ≤ w)
    (hn : n + 1 ≤ u) (hb : n.size + 564 ≤ w) :
    (14*n+410) * (n.size+w+564)^2 ≤ 1640 * u * w^degree := by
  have ht : 14*n+410 ≤ 410*u := by omega
  calc
    _ ≤ (410*u) * (2*w)^2 := Nat.mul_le_mul ht (Nat.pow_le_pow_left (by omega) _)
    _ = 1640 * u * w^2 := by ring
    _ ≤ _ := Nat.mul_le_mul_left _ (Nat.pow_le_pow_right (by omega) (by decide))

/-- The summation and rank-search fee stored next to each FP32 word.
The source and coefficient costs are paid separately by weights_paid. -/
theorem reductions_le {z : Seeds B m} {r : Reports B m H}
    (hp : Ready db Q f p) (hr : Matched (scores (source db) Q) p.summary p.grid z r)
    (R : Window B m) (V : Values B m) :
    let w := tariffBits B m H b f.bits
    let u := B + (addresses R).card + 1 + samplingFee r
    reductions (issue (scores (source db) Q) p.summary p.grid R V w r) ≤
      209920 * H * u * w^degree := by
  let w := tariffBits B m H b f.bits
  let u := B + (addresses R).card + 1 + samplingFee r
  let a := issue (scores (source db) Q) p.summary p.grid R V w r
  have he (h : Fin H) (j : Fin 128) :
      (lookup (lookup a h).coordinates j).2 ≤ 1640 * u * w^degree := by
    obtain ⟨hs,ha⟩ := scaled_bounds hp h
    simp only [a, issue, lookup_ofFn]
    apply (Accuracy.integerRun_work _ _ _ _ _ _ _ hs ha).trans
    refine per_word (minimum_tariff ..) ?_ ?_
    · have := (hr.hit_count R h).trans hr.proposal_fee
      unfold u
      omega
    · have := count_size (addresses R) (hits R r h)
      unfold tariffBits operandBits
      omega
  have ht := sum_le_sum (s := univ) (fun h _ => sum_le_sum (s := univ) (fun j _ => he h j))
  simp only [sum_const, card_univ, Fintype.card_fin, smul_eq_mul] at ht
  apply ht.trans
  dsimp only [u, w]
  exact le_of_eq (by ring)

end KVReads.Li.Cost
