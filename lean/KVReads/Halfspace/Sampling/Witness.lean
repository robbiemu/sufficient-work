module

public import KVReads.Halfspace.Sampling.Check
public import KVReads.Halfspace.Sampling.Law
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring

/-! A defining list fixes only its own sample slots. This argument splits the
whole tape into the named positions and their complement, then counts the
rectangular miss event in the latter. No independence of vertices is needed. -/

@[expose] public section

namespace KVReads.Halfspace.Sampling

variable {m s D r : ℕ} {V : Type}

theorem miss_nonneg (hr : 0 < r) : 0 ≤ 1 - (1:ℝ)/r := by
  have h : (1:ℝ) ≤ r := by exact_mod_cast hr
  exact sub_nonneg.mpr ((div_le_iff₀ (by positivity)).2 (by simpa))

private theorem chance_miss (hm : 0 < m) (hr : 0 < r)
    (A : Finset (Fin m)) (hA : m / r < A.card) :
    chance (fun i => i ∉ A) ≤ 1 - (1:ℝ)/r := by
  have : Nonempty (Fin m) := ⟨⟨0, hm⟩⟩
  have hmem : chance (fun i => i ∈ A) = (A.card:ℝ) / m := by
    rw [chance, Nat.card_fin, Nat.card_eq_fintype_card, Fintype.card_coe]
  rw [chance_not (fun i => i ∈ A), hmem, sub_le_sub_iff_left,
    div_le_div_iff₀ (by positivity) (by positivity), one_mul]
  exact_mod_cast ((Nat.div_lt_iff_lt_mul hr).mp hA).le

/-- Choose a set A using only positions I. If A contains more than a 1/r
fraction of rows, missing it on the entire tape requires missing it on every
independent position outside I. -/
theorem chance_heavy_miss (hm : 0 < m) (hr : 0 < r) (I : Finset (Fin s))
    (A : Draw m s → Finset (Fin m))
    (hdep : ∀ ω ω', (∀ i ∈ I, ω i = ω' i) → A ω = A ω') :
    chance (fun ω => m / r < (A ω).card ∧ ∀ i, ω i ∉ A ω) ≤
      (1 - (1:ℝ)/r)^(s - I.card) := by
  have : Nonempty (Fin m) := ⟨⟨0, hm⟩⟩
  let e := Equiv.piEquivPiSubtypeProd (fun i => i ∈ I) (fun _ => Fin m)
  rw [chance_equiv e, chance_prod]
  refine Finset.expect_le Finset.univ_nonempty fun x _ => ?_
  let U := {i : Fin s // i ∉ I}
  let a := A (e.symm (x, fun _ => ⟨0, hm⟩))
  have ha (y : U → Fin m) : A (e.symm (x, y)) = a := by
    refine hdep _ _ fun i hi => ?_
    simp [e, Equiv.piEquivPiSubtypeProd, hi]
  by_cases hlarge : m / r < a.card
  · calc
      _ ≤ chance (fun y : U → Fin m => ∀ i, y i ∉ a) := by
        refine chance_mono fun y h i => ?_
        have hi := h.2 i.val
        rw [ha y] at hi
        simpa [e, Equiv.piEquivPiSubtypeProd, i.property] using hi
      _ = chance (fun i => i ∉ a) ^ (s - I.card) := by
        rw [chance_all (fun i => i ∉ a)]
        unfold U
        rw [Fintype.card_subtype_compl, Fintype.card_fin, Fintype.card_coe]
      _ ≤ _ := pow_le_pow_left₀ (chance_nonneg _) (chance_miss hm hr a hlarge) _
  · refine le_trans (b := chance (fun _ : U → Fin m => False)) ?_ ?_
    · exact chance_mono fun y h => hlarge (by rw [← ha y]; exact h.1)
    · rw [chance_false]
      exact pow_nonneg (miss_nonneg hr) _

theorem pair_denominator_pos (hD : 0 < D) : 0 < 2 * (D + 1).choose 2 :=
  Nat.mul_pos (by decide) (Nat.choose_pos (by omega))

private theorem pair_miss (hm : 0 < m) (hr : 0 < r) (intersection : Basis D m → Option V)
    (sep : V → V → Fin m → Bool) (x y : Basis D s) :
    chance (fun ω => m / r < (separators intersection sep ω x y).card ∧
        ∀ i, ω i ∉ separators intersection sep ω x y) ≤
      (1 - (1:ℝ)/r) ^ (s - 2*D) := by
  let I := positions x ∪ positions y
  have hI : I.card ≤ 2*D := (Finset.card_union_le _ _).trans
    ((Nat.add_le_add (positions_card_le _) (positions_card_le _)).trans_eq (two_mul _).symm)
  refine (chance_heavy_miss hm hr I (fun ω => separators intersection sep ω x y) ?_).trans ?_
  · intro ω ω' h
    have hx := realize_eq_of_agree intersection x (ω := ω) (ω' := ω') fun i hi =>
      h i (Finset.mem_union_left _ hi)
    have hy := realize_eq_of_agree intersection y (ω := ω) (ω' := ω') fun i hi =>
      h i (Finset.mem_union_right _ hi)
    unfold separators
    rw [hx, hy]
  · exact pow_le_pow_of_le_one (miss_nonneg hr) (sub_le_self _ (by positivity))
      (Nat.sub_le_sub_left hI _)

theorem basis_pair_card (D s : ℕ) :
    Fintype.card (Basis D s × Basis D s) = (s + 2*D)^(2*D) := by
  simp only [Basis, Fintype.card_prod, Fintype.card_fun, Fintype.card_sum, Fintype.card_fin,
    two_mul D, pow_add]

/-- Union over the two ordered lists of defining slots. They may overlap
or use duplicate rows. Invalid intersections have no separating rows. -/
theorem reject_le (hm : 0 < m) (hD : 0 < D) (s : ℕ) (intersection : Basis D m → Option V)
    (sep : V → V → Fin m → Bool) :
    chance (fun ω : Draw m s => passes intersection sep ω = false) ≤
      ((s + 2*D : ℕ) : ℝ) ^ (2*D) * (1 - 1 / ((2 * (D + 1).choose 2 : ℕ) : ℝ)) ^ (s - 2*D) := by
  let r := 2 * (D+1).choose 2
  let E := fun (p : Basis D s × Basis D s) (ω : Draw m s) =>
    m / r < (separators intersection sep ω p.1 p.2).card ∧
      ∀ i, ω i ∉ separators intersection sep ω p.1 p.2
  have h (ω : Draw m s) (hω : passes intersection sep ω = false) : ∃ p, E p ω := by
    simp only [passes, decide_eq_false_iff_not, not_forall, not_le] at hω
    obtain ⟨x, y, hmiss, hheavy⟩ := hω
    exact ⟨(x, y), hheavy, hmiss⟩
  have hb := chance_union_le _ E h fun p =>
    pair_miss hm (pair_denominator_pos hD) intersection sep p.1 p.2
  rwa [basis_pair_card, Nat.cast_pow] at hb

end KVReads.Halfspace.Sampling
