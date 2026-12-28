import LossRectangles.Box

namespace LossRectangles

def Wins {n : Nat} (stride : Nat) (v : World n) (budget : Nat) (m : Mask n) : Prop :=
  total v.cost m ≤ budget ∧ ∀ x, total v.cost x ≤ budget → key stride v m ≤ key stride v x

def Infeasible {n : Nat} (v : World n) (budget : Nat) : Prop :=
  ∀ m, budget < total v.cost m

abbrev DominatesAt {n : Nat} (stride : Nat) (v : World n) (x m : Mask n) : Prop :=
  total v.cost x ≤ total v.cost m ∧ key stride v x < key stride v m

def Dominates {n : Nat} (stride : Nat) (r : Box n) (x m : Mask n) : Prop :=
  ∀ v, Valid r v → DominatesAt stride v x m

def Possible {n : Nat} (stride : Nat) (r : Box n) (m : Mask n) : Prop :=
  ∃ v, Valid r v ∧ ∃ budget, Wins stride v budget m

theorem wins_own_cost {n stride budget : Nat} {v : World n} {m : Mask n}
    (h : Wins stride v budget m) : Wins stride v (total v.cost m) m :=
  ⟨Nat.le_refl _, fun x hx => h.2 x (Nat.le_trans hx h.1)⟩

theorem wins_unique {n stride budget : Nat} (wide : 2 ^ n ≤ stride) {v : World n}
    {x y : Mask n} (hx : Wins stride v budget x) (hy : Wins stride v budget y) : x = y :=
  key_injective wide (Nat.le_antisymm (hx.2 y hy.1) (hy.2 x hx.1))

theorem favorable_key_difference {n : Nat} (stride : Nat) {r : Box n} {v : World n}
    (h : Valid r v) (m x : Mask n) :
    key stride v x + key stride (favorable r m) m ≤
    key stride (favorable r m) x + key stride v m := by
  have bound := Nat.mul_le_mul_left stride (tilt_differences h.1 m x).1
  simp only [Nat.mul_add] at bound
  simp only [key, favorable]
  omega

theorem adverse_key_difference {n : Nat} (stride : Nat) {r : Box n} {v : World n}
    (h : Valid r v) (m x : Mask n) :
    key stride (adverse r m) x + key stride v m ≤
    key stride v x + key stride (adverse r m) m := by
  have bound := Nat.mul_le_mul_left stride (tilt_differences h.1 m x).2
  simp only [Nat.mul_add] at bound
  simp only [key, adverse]
  omega

/-- One realizable corner is simultaneously the hardest world for every
rival to dominate the distinguished mask. -/
theorem dominates_iff_corner {n stride : Nat} {r : Box n} {x m : Mask n} :
    Dominates stride r x m ↔ DominatesAt stride (favorable r m) x m := by
  constructor
  · intro h
    exact h _ (favorable_valid _ _)
  · rintro ⟨hc, hk⟩ v valid
    have costDiff := (tilt_differences valid.2 m x).1
    change total (tilt r.cost m false) x ≤ total (tilt r.cost m false) m at hc
    have keyDiff := favorable_key_difference stride valid m x
    exact ⟨by omega, by omega⟩

theorem dominates_trans {n stride : Nat} {r : Box n} {x y z : Mask n}
    (xy : Dominates stride r x y) (yz : Dominates stride r y z) : Dominates stride r x z := by
  intro v valid
  exact ⟨Nat.le_trans (xy v valid).1 (yz v valid).1, Nat.lt_trans (xy v valid).2 (yz v valid).2⟩

theorem possible_iff_nondominated {n stride : Nat} {r : Box n} {m : Mask n} :
    Possible stride r m ↔ ∀ x, ¬ Dominates stride r x m := by
  constructor
  · rintro ⟨v, valid, budget, win⟩ x dom
    obtain ⟨hc, hk⟩ := dom v valid
    exact Nat.not_lt_of_ge (win.2 x (Nat.le_trans hc win.1)) hk
  · intro h
    refine ⟨favorable r m, favorable_valid _ _, total (favorable r m).cost m,
      Nat.le_refl _, ?_⟩
    intro x affordable
    exact Nat.le_of_not_lt (fun better => h x (dominates_iff_corner.mpr ⟨affordable, better⟩))

theorem possible_iff_corner_wins {n stride : Nat} {r : Box n} {m : Mask n} :
    Possible stride r m ↔ Wins stride (favorable r m) (total (favorable r m).cost m) m := by
  constructor
  · intro h
    refine ⟨Nat.le_refl _, ?_⟩
    intro x hc
    exact Nat.le_of_not_lt (fun hk =>
      possible_iff_nondominated.mp h x (dominates_iff_corner.mpr ⟨hc, hk⟩))
  · exact fun h => ⟨_, favorable_valid _ _, _, h⟩

/-- At a fixed budget, uniform affordability and the adverse-price,
all-costs-low competition are separately necessary and jointly sufficient. -/
theorem always_wins_iff {n stride budget : Nat} {r : Box n} {m : Mask n} :
    (∀ v, Valid r v → Wins stride v budget m) ↔
    total (ends r.cost true) m ≤ budget ∧ Wins stride (adverse r m) budget m := by
  constructor
  · intro h
    exact ⟨(h _ (endpoint_valid r true)).1, h _ (adverse_valid r m)⟩
  · rintro ⟨fitsHigh, cornerWin⟩ v valid
    refine ⟨Nat.le_trans (total_bounds valid.2 m).2 fitsHigh, ?_⟩
    intro x fits
    have fitsLow := Nat.le_trans (total_bounds valid.2 x).1 fits
    have order := cornerWin.2 x fitsLow
    have diff := adverse_key_difference stride valid m x
    omega

theorem always_infeasible_iff {n budget : Nat} {r : Box n} :
    (∀ v, Valid r v → Infeasible v budget) ↔ Infeasible (endpoint r false) budget := by
  constructor
  · exact fun h => h _ (endpoint_valid r false)
  · intro h v valid m
    exact Nat.lt_of_lt_of_le (h m) (total_bounds valid.2 m).1

end LossRectangles
