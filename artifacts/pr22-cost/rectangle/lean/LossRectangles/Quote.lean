import LossRectangles.Reply

namespace LossRectangles

/-! A fixed absolute budget. The service returns the minimum first loss alone.
Infeasibility is a distinct reply, including when the minimum price is zero. -/

/-- Erase the mask after solving the all-mask problem. -/
def quote {n : Nat} (v : World n) (budget : Nat) : Option Nat :=
  (reply (2 ^ n) v budget).map (total v.price)

theorem quote_none_iff {n b : Nat} {v : World n} :
    quote v b = none ↔ Infeasible v b := by
  simp [quote, reply_none_iff]

/-- A feasible upper witness and a lower bound on every affordable price. -/
theorem quote_some_iff {n b p : Nat} {v : World n} :
    quote v b = some p ↔
      (∃ x, total v.cost x ≤ b ∧ total v.price x ≤ p) ∧
      (∀ y, total v.cost y ≤ b → p ≤ total v.price y) := by
  unfold quote
  cases h : reply (2 ^ n) v b with
  | none =>
    refine iff_of_false (by simp) ?_
    rintro ⟨⟨x, fits, _⟩, _⟩
    exact Nat.not_lt_of_ge fits (reply_none_iff.mp h x)
  | some m =>
    have win := (reply_some_iff (Nat.le_refl _)).mp h
    have least (y : Mask n) (fits : total v.cost y ≤ b) :
        total v.price m ≤ total v.price y := by
      apply Nat.le_of_not_gt
      intro cheap
      exact Nat.not_lt_of_ge (win.2 y fits) ((key_lt_iff (Nat.le_refl _) v y m).mpr (.inl cheap))
    simp only [Option.map_some, Option.some.injEq]
    constructor
    · rintro rfl
      exact ⟨⟨m, win.1, Nat.le_refl _⟩, least⟩
    · rintro ⟨⟨x, fits, bound⟩, lower⟩
      exact Nat.le_antisymm (Nat.le_trans (least x fits) bound) (lower m win.1)

/-- For a price the global endpoints suffice, even if no mask is forced. -/
theorem uniform_quote_iff {n b : Nat} {r : Box n} {answer : Option Nat} :
    (∀ v, Valid r v → quote v b = answer) ↔
      quote (endpoint r false) b = answer ∧ quote (endpoint r true) b = answer := by
  constructor
  · exact fun h => ⟨h _ (endpoint_valid r false), h _ (endpoint_valid r true)⟩
  rintro ⟨low, high⟩ v valid
  cases answer with
  | none =>
    apply quote_none_iff.mpr
    exact fun x => Nat.lt_of_lt_of_le (quote_none_iff.mp low x) (total_bounds valid.2 x).1
  | some p =>
    obtain ⟨x, fits, bound⟩ := (quote_some_iff.mp high).1
    apply quote_some_iff.mpr
    refine ⟨⟨x, Nat.le_trans (total_bounds valid.2 x).2 fits,
      Nat.le_trans (total_bounds valid.1 x).2 bound⟩, ?_⟩
    intro y affordable
    have fitsLow := Nat.le_trans (total_bounds valid.2 y).1 affordable
    exact Nat.le_trans ((quote_some_iff.mp low).2 y fitsLow) (total_bounds valid.1 y).1

/-- If every mask has some price uncertainty, no feasible quote is forced.
A high-table witness would be affordable and strictly cheaper at the low table. -/
theorem no_constant_price {n b p : Nat} {r : Box n}
    (varies : ∀ x, total (ends r.price false) x < total (ends r.price true) x) :
    ¬ ∀ v, Valid r v → quote v b = some p := by
  intro constant
  obtain ⟨low, high⟩ := uniform_quote_iff.mp constant
  obtain ⟨x, fits, bound⟩ := (quote_some_iff.mp high).1
  have cheap := Nat.lt_of_lt_of_le (varies x) bound
  have fitsLow := Nat.le_trans (total_bounds (ends_admitted r.cost true) x).1 fits
  exact Nat.not_lt_of_ge ((quote_some_iff.mp low).2 x fitsLow) cheap

/-- In particular it suffices that the last tile has positive price width
on both alternatives. The other tiles may have point prices. -/
theorem last_tile_varies {n : Nat} {r : Ranges (n + 1)}
    (openBoth : ∀ bit, (r.2 bit).lo < (r.2 bit).hi) (x : Mask (n + 1)) :
    total (ends r false) x < total (ends r true) x := by
  have prev := (total_bounds (ends_admitted r.1 true) x.1).1
  exact Nat.add_lt_add_of_le_of_lt prev (openBoth x.2)

end LossRectangles
