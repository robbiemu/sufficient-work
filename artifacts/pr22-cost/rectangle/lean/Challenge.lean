import LossRectangles

/-! Restate the service at its deployment stride and challenge the endpoint
tests against the direct all-mask answer. -/
namespace RectangleChallenge

open LossRectangles

variable {n : Nat} (r : Box n) (m : Mask n)

private abbrev query (w : World n) (b : Nat) := reply (2 ^ n) w b

example :
    m ∈ survivors (2 ^ n) r ↔ ∃ w, Valid r w ∧ ∃ b, query w b = some m := by
  simp only [query, reply_some_iff (Nat.le_refl _), survivors_iff_possible, Possible]

example :
    (∃ w, Valid r w ∧ ∃ b, query w b = some m) ↔
      query (favorable r m) (total (favorable r m).cost m) = some m := by
  simp only [query, reply_some_iff (Nat.le_refl _)]
  exact possible_iff_corner_wins

-- State the uniform competing condition in first-loss/unsigned-mask order.
example :
    m ∈ survivors (2 ^ n) r ↔ ¬ ∃ x, ∀ w, Valid r w →
      total w.cost x ≤ total w.cost m ∧
      (total w.price x < total w.price m ∨
        (total w.price x = total w.price m ∧ unsigned x < unsigned m)) := by
  rw [survivors_iff_possible, possible_iff_nondominated]
  simp only [Dominates, DominatesAt, key_lt_iff (Nat.le_refl _), not_exists]

example (b : Nat) :
    (∀ w, Valid r w → query w b = some m) ↔
      total (ends r.cost true) m ≤ b ∧ query (adverse r m) b = some m := by
  simp only [query, reply_some_iff (Nat.le_refl _)]
  exact always_wins_iff

example (b : Nat) :
    (∀ w, Valid r w → query w b = none) ↔ query (endpoint r false) b = none := by
  simp only [query, reply_none_iff]
  exact always_infeasible_iff

example (b : Nat) :
    (∀ w, Valid r w → query w b = some m) ↔
      total (ends r.cost true) m ≤ b ∧
        ¬ ∃ x ∈ survivors (2 ^ n) r, total (ends r.cost false) x ≤ b ∧
          key (2 ^ n) (adverse r m) x < key (2 ^ n) (adverse r m) m := by
  simp only [query, reply_some_iff (Nat.le_refl _), survivors_iff_possible]
  exact always_wins_iff_possible_rivals

example (rows : List (Mask n)) :
    (∀ w, Valid r w → (∀ x, x ∈ rows ↔ ∃ b, query w b = some x) ∧
      rows.Pairwise (fun a b => total w.cost a < total w.cost b)) ↔
    (∀ x, x ∈ rows ↔ x ∈ survivors (2 ^ n) r) ∧ orderPass (2 ^ n) r rows = true := by
  simp only [query, reply_some_iff (Nat.le_refl _)]
  exact common_order_iff_checks (Nat.le_refl _) r rows

example (rows : List (Mask n)) (complete : ∀ x, x ∈ rows ↔ x ∈ survivors (2 ^ n) r)
    (passes : orderPass (2 ^ n) r rows = true) (b : Nat) :
    (∃ v, Valid r v ∧ ∃ w, Valid r w ∧ query v b ≠ query w b) ↔
      ∃ m ∈ rows, total (ends r.cost false) m ≤ b ∧ b < total (ends r.cost true) m := by
  have cert : OrderedPossible (2 ^ n) r rows :=
    (common_order_iff (Nat.le_refl _)).mp
      ((common_order_iff_checks (Nat.le_refl _) r rows).mpr ⟨complete, passes⟩)
  exact varies_iff_band (Nat.le_refl _) cert

-- At budget zero both global endpoints choose bit zero by a first-loss tie.
-- A mixed corner chooses bit one. The common-order hypothesis has content.
private def crossed : Box 1 :=
  ⟨((), fun _ => ⟨0, 2, by decide⟩), ((), fun _ => ⟨0, 0, by decide⟩)⟩

example : (query (endpoint crossed false) 0).map unsigned = some 0 ∧
    (query (endpoint crossed true) 0).map unsigned = some 0 ∧
    (query (favorable crossed ((), true)) 0).map unsigned = some 1 ∧
    orderPass 2 crossed [((), false), ((), true)] = false := by decide

-- The adverse all-costs-low test alone can accept a mask that is unaffordable elsewhere.
private def uncertainCost : Box 1 :=
  ⟨((), fun bit => if bit then ⟨4, 4, by decide⟩ else ⟨0, 0, by decide⟩),
   ((), fun bit => if bit then ⟨0, 0, by decide⟩ else ⟨0, 2, by decide⟩)⟩

example : (query (adverse uncertainCost ((), false)) 0).map unsigned = some 0 ∧
    (query (endpoint uncertainCost true) 0).map unsigned = some 1 ∧
    certain 2 uncertainCost 0 ((), false) = false := by decide

-- An optimum price may be known even when the chosen mask depends on the world.
example (b : Nat) (answer : Option Nat) :
    (∀ w, Valid r w → (query w b).map (total w.price) = answer) ↔
    (query (endpoint r false) b).map (total (endpoint r false).price) = answer ∧
    (query (endpoint r true) b).map (total (endpoint r true).price) = answer :=
  uniform_quote_iff

example (s : Box (n+1)) (b p : Nat) (width : ∀ bit, (s.price.2 bit).lo < (s.price.2 bit).hi) :
    ¬ ∀ w, Valid s w → (query w b).map (total w.price) = some p :=
  no_constant_price (last_tile_varies width)

private def fixedQuote : Box 1 :=
  ⟨((), fun bit => if bit then ⟨2, 2, by decide⟩ else ⟨2, 3, by decide⟩),
   ((), fun _ => ⟨0, 0, by decide⟩)⟩

example : (∀ w, Valid fixedQuote w → quote w 0 = some 2) ∧
    (query (endpoint fixedQuote false) 0).map unsigned = some 0 ∧
    (query (endpoint fixedQuote true) 0).map unsigned = some 1 := by
  refine ⟨uniform_quote_iff.mpr ?_, ?_⟩ <;> decide

-- An empty tiling has a genuine zero quote. It has no final positive-width tile.
example : quote (endpoint (n := 0) ⟨(), ()⟩ true) 0 = some 0 := by decide

end RectangleChallenge
