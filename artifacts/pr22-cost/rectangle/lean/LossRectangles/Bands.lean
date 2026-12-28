import LossRectangles.Order

namespace LossRectangles

private theorem affordability_of_same_winner {n stride budget : Nat} {r : Box n}
    {xs : List (Mask n)} (cert : OrderedPossible stride r xs)
    {v w : World n} (hv : Valid r v) (hw : Valid r w) {a m : Mask n}
    (va : Wins stride v budget a) (wa : Wins stride w budget a) (hm : m ∈ xs)
    (fits : total v.cost m ≤ budget) : total w.cost m ≤ budget := by
  have ha := (cert.1 a).mpr ⟨v, hv, budget, va⟩
  have both := (cert.pairwise hv).and (cert.pairwise hw)
  rcases pairwise_compare both hm ha with same | ma | am
  · exact same ▸ wa.1
  · exact Nat.le_trans (Nat.le_of_lt ma.2.1) wa.1
  · exact False.elim (Nat.not_lt_of_ge (va.2 m fits) am.1.2)

/-- The same reply means exactly the same affordable part of the common
list, including the empty part when the service is infeasible. -/
theorem replies_agree_iff {n stride budget : Nat} (wide : 2 ^ n ≤ stride)
    {r : Box n} {xs : List (Mask n)} (cert : OrderedPossible stride r xs)
    {v w : World n} (hv : Valid r v) (hw : Valid r w) :
    reply stride v budget = reply stride w budget ↔
    ∀ m ∈ xs, (total v.cost m ≤ budget ↔ total w.cost m ≤ budget) := by
  constructor
  · intro same m hm
    cases ev : reply stride v budget with
    | none =>
      have vi := reply_none_iff.mp ev
      have wi := reply_none_iff.mp (same.symm.trans ev)
      exact iff_of_false (Nat.not_le_of_lt (vi m)) (Nat.not_le_of_lt (wi m))
    | some a =>
      have va := (reply_some_iff wide).mp ev
      have wa := (reply_some_iff wide).mp (same.symm.trans ev)
      exact ⟨affordability_of_same_winner cert hv hw va wa hm,
        affordability_of_same_winner cert hw hv wa va hm⟩
  · intro same
    cases ev : reply stride v budget with
    | none =>
      cases ew : reply stride w budget with
      | none => rfl
      | some b =>
        have wb := (reply_some_iff wide).mp ew
        have hb := (cert.1 b).mpr ⟨w, hw, budget, wb⟩
        exact False.elim (Nat.not_le_of_lt (reply_none_iff.mp ev b) ((same b hb).mpr wb.1))
    | some a =>
      have va := (reply_some_iff wide).mp ev
      have ha := (cert.1 a).mpr ⟨v, hv, budget, va⟩
      have fitsA := (same a ha).mp va.1
      cases ew : reply stride w budget with
      | none => exact False.elim (Nat.not_le_of_lt (reply_none_iff.mp ew a) fitsA)
      | some b =>
        have wb := (reply_some_iff wide).mp ew
        have hb := (cert.1 b).mpr ⟨w, hw, budget, wb⟩
        have fitsB := (same b hb).mpr wb.1
        have both := (cert.pairwise hv).and (cert.pairwise hw)
        rcases pairwise_compare both ha hb with eqn | ab | ba
        · exact congrArg some eqn
        · exact False.elim (Nat.not_lt_of_ge (va.2 b fitsB) ab.1.2)
        · exact False.elim (Nat.not_lt_of_ge (wb.2 a fitsA) ba.2.2)

def InBand {n : Nat} (r : Box n) (m : Mask n) (budget : Nat) : Prop :=
  total (ends r.cost false) m ≤ budget ∧ budget < total (ends r.cost true) m

def Varies {n : Nat} (stride : Nat) (r : Box n) (budget : Nat) : Prop :=
  ∃ v, Valid r v ∧ ∃ w, Valid r w ∧ reply stride v budget ≠ reply stride w budget

/-- All-low and all-high jointly attain every threshold endpoint. -/
theorem extremes_differ_iff_band {n stride budget : Nat} (wide : 2 ^ n ≤ stride)
    {r : Box n} {xs : List (Mask n)} (cert : OrderedPossible stride r xs) :
    reply stride (endpoint r false) budget ≠ reply stride (endpoint r true) budget ↔
      ∃ m ∈ xs, InBand r m budget := by
  have agree := replies_agree_iff (budget := budget) wide cert
    (endpoint_valid r false) (endpoint_valid r true)
  constructor
  · intro diff
    apply Classical.byContradiction
    intro noBand
    apply diff (agree.mpr ?_)
    intro m hm
    have outside : ¬ InBand r m budget := fun h => noBand ⟨m, hm, h⟩
    have bounds := (total_bounds (ends_admitted r.cost true) m).1
    change total (ends r.cost false) m ≤ budget ↔ total (ends r.cost true) m ≤ budget
    unfold InBand at outside
    omega
  · rintro ⟨m, hm, low, high⟩ same
    exact Nat.not_le_of_lt high ((agree.mp same m hm).mp low)

theorem varies_iff_band {n stride budget : Nat} (wide : 2 ^ n ≤ stride)
    {r : Box n} {xs : List (Mask n)} (cert : OrderedPossible stride r xs) :
    Varies stride r budget ↔ ∃ m ∈ xs, InBand r m budget := by
  constructor
  · rintro ⟨v, hv, w, hw, diff⟩
    apply Classical.byContradiction
    intro noBand
    apply diff ((replies_agree_iff wide cert hv hw).mpr ?_)
    intro m hm
    have outside : ¬ InBand r m budget := fun band => noBand ⟨m, hm, band⟩
    obtain ⟨vlo, vhi⟩ := total_bounds hv.2 m
    obtain ⟨wlo, whi⟩ := total_bounds hw.2 m
    unfold InBand at outside
    omega
  · intro band
    exact ⟨_, endpoint_valid r false, _, endpoint_valid r true,
      (extremes_differ_iff_band wide cert).mpr band⟩

end LossRectangles
