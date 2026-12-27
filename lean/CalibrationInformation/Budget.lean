module

public import CalibrationInformation.CountSeparation

/-! The first budget admitting a mask of size `k` determines the lexicographic
minimum at that size. Two tables served by the same replies have the same minimum
and an attaining mask in common. The reader may choose any optimal mask at each query. -/

@[expose] public section

namespace CalibrationInformation

variable {Tile : Type*}

abbrev Reader (Tile : Type*) := ℚ → Option (Finset Tile × ℚ)

structure Optimal (d : Table Tile) (budget : ℚ) (s : Finset Tile) (quote : ℚ) : Prop where
  feasible : d.second s ≤ budget
  exactPrice : d.first s = quote
  best : ∀ t, d.second t ≤ budget → quote ≤ d.first t

def Admissible (d : Table Tile) (budget : ℚ) : Option (Finset Tile × ℚ) → Prop
  | none => ∀ t, budget < d.second t
  | some (s, quote) => Optimal d budget s quote

def Serves (d : Table Tile) (read : Reader Tile) : Prop :=
  ∀ budget, Admissible d budget (read budget)

def CountMinimum (d : Table Tile) (s : Finset Tile) : Prop :=
  ∀ t, t.card = s.card → d.losses s ≤ d.losses t

variable {d e : Table Tile} {read : Reader Tile} {budget quote : ℚ} {s t : Finset Tile}

theorem Serves.reply (hr : Serves d read) (h : read budget = some (s, quote)) :
    Optimal d budget s quote := by
  simpa only [h, Admissible] using hr budget

theorem Serves.exists_reply (hr : Serves d read) (hs : d.second s ≤ budget) :
    ∃ w f, read budget = some (w, f) ∧ Optimal d budget w f := by
  cases h : read budget with
  | none =>
    have impossible : ∀ t, budget < d.second t := by simpa only [h, Admissible] using hr budget
    exact False.elim ((impossible s).not_ge hs)
  | some pair =>
    obtain ⟨w, f⟩ := pair
    exact ⟨w, f, rfl, hr.reply h⟩

theorem Optimal.largest_count (h : Optimal d budget s quote) (hd : CountSeparated d)
    (ht : d.second t ≤ budget) : t.card ≤ s.card := by
  apply le_of_not_gt
  intro hsmaller
  exact (hd s t hsmaller).2.not_ge (h.exactPrice.le.trans (h.best t ht))

theorem CountMinimum.second_le (h : CountMinimum d s) (hd : CountSeparated d)
    (ht : s.card ≤ t.card) : d.second s ≤ d.second t := by
  rcases lt_or_eq_of_le ht with hlt | heq
  · exact (hd s t hlt).1.le
  · exact Prod.Lex.monotone_fst _ _ (h t heq.symm)

/-- The same replies identify the first affordable budget at this count. At that budget
the reported first price is the second coordinate of the lexicographic minimum. -/
theorem shared_threshold_witness (hd : CountSeparated d) (he : CountSeparated e)
    (rd : Serves d read) (re : Serves e read) (hs : CountMinimum d s) :
    ∃ w, read (d.second s) = some (w, d.first s) ∧ w.card = s.card ∧
      d.losses w = d.losses s ∧ e.losses w = d.losses s ∧ CountMinimum e w := by
  obtain ⟨w, f, hw, wd⟩ := rd.exists_reply (le_rfl : d.second s ≤ d.second s)
  have we := re.reply hw
  have hcard : w.card = s.card := le_antisymm
    (le_of_not_gt fun h ↦ (hd s w h).1.not_ge wd.feasible)
    (wd.largest_count hd le_rfl)
  have hfirst : d.first w ≤ d.first s := wd.exactPrice.le.trans (wd.best s le_rfl)
  have hdw : d.losses w = d.losses s := by
    apply le_antisymm _ (hs w hcard)
    apply (Table.losses_le_iff _ _ _ _).mpr
    exact (lt_or_eq_of_le wd.feasible).elim Or.inl (fun h ↦ Or.inr ⟨h, hfirst⟩)
  have hf : f = d.first s :=
    wd.exactPrice.symm.trans (congrArg (fun pair : LossPair ↦ (ofLex pair).2) hdw)
  have lower (u : Finset Tile) (hu : u.card = s.card) : d.second s ≤ e.second u := by
    obtain ⟨v, q, hv, ve⟩ := re.exists_reply (le_rfl : e.second u ≤ e.second u)
    have hcount := ve.largest_count he (le_rfl : e.second u ≤ e.second u)
    exact (hs.second_le hd (hu.ge.trans hcount)).trans (rd.reply hv).feasible
  have hb : e.second w = d.second s := le_antisymm we.feasible (lower w hcard)
  refine ⟨w, hf ▸ hw, hcard, hdw, Table.losses_ext hb (we.exactPrice.trans hf), ?_⟩
  intro u hu
  apply (Table.losses_le_iff _ _ _ _).mpr
  rw [hb]
  rcases lt_or_eq_of_le (lower u (hu.trans hcard)) with hlt | heq
  · exact Or.inl hlt
  · exact Or.inr ⟨heq, we.exactPrice.le.trans (we.best u heq.ge)⟩

theorem shared_threshold_le (hd : CountSeparated d) (he : CountSeparated e)
    (rd : Serves d read) (re : Serves e read) (hs : CountMinimum d s) (ht : t.card = s.card) :
    d.losses s ≤ e.losses t := by
  obtain ⟨w, _, hcard, _, hvalue, hw⟩ := shared_threshold_witness hd he rd re hs
  rw [← hvalue]
  exact hw t (ht.trans hcard.symm)

end CalibrationInformation
