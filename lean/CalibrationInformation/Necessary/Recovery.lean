module

public import CalibrationInformation.ExactReader
public import CalibrationInformation.Packets

/-! The first affordable size is a minimum over all masks of that size. Positive
prices imply that the minimum increases with size, even if some individual
smaller masks cost more than larger masks. -/

@[expose] public section

namespace CalibrationInformation.Necessary

open Finset

variable {Tile : Type*}

/-- The two hypotheses of the priced part of Lemma 2. -/
structure Tradeoff (d : Table Tile) : Prop where
  price : StrictMono d.second
  gain : ∀ s t : Finset Tile, s.card < t.card → d.first t < d.first s

variable {d e : Table Tile} {read : Reader Tile} {s t : Finset Tile}

private theorem largest {budget quote : ℚ} (h : Optimal d budget s quote) (hd : Tradeoff d)
    (ht : d.second t ≤ budget) : t.card ≤ s.card := by
  apply le_of_not_gt
  intro hlt
  exact (hd.gain s t hlt).not_ge (h.exactPrice.le.trans (h.best t ht))

private theorem minimum_lt_larger (hs : CountMinimum d s) (hd : Tradeoff d)
    (h : s.card < t.card) : d.second s < d.second t := by
  obtain ⟨u, hut, hu⟩ := exists_subset_card_eq h.le
  have hproper : u < t := lt_of_le_of_ne hut (fun heq ↦ h.ne' (heq ▸ hu))
  exact (Prod.Lex.monotone_fst _ _ (hs u hu)).trans_lt (hd.price hproper)

private theorem minimum_le_larger (hs : CountMinimum d s) (hd : Tradeoff d)
    (h : s.card ≤ t.card) : d.second s ≤ d.second t := by
  rcases lt_or_eq_of_le h with hlt | heq
  · exact (minimum_lt_larger hs hd hlt).le
  · exact Prod.Lex.monotone_fst _ _ (hs t heq.symm)

/-- At the first affordable budget the shared quote and returned mask agree
with the count minimum in both tables. -/
private theorem shared_minimum (hd : Tradeoff d) (he : Tradeoff e)
    (rd : Serves d read) (re : Serves e read) (hs : CountMinimum d s) :
    ∃ w, w.card = s.card ∧ d.losses w = d.losses s ∧
      e.losses w = d.losses s ∧ CountMinimum e w := by
  obtain ⟨w, f, hw, wd⟩ := rd.exists_reply (le_rfl : d.second s ≤ d.second s)
  have we := re.reply hw
  have hcard : w.card = s.card := le_antisymm
    (le_of_not_gt fun h ↦ (minimum_lt_larger hs hd h).not_ge wd.feasible)
    (largest wd hd le_rfl)
  have hdw : d.losses w = d.losses s := by
    apply le_antisymm _ (hs w hcard)
    apply (Table.losses_le_iff _ _ _ _).mpr
    obtain hlt | heq := lt_or_eq_of_le wd.feasible
    · exact Or.inl hlt
    · exact Or.inr ⟨heq, wd.exactPrice.le.trans (wd.best s le_rfl)⟩
  have hf : f = d.first s :=
    wd.exactPrice.symm.trans (congrArg (fun p : LossPair ↦ (ofLex p).2) hdw)
  have lower (u : Finset Tile) (hu : u.card = s.card) : d.second s ≤ e.second u := by
    obtain ⟨v, q, hv, ve⟩ := re.exists_reply (le_rfl : e.second u ≤ e.second u)
    have hcount := largest ve he (le_rfl : e.second u ≤ e.second u)
    exact (minimum_le_larger hs hd (hu.ge.trans hcount)).trans (rd.reply hv).feasible
  have hb := le_antisymm we.feasible (lower w hcard)
  refine ⟨w, hcard, hdw, Table.losses_ext hb (we.exactPrice.trans hf), ?_⟩
  intro u hu
  apply (Table.losses_le_iff _ _ _ _).mpr
  rw [hb]
  obtain hlt | heq := lt_or_eq_of_le (lower u (hu.trans hcard))
  · exact Or.inl hlt
  · exact Or.inr ⟨heq, we.exactPrice.le.trans (we.best u heq.ge)⟩

private theorem shared_le (hd : Tradeoff d) (he : Tradeoff e) (rd : Serves d read)
    (re : Serves e read) (hs : CountMinimum d s) (ht : t.card = s.card) :
    d.losses s ≤ e.losses t := by
  obtain ⟨w, hcard, _, hew, hmin⟩ := shared_minimum hd he rd re hs
  rw [← hew]
  exact hmin t (ht.trans hcard.symm)

variable [Fintype Tile] [DecidableEq Tile]

private theorem change_le (hd : Tradeoff d) (he : Tradeoff e)
    (rd : Serves d read) (re : Serves e read) (i : Tile) : e.change i ≤ d.change i := by
  let s := through d.change i
  have hs : CountMinimum d s := fun t ht ↦
    add_le_add le_rfl (through_minimum d.change i t ht.symm)
  have hprev : CountMinimum d (s.erase i) := fun t ht ↦
    add_le_add le_rfl (erase_through_minimum d.change i t ht.symm)
  obtain ⟨w, hcard, hdw, hew, _⟩ := shared_minimum hd he rd re hs
  have hws : w = s := through_unique d.change i w hcard (by simpa [Table.losses] using hdw.le)
  have hend : e.losses s = d.losses s := hws ▸ hew
  have hbefore := shared_le hd he rd re hprev (t := s.erase i) rfl
  have hdiff (v : Table Tile) : v.losses s - v.losses (s.erase i) = v.change i := by
    have hi : i ∈ s := mem_through.mpr le_rfl
    rw [← v.losses_erase_add hi, add_sub_cancel_left]
  rw [← hdiff e, ← hdiff d, hend]
  exact sub_le_sub le_rfl hbefore

/-- A single arbitrary optimal priced witness for every rational budget identifies
both baselines and every labelled change under positive prices and gain separation. -/
theorem priced_identifies (hd : Tradeoff d) (he : Tradeoff e)
    (rd : Serves d read) (re : Serves e read) : d = e := by
  apply Table.ext
  · have h₁ := shared_le hd he rd re (empty_minimum d) (t := ∅) rfl
    have h₂ := shared_le he hd re rd (empty_minimum e) (t := ∅) rfl
    simpa [Table.losses] using le_antisymm h₁ h₂
  · funext i
    exact le_antisymm (change_le he hd re rd i) (change_le hd he rd re i)

end CalibrationInformation.Necessary
