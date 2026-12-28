module

public import CalibrationInformation.Value.Rounding
public import CalibrationInformation.Recovery

/-! A value-only reply has a witnessing optimal mask, hidden from the reader.
The first feasible ceiling and the eventual value fix the scale for rounding.
The least ceiling attaining each rounded count then fixes both losses there. -/

@[expose] public section

namespace CalibrationInformation.Value

open Finset

abbrev Reader := ℚ → Option ℚ

def Serves {Tile : Type*} (d : Table Tile) (read : Reader) : Prop :=
  ∀ budget, match read budget with
  | none => ∀ t, budget < d.second t
  | some quote => ∃ s, Optimal d budget s quote

variable {n : ℕ} {d e : Table (Fin n)} {read : Reader} {budget quote : ℚ}
variable {s t : Finset (Fin n)}

theorem Serves.witness (hr : Serves d read) (h : read budget = some quote) :
    ∃ w, Optimal d budget w quote := by simpa only [h] using hr budget

theorem Serves.read_optimal (hr : Serves d read) (hs : Optimal d budget s quote) :
    read budget = some quote := by
  cases h : read budget with
  | none =>
    have impossible : ∀ t, budget < d.second t := by simpa only [h] using hr budget
    exact False.elim ((impossible s).not_ge hs.feasible)
  | some q =>
    obtain ⟨w, hw⟩ := hr.witness h
    exact congrArg some (le_antisymm ((hw.best s hs.feasible).trans hs.exactPrice.le)
      ((hs.best w hw.feasible).trans hw.exactPrice.le))

/-- The lexicographic minimum at a fixed count is an optimum at its inclusive ceiling. -/
theorem read_at_count_minimum (hd : CountSeparated d) (hr : Serves d read)
    (hs : CountMinimum d s) : read (d.second s) = some (d.first s) := by
  apply hr.read_optimal (s := s)
  refine ⟨le_rfl, rfl, ?_⟩
  intro t ht
  rcases lt_trichotomy t.card s.card with hsmall | heq | hlarge
  · exact (hd t s hsmall).2.le
  · rcases (Table.losses_le_iff _ _ _ _).mp (hs t heq) with h | ⟨_, h⟩
    · exact False.elim (h.not_ge ht)
    · exact h
  · exact False.elim ((hd s t hlarge).1.not_ge ht)

theorem read_none_iff (hd : CountSeparated d) (hr : Serves d read) :
    read budget = none ↔ budget < d.second ∅ := by
  constructor
  · intro h
    have impossible : ∀ t, budget < d.second t := by simpa only [h] using hr budget
    exact impossible ∅
  · intro h
    cases reply : read budget with
    | none => rfl
    | some q =>
      obtain ⟨w, hw⟩ := hr.witness reply
      exact False.elim (h.not_ge (((empty_minimum d).second_le hd
        (show (∅ : Finset (Fin n)).card ≤ w.card by simp)).trans hw.feasible))

theorem read_at_full (hd : CountSeparated d) (hr : Serves d read)
    (hb : d.second univ ≤ budget) : read budget = some (d.first univ) := by
  apply hr.read_optimal (s := univ)
  refine ⟨hb, rfl, ?_⟩
  intro t _
  rcases lt_or_eq_of_le (card_le_card (subset_univ t)) with h | h
  · exact (hd t univ h).2.le
  · rw [eq_of_subset_of_card_le (subset_univ t) h.ge]

private theorem start_le (hd : CountSeparated d) (he : CountSeparated e)
    (rd : Serves d read) (re : Serves e read) : e.second ∅ ≤ d.second ∅ := by
  obtain ⟨w, hw⟩ := re.witness (read_at_count_minimum hd rd (empty_minimum d))
  exact ((empty_minimum e).second_le he
    (show (∅ : Finset (Fin n)).card ≤ w.card by simp)).trans hw.feasible

theorem shared_endpoints (hd : CountSeparated d) (he : CountSeparated e)
    (rd : Serves d read) (re : Serves e read) :
    d.second ∅ = e.second ∅ ∧ d.first ∅ = e.first ∅ ∧ d.first univ = e.first univ := by
  have hb := le_antisymm (start_le he hd re rd) (start_le hd he rd re)
  have start := read_at_count_minimum hd rd (empty_minimum d)
  rw [hb] at start
  exact ⟨hb, Option.some.inj (start.symm.trans (read_at_count_minimum he re (empty_minimum e))),
    Option.some.inj ((read_at_full hd rd (le_max_left _ (e.second univ))).symm.trans
      (read_at_full he re (le_max_right (d.second univ) _)))⟩

/-- The extractable threshold uses only the value function, the endpoint values,
and the desired count. A tie at the ceiling is included. -/
theorem first_count_threshold (hd : CountRecovery d) (hr : Serves d read) (hs : CountMinimum d s) :
    IsLeast {b : ℚ | ∃ q, read b = some q ∧
      (s.card : ℤ) ≤ round ((d.first ∅ - q) / meanGain d)} (d.second s) := by
  refine ⟨⟨d.first s, read_at_count_minimum hd.separated hr hs, (hd.rounds s).ge⟩, ?_⟩
  rintro b ⟨q, hq, hk⟩
  obtain ⟨w, hw⟩ := hr.witness hq
  rw [← hw.exactPrice, hd.rounds] at hk
  exact (hs.second_le hd.separated (by exact_mod_cast hk : s.card ≤ w.card)).trans hw.feasible

theorem common_count_minimum (hd : CountRecovery d) (he : CountRecovery e)
    (rd : Serves d read) (re : Serves e read) (hs : CountMinimum d s)
    (ht : CountMinimum e t) (hcard : s.card = t.card) : d.losses s = e.losses t := by
  obtain ⟨_, hstart, hend⟩ := shared_endpoints hd.separated he.separated rd re
  have hmean : meanGain d = meanGain e := by simp only [meanGain, hstart, hend]
  have first := first_count_threshold hd rd hs
  rw [hstart, hmean, hcard] at first
  have hb := first.unique (first_count_threshold he re ht)
  have reply := read_at_count_minimum hd.separated rd hs
  rw [hb] at reply
  exact Table.losses_ext hb (Option.some.inj (reply.symm.trans (read_at_count_minimum he.separated re ht)))

end CalibrationInformation.Value
