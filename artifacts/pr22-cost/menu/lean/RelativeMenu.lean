import RelativeMenu.Endpoints
import RelativeMenu.Switches

namespace RelativeMenu
open LossRectangles

private theorem costBetweenAnchors {n stride : Nat} (wide : 2^n ≤ stride)
    {box : Box n} {xs : List (Mask n)} (cert : OrderedPossible stride box xs)
    {r q m : Mask n} (first : xs.head? = some r) (last : xs.getLast? = some q)
    (hm : m ∈ xs) {v : World n} (hv : Valid box v) :
    total v.cost r ≤ total v.cost m ∧ total v.cost m ≤ total v.cost q := by
  refine ⟨((endpoint_optima wide cert first last hv).1 m).1, ?_⟩
  have pairs := cert.pairwise hv
  obtain ⟨front, rfl⟩ := List.getLast?_eq_some_iff.mp last
  rcases List.mem_append.mp hm with h | h
  · exact Nat.le_of_lt (((List.pairwise_append.mp pairs).2.2 m h q List.mem_cons_self).1)
  · obtain rfl := List.mem_singleton.mp h
    exact Nat.le_refl _

/-- First affordable position, relative to the current two endpoints. -/
def switchIndex {n : Nat} (d : Nat) (cost : Values n) (r q m : Mask n) :=
  firstPosition d (total cost m - total cost r) (total cost q - total cost m)

/-- Check two switch positions per label. Agreement is equivalent to
agreement of every grid reply across all realizations of this box. -/
theorem sameSwitches_iff_uniformMenu {n d stride : Nat} (wide : 2^n ≤ stride) (hd : 0 < d)
    {box : Box n} {xs : List (Mask n)} (cert : OrderedPossible stride box xs)
    {r q : Mask n} (hr : xs.head? = some r) (hq : xs.getLast? = some q) :
    (∀ m ∈ xs, switchIndex d (tilt box.cost m false) r q m =
               switchIndex d (tilt box.cost m true) r q m) ↔
    ∀ j ≤ d, ∀ v, Valid box v → ∀ w, Valid box w →
      menuReply stride (d-j) j v r q = menuReply stride (d-j) j w r q := by
  have normalize (m : Mask n) (hm : m ∈ xs) (b : Bool) (j : Nat) (hj : j ≤ d) :
      fits (d-j) j (tilt box.cost m b) r q m ↔ switchIndex d (tilt box.cost m b) r q m ≤ j := by
    let w : World n := ⟨ends box.price false, tilt box.cost m b⟩
    have hw : Valid box w := ⟨ends_admitted _ _, tilt_admitted _ _ _⟩
    obtain ⟨lo, hi⟩ := costBetweenAnchors wide cert hr hq hm hw
    exact fits_iff_switch hj _ _ _ _ lo hi
  constructor
  · intro same j hj
    have pos : 0 < d-j+j := by omega
    apply (menu_agrees_iff wide pos cert r q).mpr
    intro m hm
    rw [normalize m hm false j hj, normalize m hm true j hj, same m hm]
  · intro uniform m hm
    apply (firstPositions_eq_iff d _ _ _ _).mpr
    intro j hj
    have pos : 0 < d-j+j := by omega
    have eqFits := (menu_agrees_iff wide pos cert r q).mp (uniform j hj) m hm
    rw [normalize m hm false j hj, normalize m hm true j hj] at eqFits
    simpa only [switchIndex, firstPosition_le_iff d j _ _ hj] using eqFits

end RelativeMenu
