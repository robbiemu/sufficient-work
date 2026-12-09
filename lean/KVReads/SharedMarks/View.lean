module

public import Mathlib.Order.Basic

/-! A paid view stores the original mark word at every row whose level is at
most the cutoff for its region. Real uniforms use the identity level map.
Right-endpoint words `u : Fin M` can use the integer level `u.val + 1`. -/

@[expose] public section

namespace KVReads.SharedMarks

variable {Row Region Word Scale Head : Type*} [LinearOrder Scale]

/-- Project one complete tape at a regional envelope. -/
def paidView (level : Word → Scale) (region : Row → Region)
    (tape : Row → Word) (s : Region → Scale) (i : Row) : Option Word :=
  if level (tape i) ≤ s (region i) then some (tape i) else none

/-- The new marks at a raise from `s` to `t`, open below and closed above. -/
def bandView (level : Word → Scale) (region : Row → Region)
    (tape : Row → Word) (s t : Region → Scale) (i : Row) : Option Word :=
  if s (region i) < level (tape i) ∧ level (tape i) ≤ t (region i)
  then some (tape i) else none

/-- Extend the recorded marks while keeping each previously purchased word. -/
def expose (old fresh : Row → Option Word) (i : Row) : Option Word :=
  match old i with
  | some u => some u
  | none => fresh i

variable (level : Word → Scale) (region : Row → Region) (tape : Row → Word)
    (s t : Region → Scale)

theorem paidView_eq_some_iff (i : Row) (u : Word) :
    paidView level region tape s i = some u ↔
      level (tape i) ≤ s (region i) ∧ tape i = u := by
  by_cases h : level (tape i) ≤ s (region i) <;> simp [paidView, h]

theorem paidView_eq_none_iff (i : Row) :
    paidView level region tape s i = none ↔ s (region i) < level (tape i) := by
  by_cases h : level (tape i) ≤ s (region i)
  · simp [paidView, h, not_lt_of_ge h]
  · simp [paidView, h, lt_of_not_ge h]

theorem bandView_eq_some_iff (i : Row) (u : Word) :
    bandView level region tape s t i = some u ↔
      (s (region i) < level (tape i) ∧ level (tape i) ≤ t (region i)) ∧ tape i = u := by
  by_cases h : s (region i) < level (tape i) ∧ level (tape i) ≤ t (region i) <;>
    simp [bandView, h]

/-- A row is charged in this band exactly when it changes from absent to paid. -/
theorem bandView_iff_newly_paid (i : Row) (u : Word) :
    bandView level region tape s t i = some u ↔
      paidView level region tape s i = none ∧ paidView level region tape t i = some u := by
  rw [bandView_eq_some_iff, paidView_eq_none_iff, paidView_eq_some_iff, and_assoc]

/-- Once a row has been charged, it is absent from every subsequent band. -/
theorem bandView_disjoint_of_le (later finalCut : Region → Scale)
    (hle : ∀ g, t g ≤ later g) {i : Row} {u : Word}
    (h : bandView level region tape s t i = some u) :
    bandView level region tape later finalCut i = none := by
  have hpaid := ((bandView_eq_some_iff _ _ _ _ _ _ _).mp h).1.2
  have habsent := not_lt_of_ge (le_trans hpaid (hle (region i)))
  simp [bandView, habsent]

/-- Reading just the new band realizes exactly the full projection at the raised cutoff. -/
theorem expose_paidView (hle : ∀ g, s g ≤ t g) :
    expose (paidView level region tape s) (bandView level region tape s t) =
      paidView level region tape t := by
  funext i
  by_cases h : level (tape i) ≤ s (region i)
  · have ht := le_trans h (hle (region i))
    simp [expose, paidView, h, ht]
  · simp [expose, paidView, bandView, h, lt_of_not_ge h]

/-- Projecting at a smaller envelope only needs the marks present at the larger one. -/
def restrictView (level : Word → Scale) (region : Row → Region)
    (seen : Row → Option Word) (s : Region → Scale) (i : Row) : Option Word :=
  match seen i with
  | some u => if level u ≤ s (region i) then some u else none
  | none => none

theorem restrict_paidView (hle : ∀ g, s g ≤ t g) :
    restrictView level region (paidView level region tape t) s =
      paidView level region tape s := by
  funext i
  by_cases h : level (tape i) ≤ t (region i)
  · simp [restrictView, paidView, h]
  · have hs : ¬ level (tape i) ≤ s (region i) := fun hs => h (le_trans hs (hle _))
    simp [restrictView, paidView, h, hs]

theorem paidView_eq_of_le (other : Row → Word) (hle : ∀ g, s g ≤ t g)
    (heq : paidView level region other t = paidView level region tape t) :
    paidView level region other s = paidView level region tape s := by
  rw [← restrict_paidView level region other s t hle, heq, restrict_paidView _ _ _ _ _ hle]

/-- A realized view fixes each visible word and only puts a lower bound on
each invisible word. No injectivity of the level map is needed. -/
theorem paidView_eq_iff (other : Row → Word) :
    paidView level region other s = paidView level region tape s ↔
      ∀ i, match paidView level region tape s i with
        | some u => other i = u
        | none => s (region i) < level (other i) := by
  constructor
  · intro heq i
    have hi := congrFun heq i
    cases h : paidView level region tape s i with
    | none => exact (paidView_eq_none_iff _ _ _ _ _).mp (hi.trans h)
    | some u => exact ((paidView_eq_some_iff _ _ _ _ _ _).mp (hi.trans h)).2
  · intro h
    funext i
    specialize h i
    cases hi : paidView level region tape s i with
    | none =>
      rw [hi] at h
      exact (paidView_eq_none_iff _ _ _ _ _).mpr h
    | some u =>
      rw [hi] at h
      obtain ⟨hle, hu⟩ := (paidView_eq_some_iff _ _ _ _ _ _).mp hi
      exact (paidView_eq_some_iff _ _ _ _ _ _).mpr ⟨h ▸ hu ▸ hle, h⟩

/-- Compute all head decisions using the one stored word at each paid row. -/
def headMask (level : Word → Scale) (seen : Row → Option Word)
    (cut : Head → Row → Scale) (h : Head) (i : Row) : Bool :=
  match seen i with
  | some u => decide (level u ≤ cut h i)
  | none => false

theorem headMask_paidView (cut : Head → Row → Scale)
    (hbound : ∀ h i, cut h i ≤ s (region i)) :
    headMask level (paidView level region tape s) cut =
      fun h i => decide (level (tape i) ≤ cut h i) := by
  funext h i
  by_cases hi : level (tape i) ≤ s (region i)
  · simp [headMask, paidView, hi]
  · have hmiss : ¬ level (tape i) ≤ cut h i := fun hit => hi (le_trans hit (hbound h i))
    simp [headMask, paidView, hi, hmiss]

end KVReads.SharedMarks
