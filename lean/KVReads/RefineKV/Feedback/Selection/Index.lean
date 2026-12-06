module

public import KVReads.RefineKV.State
public import Mathlib.Data.Finset.Lattice.Fold
public import Mathlib.Data.List.MinMax
import Mathlib.Tactic

/-! RefineKV scores as planar queries, with a shared page ID across heads. -/

@[expose] public section

namespace KVReads.RefineKV.Feedback.Selection

abbrev Plane := ℝ × ℝ

noncomputable def dot (x u : Plane) : ℝ := x.1 * u.1 + x.2 * u.2

noncomputable def direction (t : Totals ℝ) : Plane :=
  ((t.mass + t.margin)⁻¹, t.mass⁻¹)

theorem dot_direction (x : Plane) (t : Totals ℝ) :
    dot x (direction t) = t.pageRisk x.1 x.2 := by
  simp only [dot, direction, Totals.pageRisk, div_eq_mul_inv]

variable {Head Page : Type*}

/-- The external planar index represents a set of *IDs* at fixed points. Query
may return any maximizing ID. Erasing an ID preserves all other IDs, even
those with the same coordinates. No assumption of geometric general position
or canonical tie order is needed. -/
structure Index [DecidableEq Page] (x : Head → Page → Plane) where
  State : Type
  represents : Head → State → Finset Page → Prop
  empty : State
  insertID : State → Page → Plane → State
  eraseID : State → Page → State
  extreme : State → Plane → Page
  empty_ok : ∀ h, represents h empty ∅
  insert_ok : ∀ {h s A p}, represents h s A → p ∉ A →
    represents h (insertID s p (x h p)) (insert p A)
  erase_ok : ∀ {h s A p}, represents h s A → p ∈ A →
    represents h (eraseID s p) (A.erase p)
  extreme_ok : ∀ {h s A}, represents h s A → A.Nonempty → ∀ u,
    extreme s u ∈ A ∧ ∀ p ∈ A, dot (x h p) u ≤ dot (x h (extreme s u)) u

section Initialization

variable [DecidableEq Page] {x : Head → Page → Plane} (I : Index x)

/-- All heads index precisely the same unopened IDs. -/
def Represents (s : Head → I.State) (A : Finset Page) : Prop :=
  ∀ h, I.represents h (s h) A

def initializeIDs (pages : List Page) (h : Head) : I.State :=
  pages.foldr (fun p s => I.insertID s p (x h p)) I.empty

theorem initializeIDs_exact (pages : List Page) (hp : pages.Nodup) :
    Represents I (initializeIDs I pages) pages.toFinset := by
  intro h
  induction pages with
  | nil => exact I.empty_ok h
  | cons p ps ih =>
    rw [List.toFinset_cons]
    exact I.insert_ok (ih hp.of_cons) (by simpa using (List.nodup_cons.mp hp).1)

def eraseAll (s : Head → I.State) (p : Page) (h : Head) : I.State :=
  I.eraseID (s h) p

theorem eraseAll_exact {s : Head → I.State} {A : Finset Page}
    (hs : Represents I s A) {p : Page} (hp : p ∈ A) :
    Represents I (eraseAll I s p) (A.erase p) :=
  fun h => I.erase_ok (hs h) hp

end Initialization

variable [Fintype Head] [Nonempty Head]

noncomputable def score (x : Head → Page → Plane) (u : Head → Plane) (p : Page) : ℝ :=
  Finset.univ.sup' Finset.univ_nonempty fun h => dot (x h p) (u h)

noncomputable def sharedRisk (x : Head → Page → Plane) (t : Head → Totals ℝ) (p : Page) : ℝ :=
  Finset.univ.sup' Finset.univ_nonempty fun h => (t h).pageRisk (x h p).1 (x h p).2

theorem score_direction (x : Head → Page → Plane) (t : Head → Totals ℝ) :
    score x (direction ∘ t) = sharedRisk x t := by
  funext p
  simp only [score, sharedRisk, Function.comp_apply, dot_direction]

variable [DecidableEq Page] {x : Head → Page → Plane} (I : Index x)

/-- Evaluate the winning dot product once per head. The list reduction below
compares only these cached scores. -/
noncomputable def winners (s : Head → I.State) (u : Head → Plane) : List (Page × ℝ) :=
  Finset.univ.toList.map fun h =>
    let p := I.extreme (s h) (u h)
    (p, dot (x h p) (u h))

omit [Nonempty Head] in
theorem winners_length (s : Head → I.State) (u : Head → Plane) :
    (winners I s u).length = Fintype.card Head := by simp [winners]

theorem argmax_exists (s : Head → I.State) (u : Head → Plane) :
    ((winners I s u).argmax Prod.snd).isSome := by
  rw [Option.isSome_iff_ne_none, ne_eq, List.argmax_eq_none]
  intro he
  have hn := winners_length I s u
  rw [he, List.length_nil] at hn
  exact (Fintype.card_pos (α := Head)).ne' hn.symm

noncomputable def select (s : Head → I.State) (u : Head → Plane) : Page × ℝ :=
  ((winners I s u).argmax Prod.snd).get (argmax_exists I s u)

/-- Maximizing among per-head winners maximizes among shared page scores. The
returned value is the shared score, including when some scores coincide. -/
theorem select_exact {s : Head → I.State} {A : Finset Page}
    (hs : Represents I s A) (hne : A.Nonempty) (u : Head → Plane) :
    let w := select I s u
    w.1 ∈ A ∧ w.2 = score x u w.1 ∧ ∀ p ∈ A, score x u p ≤ w.2 := by
  let w := select I s u
  have hw : w ∈ (winners I s u).argmax Prod.snd := Option.get_mem _
  have hbound (p : Page) (hp : p ∈ A) : score x u p ≤ w.2 := by
    apply Finset.sup'_le
    intro h _
    let q := I.extreme (s h) (u h)
    have hq : (q, dot (x h q) (u h)) ∈ winners I s u :=
      List.mem_map.mpr ⟨h, by simp, rfl⟩
    exact ((I.extreme_ok (hs h) hne (u h)).2 p hp).trans (List.le_of_mem_argmax hq hw)
  obtain ⟨h, _, he⟩ := List.mem_map.mp (List.argmax_mem hw)
  have hm : w.1 ∈ A := by
    rw [← he]
    exact (I.extreme_ok (hs h) hne (u h)).1
  have hlo : w.2 ≤ score x u w.1 := by
    rw [← he]
    exact Finset.le_sup' (fun k => dot (x k (I.extreme (s h) (u h))) (u k)) (Finset.mem_univ h)
  exact ⟨hm, le_antisymm hlo (hbound _ hm), hbound⟩

end KVReads.RefineKV.Feedback.Selection
