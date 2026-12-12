module

public import KVReads.Halfspace.Tree.Writer
public import KVReads.Halfspace.Geometry.Routing
public import KVReads.Halfspace.Geometry.Mask

/-!
# Per-page coordinate compression

The number of varying coordinates can change at each descent. The
directory carries that width. A label at a different width could only
request descent. The writer proves that every stored label has exactly
the published width and that its pure decisions transfer back to the
original threshold. Both the mask and the accepted keys are materialized
at construction time.
-/

@[expose] public section

namespace KVReads.Halfspace

variable {n d k : ℕ} {K : Fin n → Fin d → ℤ} {rows : Finset (Fin n)}

structure Page (d : ℕ) where
  mask : Geometry.Mask d
  data : Geometry.Header mask.width

abbrev Tag := Σ w, Geometry.Label w

def tag {w : ℕ} (l : Geometry.Label w) : Tag := ⟨w, l⟩

def withTag {A : Type} {w : ℕ} (otherwise : A) (use : Geometry.Label w → A)
    (l : Tag) : A :=
  if e : l.1 = w then use (e ▸ l.2) else otherwise

@[simp] theorem withTag_tag {A : Type} {w : ℕ} (otherwise : A)
    (use : Geometry.Label w → A) (l : Geometry.Label w) :
    withTag otherwise use (tag l) = use l := by simp [withTag, tag]

def navigate (h : Page d) (Q : Fin d → ℤ) (T : ℤ) : Dispatch Tag :=
  let z := Geometry.query (h.mask.project Q) (h.mask.adjust Q T)
  let support := Geometry.support h.data z
  ⟨support.card, withTag .recurse (Geometry.classify support)⟩

theorem navigate_tag (h : Page d) (Q : Fin d → ℤ) (T : ℤ)
    (l : Geometry.Label h.mask.width) :
    (navigate h Q T).act (tag l) =
      Geometry.choose h.data (h.mask.project Q) (h.mask.adjust Q T) l :=
  withTag_tag ..

/-- Geometric evidence for an internal page in its reduced coordinates. -/
structure GeometryPage (K : Fin n → Fin d → ℤ) (rows : Finset (Fin n))
    (groups : Fin k → Finset (Fin n)) (h : Geometry.Header d)
    (tags : Fin k → Geometry.Label d) : Prop
    extends Geometry.Checked K rows groups h tags where
  cap : h.sample.length ≤ 2 ^ 27
  source : ∀ u ∈ h.sample, ∃ i ∈ rows, K i = u

def geometryCheck (K : Fin n → Fin d → ℤ) : LocalCheck n (Page d) Tag :=
  fun _ s parts h tags =>
    h.mask.Valid K s ∧ ∃ labels, tags = (fun c => tag (labels c)) ∧
      GeometryPage (fun i => h.mask.project (K i)) s parts h.data labels

theorem geometry_routes {groups : Fin k → Finset (Fin n)} {h : Page d}
    {tags : Fin k → Tag} (ok : geometryCheck K k rows groups h tags) :
    routingCheck K navigate k rows groups h tags := by
  obtain ⟨valid, labels, rfl, page⟩ := ok
  constructor
  · intro Q T c yes i hi
    simp only [navigate_tag] at yes
    exact (valid.iff Q T i (page.subset c hi)).mp
      (page.toChecked.accept _ _ c yes i hi)
  · intro Q T c no i hi
    simp only [navigate_tag] at no
    apply lt_of_not_ge
    intro ge
    exact (page.toChecked.reject _ _ c no i hi).not_ge
      ((valid.iff Q T i (page.subset c hi)).mpr ge)
  · intro Q T
    simp only [navigate_tag]
    exact page.toChecked.mixed _ _

abbrev GeometryPlan (n d : ℕ) := Plan n (Page d) Tag

theorem Plan.Checked.routes {p : GeometryPlan n d} (ok : p.Checked K (geometryCheck K) rows) :
    p.Checked K (routingCheck K navigate) rows := by
  induction ok with
  | leaf mem constant => exact .leaf mem constant
  | branch split page _ ih => exact .branch split (geometry_routes page) ih

end KVReads.Halfspace
