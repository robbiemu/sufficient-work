module

public import KVReads.Halfspace.Geometry.Base

/-! Eagerly materialize finite coordinate arrays before publication.
This prevents a stored function from retaining an unevaluated row scan
or an unevaluated determinant. -/

@[expose] public section

namespace KVReads.Halfspace.Geometry

/-- Leave the indexing operation separate from the construction of
the vector. Use `let values := Vector.ofFn v` at the storage site,
then close over the values with `fromVector values`. A helper returning
a function could be eta-expanded and defer the construction. -/
@[noinline] def fromVector {n : ℕ} {α : Type} (v : Vector α n) (i : Fin n) : α :=
  v[i.val]

@[simp] theorem fromVector_ofFn {n : ℕ} {α : Type} (v : Fin n → α) :
    fromVector (Vector.ofFn v) = v := by
  funext i
  simp [fromVector]

end KVReads.Halfspace.Geometry
