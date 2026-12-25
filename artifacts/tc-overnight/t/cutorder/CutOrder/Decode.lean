module

public import CutOrder.Challenge

@[expose] public section

namespace CutOrder

variable {n : Nat} {c : Cache n} {q : Fin n → Bool} {k : Nat}

theorem Cache.idAt_surjective (perm : c.Permutation) (i : Fin n) :
    ∃ j, c.idAt j = i := by
  obtain ⟨j, lt, eq⟩ := List.getElem_of_mem (perm.mem_iff.mpr (List.mem_finRange i))
  refine ⟨⟨j, by simpa using lt⟩, ?_⟩
  simpa [Cache.idAt] using eq

theorem Cache.idAt_injective (perm : c.Permutation) {i j : Fin n}
    (eq : c.idAt i = c.idAt j) : i = j := by
  have unique := perm.nodup_iff.mpr (List.nodup_finRange n)
  have idx (a : Fin n) : c.order.toList.idxOf (c.idAt a) = a.val := by
    simpa [Cache.idAt] using unique.idxOf_getElem a.val (by simp)
  exact Fin.ext (by rw [← idx i, ← idx j, eq])

theorem orient_twice (negative bit : Bool) : orient negative (orient negative bit) = bit := by
  cases negative <;> simp [orient]

/-- Undo orientation and write at the original ID. -/
def Cache.write (c : Cache n) (k : Nat) (out : Vector Bool n) (j : Fin n) : Vector Bool n :=
  let i := c.idAt j
  out.set i.val (orient c.negative[i.val] (decide (j.val < k)))

def Cache.decode (c : Cache n) (k : Nat) : Answer n :=
  ⟨k, (List.finRange n).foldl (c.write k) (Vector.replicate n false)⟩

theorem Cache.write_correct (cut : c.Prefix q k) (out : Vector Bool n) (j i : Fin n) :
    (c.write k out j)[i.val] = if c.idAt j = i then q i else out[i.val] := by
  simp only [write, Vector.getElem_set, Fin.val_inj]
  split
  · next h =>
      subst i
      rw [← cut.2 j]
      exact orient_twice _ _
  · rfl

/-- An ID already correct or still due to be written ends up correct. -/
theorem Cache.fold_correct (cut : c.Prefix q k) (i : Fin n)
    (js : List (Fin n)) (out : Vector Bool n)
    (covered : out[i.val] = q i ∨ ∃ j ∈ js, c.idAt j = i) :
    (js.foldl (c.write k) out)[i.val] = q i := by
  induction js generalizing out with
  | nil => simpa using covered
  | cons j js ih =>
    apply ih
    rw [write_correct cut]
    simp only [List.mem_cons] at covered
    grind

theorem Cache.decode_correct (perm : c.Permutation) (cut : c.Prefix q k) (i : Fin n) :
    (c.decode k).bits[i.val] = q i := by
  obtain ⟨j, eq⟩ := idAt_surjective perm i
  exact fold_correct cut i _ _ (.inr ⟨j, List.mem_finRange j, eq⟩)

end CutOrder
