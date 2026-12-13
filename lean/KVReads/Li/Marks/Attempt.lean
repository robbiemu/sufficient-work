module

public import KVReads.Li.Marks.Local

/-!
# From addressed local comparisons to sparse lists

Only proposed rows reach the local program. Materializing the per-test
subsets scans the proposal list, including when every proposal misses.
Neither the list of all rows nor the full tape occurs in `attempt`.
-/

@[expose] public section

open MeasureTheory Set

namespace KVReads.Li.Marks

open SharedMarks ChargedBits

variable {m H p : ℕ} {c : ℚ} {z : Seed m}
  {box : Boxes m H} {cut : Fin m → Fin H → ℝ}

def collect (rows : List (Fin m)) (answers : List (Fin m × Finset (Fin H))) :
    Report m H :=
  let byTest := List.ofFn fun h : Fin H =>
    ((answers.filter fun t => h ∈ t.2).map Prod.fst).toFinset
  ⟨fun h => byTest[h.val]'(by simp [byTest]), rows.toFinset⟩

/-- Retain the number of gap requests, including any terminal draw. -/
def attempt (c : ℚ) (box : Boxes m H) (x : Bits m) (r : ℕ) :
    Option (Report m H × ℕ) := do
  let (rows, used) ← gaps c (precision m r) x
  let answers ← rows.mapM (row box (precision m r) x)
  return (collect rows answers, used)

noncomputable def target (c : ℚ) (cut : Fin m → Fin H → ℝ) (z : Seed m) : Report m H :=
  collect (chosen c z) ((chosen c z).map (idealRow cut (tape c z)))

noncomputable def bad (c : ℚ) (box : Boxes m H) (r : ℕ) : Set (Seed m) :=
  badGap c m r ∪ badLocal box r

private theorem map_or_fail {α β : Type} (f : α → Option β) (g : α → β) (P : Prop)
    (xs : List α) (h : ∀ i ∈ xs, f i = some (g i) ∨ f i = none ∧ P) :
    xs.mapM f = some (xs.map g) ∨ xs.mapM f = none ∧ P := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    rcases h x List.mem_cons_self with hx | ⟨hx,hp⟩
    · rcases ih (fun i hi => h i (List.mem_cons_of_mem _ hi)) with ht | ⟨ht,hp⟩
      · left; simp [hx, ht]
      · right; exact ⟨by simp [hx, ht], hp⟩
    · right; exact ⟨by simp [hx], hp⟩

theorem attempt_spec (hv : Valid c p cut box) (hz : Coupled c z) (r : ℕ) :
    attempt c box (digits z) r = some (target c cut z, requests c z) ∨
    (attempt c box (digits z) r = none ∧ z ∈ bad c box r) := by
  rcases gaps_spec hv.positive hv.unit hz r with hg | ⟨hg, hb⟩
  · rcases map_or_fail _ _ _ _ (row_spec hv hz r) with hs | ⟨hs,hb⟩
    · left; simp [attempt, hg, hs, target]
    · right; exact ⟨by simp [attempt, hg, hs], Or.inr hb⟩
  · right; exact ⟨by simp [attempt, hg], Or.inl hb⟩

theorem target_card (c : ℚ) (cut : Fin m → Fin H → ℝ) (z : Seed m) :
    (target c cut z).proposals.card = (chosen c z).length :=
  List.toFinset_card_of_nodup (chosen_nodup c z)

theorem target_proposal (hz : Coupled c z) (cut : Fin m → Fin H → ℝ) (i : Fin m) :
    i ∈ (target c cut z).proposals ↔ tape c z i ≤ (c:ℝ) := by
  simpa only [target, collect, List.mem_toFinset] using chosen_mem hz i

private theorem collect_mem (rows : List (Fin m)) (cut : Fin m → Fin H → ℝ)
    (u : Fin m → ℝ) (h : Fin H) (i : Fin m) :
    i ∈ (collect rows (rows.map (idealRow cut u))).ids h ↔ i ∈ rows ∧ u i ≤ cut i h := by
  simp [collect, List.filter_map, Function.comp_def, idealRow]

theorem target_id (hv : Valid c p cut box) (hz : Coupled c z) (h : Fin H) (i : Fin m) :
    i ∈ (target c cut z).ids h ↔ tape c z i ≤ cut i h := by
  rw [target, collect_mem, chosen_mem hz]
  exact and_iff_right_of_imp fun hu => (le_min (hz.tapeUnit i).2 hu).trans (hv.cap i h)

theorem target_subset (c : ℚ) (cut : Fin m → Fin H → ℝ) (z : Seed m) (h : Fin H) :
    (target c cut z).ids h ⊆ (target c cut z).proposals := by
  intro i hi
  exact List.mem_toFinset.mpr ((collect_mem _ _ _ _ i).mp hi).1

/-- The same receipt describes membership for every test on the block. -/
theorem correct_of_target (hv : Valid c p cut box) (hz : Coupled c z) (fee : ℕ)
    (hf : 1 + m * (target c cut z).proposals.card ≤ fee) :
    Correct c cut (tape c z) ⟨target c cut z, fee⟩ :=
  ⟨target_id hv hz, target_proposal hz _, hf, target_subset _ _ _⟩

end KVReads.Li.Marks
