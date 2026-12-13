module

public import KVReads.Li.Marks

/-!
# Which rows can reach a comparison?

The gap loop hands exactly the proposed addresses to the local loop,
even on attempts that subsequently fail. Changing every other box
answer leaves every finite observation and its charge unchanged.
These conclusions concern the sampling phase of a block with a fixed
paid cap. They do not restrict visits during maximum search or other
reads for the explicit window.
-/

@[expose] public section

namespace KVReads.Li.Marks

variable {m H p : ℕ} {c : ℚ} {z : Seed m}
  {box other : Boxes m H} {cut : Fin m → Fin H → ℝ}

/-- A complete gap pass enumerates the cap event before any local test
runs. This requires neither success of a local test nor a valid box. -/
theorem gaps_rows (hc : 0 < c) (hc1 : c ≤ 1) (hz : Coupled c z)
    {r used : ℕ} {rows : List (Fin m)}
    (h : gaps c (precision m r) (digits z) = some (rows,used)) :
    ∀ i, i ∈ rows ↔ tape c z i ≤ (c:ℝ) := by
  rcases gaps_spec hc hc1 hz r with hs | ⟨hs,_⟩
  · obtain ⟨rfl,_⟩ := Prod.mk.inj (Option.some.inj (h.symm.trans hs))
    exact chosen_mem hz
  · rw [hs] at h
    contradiction

private theorem compare_rows (x : Bits m) (b : ℕ) (rows : List (Fin m))
    (agree : ∀ i ∈ rows, box b i = other b i) :
    rows.mapM (row box b x) = rows.mapM (row other b x) := by
  induction rows with
  | nil => rfl
  | cons i rows ih =>
    have hrow : row box b x i = row other b x i := by
      simp only [row, compareAt, enclosure, agree i List.mem_cons_self]
      rfl
    rw [List.mapM_cons, List.mapM_cons, hrow, ih (fun j hj => agree j (List.mem_cons_of_mem _ hj))]

/-- Agreement at just this precision on the proposed IDs suffices.
The alternative program is arbitrary on the skipped rows. -/
theorem attempt_local (hc : 0 < c) (hc1 : c ≤ 1) (hz : Coupled c z) (r : ℕ)
    (agree : ∀ i, tape c z i ≤ (c:ℝ) → box (precision m r) i = other (precision m r) i) :
    attempt c box (digits z) r = attempt c other (digits z) r := by
  unfold attempt
  cases h : gaps c (precision m r) (digits z) with
  | none => rfl
  | some v =>
    obtain ⟨rows,used⟩ := v
    have he := compare_rows (digits z) (precision m r) rows
      (fun i hi => agree i ((gaps_rows hc hc1 hz h i).mp hi))
    simp [he]

/-- This includes the charge of an observation that exhausts its fuel
without returning a report. The previous failures are also identical. -/
theorem observe_local (hc : 0 < c) (hc1 : c ≤ 1) (hz : Coupled c z)
    (agree : ∀ b i h, tape c z i ≤ (c:ℝ) → box b i h = other b i h)
    (p d r fuel : ℕ) :
    observe c p d box (digits z) r fuel = observe c p d other (digits z) r fuel := by
  induction fuel generalizing r with
  | zero => rfl
  | succ fuel ih =>
    have he := attempt_local hc hc1 hz r (fun i hi => funext fun h => agree _ i h hi)
    rw [observe, observe, he, ih (r+1)]

/-- The full block receipt depends only on comparison boxes at proposed
row addresses. This equality holds at every finite fuel limit. -/
theorem run_local (hv : Valid c p cut box) (hz : Coupled c z)
    (agree : ∀ b i h, tape c z i ≤ (c:ℝ) → box b i h = other b i h) (d fuel : ℕ) :
    run c p d box (digits z) fuel = run c p d other (digits z) fuel := by
  rw [run, run, observe_local hv.positive hv.unit hz agree]

/-- No proposal means no addresses are delivered, including when the
gap comparison itself is inconclusive. -/
theorem delivered_empty (hc : 0 < c) (hc1 : c ≤ 1) (hz : Coupled c z)
    (skip : ∀ i, (c:ℝ) < tape c z i) (r : ℕ) :
    delivered c (digits z) r = 0 := by
  unfold delivered
  cases h : gaps c (precision m r) (digits z) with
  | none => rfl
  | some v =>
    obtain ⟨rows,used⟩ := v
    have hem : rows = [] := List.eq_nil_iff_forall_not_mem.mpr fun i hi =>
      (skip i).not_ge ((gaps_rows hc hc1 hz h i).mp hi)
    rw [hem]
    rfl

/-- With no proposals the executable reduces to a gap pass and empty
output lists. No local prefix or enclosure is needed. -/
theorem attempt_empty (hc : 0 < c) (hc1 : c ≤ 1) (hz : Coupled c z)
    (skip : ∀ i, (c:ℝ) < tape c z i) (box : Boxes m H) (r : ℕ) :
    attempt c box (digits z) r =
      (gaps c (precision m r) (digits z)).map fun y => (collect [] [], y.2) := by
  have hd := delivered_empty hc hc1 hz skip r
  unfold delivered at hd
  unfold attempt
  cases h : gaps c (precision m r) (digits z) with
  | none => rfl
  | some v =>
    obtain ⟨rows,used⟩ := v
    simp [h] at hd
    subst rows
    simp

theorem run_empty (hv : Valid c p cut box) (hz : Coupled c z)
    (skip : ∀ i, (c:ℝ) < tape c z i) (other : Boxes m H) (d fuel : ℕ) :
    run c p d box (digits z) fuel = run c p d other (digits z) fuel :=
  run_local hv hz (fun _ i _ hi => ((skip i).not_ge hi).elim) d fuel

end KVReads.Li.Marks
