module

public import KVReads.Li.Marks.Tariff

/-!
# Which slots can a failed pass reach?

The gap loop stops at an ambiguous comparison. Its successful result
includes a draw count, but its failure result carries no such count.
We trace the same branches here, retaining the final ambiguous slot.
Local work reserves every delivered address, even if an early local
comparison prevents a later one from being called.
-/

@[expose] public section

namespace KVReads.Li.Marks

open SharedMarks ChargedBits ChargedRefinement ChargedDiscovery

variable {m H p d : ℕ} {c : ℚ} {z : Seed m}
  {box : Boxes m H} {cut : Fin m → Fin H → ℝ}

/-- Pairs of request serial and remaining length, in `tryBand` order.
The empty suffix never needs a draw. -/
def trail (ask : ℕ → ℕ → Option ℕ) : ℕ → ℕ → ℕ → List (ℕ × ℕ)
  | 0, s, j => if s = 0 then [] else [(j,s)]
  | b+1, s, j =>
    if s = 0 then [] else
      (j,s) :: match ask j s with
        | none => []
        | some g => if g < s then trail ask b (s-(g+1)) (j+1) else []

theorem trail_bound (ask : ℕ → ℕ → Option ℕ) (b s j : ℕ) (hs : j + s ≤ m) :
    (trail ask b s j).length ≤ b+1 ∧ ∀ a ∈ trail ask b s j, a.1 < m+1 ∧ a.2 ≤ m := by
  induction b generalizing s j with
  | zero =>
    by_cases he : s = 0 <;> simp [trail, he]
    omega
  | succ b ih =>
    by_cases he : s = 0
    · simp [trail, he]
    cases ha : ask j s with
    | none => simp [trail, he, ha]; omega
    | some g =>
      by_cases hg : g < s
      · obtain ⟨hl, hm⟩ := ih (s-(g+1)) (j+1) (by omega)
        simp only [trail, he, ha, hg, ↓reduceIte, List.length_cons, List.forall_mem_cons]
        exact ⟨Nat.succ_le_succ hl, ⟨by omega, by omega⟩, hm⟩
      · simp [trail, he, ha, hg]; omega

theorem trail_length (ask : ℕ → ℕ → Option ℕ) (b pos s j : ℕ) {out : Funded × ℕ}
    (h : tryBand [] ask b pos s j = some out) : (trail ask b s j).length = out.2 := by
  induction b generalizing pos s j out with
  | zero =>
    by_cases he : s = 0
    · simp [tryBand, he] at h
      simp [← h, trail, he]
    cases ha : ask j s with
    | none => simp [tryBand, he, ha] at h
    | some g =>
      by_cases hg : g < s <;> simp [tryBand, he, ha, hg] at h <;> simp [← h, trail, he]
  | succ b ih =>
    rw [tryBand] at h
    by_cases he : s = 0
    · simp [he] at h
      simp [← h, trail, he]
    cases ha : ask j s with
    | none => simp [he, ha] at h
    | some g =>
      by_cases hg : g < s
      · cases ht : tryBand [] ask b (pos+g+1) (s-(g+1)) (j+1) with
        | none => simp [he, ha, hg, ht] at h
        | some rest =>
          simp [he, ha, hg, ht] at h
          simp [trail, he, ha, hg, ← h, ih _ _ _ ht]
      · simp [he, ha, hg] at h
        simp [trail, he, ha, hg, ← h]

def slots (c : ℚ) (x : Bits m) (r : ℕ) := trail (draw c (precision m r) x) m m 0

/-- A local slot can be reached only after the gap program hands its
list to the local loop. -/
def delivered (c : ℚ) (x : Bits m) (r : ℕ) : ℕ :=
  match gaps c (precision m r) x with
  | none => 0
  | some (rows,_) => rows.length

private theorem slots_eq {b r : ℕ} {rows : List (Fin m)} {x : Bits m}
    (hs : gaps c (precision m r) x = some (rows,b)) : (slots c x r).length = b := by
  unfold gaps at hs
  obtain ⟨⟨out,j⟩, h, hr⟩ := Option.bind_eq_some_iff.mp hs
  have he := trail_length _ _ _ _ _ h
  cases out with
  | dense => simp [decode] at hr
  | complete =>
    simp [decode] at hr
    exact he.trans hr.2

theorem reservations (hv : Valid c p cut box) (hz : Coupled c z) (r : ℕ) :
    let k := counts (attempt c box (digits z) r)
    (slots c (digits z) r).length ≤ k.gaps ∧ delivered c (digits z) r ≤ k.rows := by
  have full : (slots c (digits z) r).length ≤ m+1 :=
    (trail_bound _ _ _ _ (m:=m) (by simp)).1
  rcases gaps_spec hv.positive hv.unit hz r with hg | ⟨hg,_⟩
  · rcases attempt_spec hv hz r with ha | ⟨ha,_⟩
    · simp [ha, counts, slots_eq hg, delivered, hg, target_card]
    · have hlen : (chosen c z).length ≤ m := by
        simpa [chosen] using List.length_filter_le (flag c z) (List.finRange m)
      exact ⟨by simpa [ha, counts] using full, by simpa [ha, counts, delivered, hg] using hlen⟩
  · simp [attempt, hg, counts, delivered, full]

/-- The actual meter of the packed comparison at each reached slot,
including a possible ambiguous final comparison. -/
def slotWork (c : ℚ) (x : Bits m) (r : ℕ) (a : ℕ × ℕ) : ℕ :=
  if h : a.1 < m+1 then
    let b := precision m r
    (packedStage (1-c) a.2 b (readPrefix (x.gap ⟨a.1,h⟩) b)).2
  else 0

private theorem sum_le {α : Type} (xs : List α) (f : α → ℕ) (w : ℕ) (h : ∀ a ∈ xs, f a ≤ w) :
    (xs.map f).sum ≤ xs.length * w := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    simp only [List.map_cons, List.sum_cons, List.length_cons, Nat.succ_mul]
    rw [Nat.add_comm]
    exact Nat.add_le_add (ih (fun a ha => h a (List.mem_cons_of_mem _ ha))) (h x List.mem_cons_self)

theorem slots_work (hv : Valid c p cut box) (hd : 4 ≤ d) (hz : Coupled c z) (r : ℕ) :
    let k := counts (attempt c box (digits z) r)
    ((slots c (digits z) r).map (slotWork c (digits z) r)).sum ≤
      k.gaps * (640 * width m H p r ^ d) := by
  apply le_trans _ (Nat.mul_le_mul_right _ (reservations hv hz r).1)
  apply sum_le
  intro a ha
  have hs := (trail_bound _ _ _ _ (m:=m) (by simp)).2 a ha
  rw [slotWork, dite_eq_left hs.1]
  exact packed_draw_bill hv hd hz r ⟨a.1,hs.1⟩ hs.2

/-- Each gap slot consumes a prefix. We also pay the full local prefix
for each delivered address, even after a local failure. -/
def prefixReads (c : ℚ) (x : Bits m) (r : ℕ) :=
  ((slots c x r).length + delivered c x r) * precision m r

/-- This is the same decomposition as `Counts.budget`, now using the
reached gap meter and the actual number of delivered rows. -/
def reachedWork (c : ℚ) (H p d : ℕ) (x : Bits m) (r : ℕ) :=
  let a := width m H p r ^ d
  let g := (slots c x r).length
  let n := delivered c x r
  ((slots c x r).map (slotWork c x r)).sum + (g+n) * (4*(precision m r+1)^3) +
    n * (1+H) * a + 32 * (H+1) * (1+g+n+n*n) * a

theorem reached_le (hv : Valid c p cut box) (hd : 4 ≤ d) (hz : Coupled c z) (r : ℕ) :
    let k := counts (attempt c box (digits z) r)
    prefixReads c (digits z) r ≤ reachedWork c H p d (digits z) r ∧
    reachedWork c H p d (digits z) r ≤ k.budget m H p d r := by
  obtain ⟨hg,hn⟩ := reservations hv hz r
  have hw := slots_work hv hd hz r
  constructor
  · apply le_trans (Nat.mul_le_mul_left _ (prefix_bill hd m H p r).1)
    unfold reachedWork
    dsimp only
    omega
  · unfold reachedWork Counts.budget
    dsimp only
    gcongr

end KVReads.Li.Marks
