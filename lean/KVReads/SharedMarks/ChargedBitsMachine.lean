module

public import KVReads.SharedMarks.ChargedBitsReader
public import KVReads.SharedMarks.ChargedBitsPacked
public import KVReads.SharedMarks.ChargedBitsFair

/-! A finite observation of the streaming reader evaluates only integer gap
stages and input bits. A missing answer represents exhaustion of the
available precision stages. Finite observations stabilize almost surely. -/

@[expose] public section

open MeasureTheory Set

namespace KVReads.SharedMarks.ChargedBits

open ChargedDiscovery ChargedRefinement

/-- The endpoints and the empty complement require no random bit. -/
def readGap (q : ℚ) (n m : ℕ) (bit : ℕ → Bool) (fuel : ℕ) : Option ℕ :=
  if m = 0 ∨ q = 0 then some 0 else if q = 1 then some m else
    (refineFrom (packedAnswer q m) bit (2*addressBits n+5) fuel).map Prod.fst

private theorem refine_more {X : Type*} (stage : ℕ → ℤ → Option X) (bit : ℕ → Bool)
    (b : ℕ) (code : ℤ) (f g : ℕ) (hf : f ≤ g) {out : X × ℕ}
    (h : refine stage bit b code f = some out) : refine stage bit b code g = some out := by
  induction f generalizing b code g with
  | zero => simp [refine] at h
  | succ f ih =>
    cases g with
    | zero => omega
    | succ g =>
      cases hs : stage b code with
      | none =>
        simp only [refine,hs] at h ⊢
        exact ih (b+1) (appendBit code (bit b)) g (by omega) h
      | some x => simpa only [refine,hs] using h

theorem ae_readGap {q : ℚ} (h₀ : 0 ≤ q) (h₁ : q ≤ 1) {m n : ℕ} (hm : m ≤ n) :
    ∀ᵐ w ∂intervalLaw 0 1, (w ∈ Ioc (0:ℝ) 1) ∧
      ∃ fuel, ∀ f ≥ fuel, readGap q n m (uniformBit w) f = some (inverse q w m) := by
  have hs : ∀ᵐ w ∂intervalLaw 0 1, w ∈ Ioc (0:ℝ) 1 := by
    have he : intervalLaw 0 1 = volume.restrict (Ioc (0:ℝ) 1) := by
      simp [intervalLaw, ProbabilityTheory.cond, Real.volume_Ioc]
    rw [he]
    exact ae_restrict_mem measurableSet_Ioc
  filter_upwards [gap_refine_correct h₀ h₁ hm, hs] with w hw hs
  refine ⟨hs, ?_⟩
  by_cases hz : m = 0
  · subst m
    have he := Nat.le_zero.mp (inverse_le (q := (q:ℝ)) (by exact_mod_cast h₀)
      (by exact_mod_cast h₁) hs.2 0)
    exact ⟨0,fun _ _ => by simp [readGap,he]⟩
  by_cases hq : q = 0
  · subst q
    exact ⟨0,fun _ _ => by simp [readGap,(inverse_endpoints hs m).2]⟩
  by_cases ho : q = 1
  · subst q
    exact ⟨0,fun _ _ => by simp [readGap,hz,(inverse_endpoints hs m).1]⟩
  obtain ⟨f,r,hr⟩ := hw
  refine ⟨f,fun g hg => ?_⟩
  have he := refine_more (gapStage q m) (uniformBit w) (2*addressBits n+5) _ f g hg hr
  simp only [readGap, hz, hq, ho, or_self, ↓reduceIte, packedAnswer_eq, refineFrom, he,
    Option.map_some]

/-- A bounded-precision draw can request more bits, without inventing an
address and without making subsequent calls. -/
def tryBand (old : List ℕ) (draw : ℕ → ℕ → Option ℕ) :
    ℕ → ℕ → ℕ → ℕ → Option (Funded × ℕ)
  | budget, pos, remaining, serial => do
    if remaining = 0 then return (.complete [], 0)
    let g ← draw serial remaining
    if g < remaining then
      let row := liftRank old (pos+g)
      match budget with
      | 0 => return (.dense [] row, 1)
      | b+1 =>
        let tail ← tryBand old draw b (pos+g+1) (remaining-(g+1)) (serial+1)
        return (tail.1.prepend row, tail.2+1)
    else return (.complete [],1)
termination_by budget => budget

theorem tryBand_eq (n : ℕ) (old : List ℕ) (d : ℕ → ℕ → Option ℕ) (e : ℕ → ℕ → ℕ)
    (hde : ∀ j < n+1, ∀ m ≤ n, d j m = some (e j m)) (b pos m j : ℕ) (hm : j + m ≤ n) :
    tryBand old d b pos m j = some (streamBand old e b pos m j) := by
  induction b generalizing pos m j with
  | zero =>
    by_cases hm0 : m = 0
    · simp [tryBand,streamBand,hm0]
    have he := hde j (by omega) m (by omega)
    by_cases hgap : e j m < m <;> simp [tryBand,streamBand,hm0,he,hgap]
  | succ b ih =>
    by_cases hm0 : m = 0
    · simp [tryBand,streamBand,hm0]
    have he := hde j (by omega) m (by omega)
    by_cases hgap : e j m < m
    · have htail := ih (pos+e j m+1) (m-(e j m+1)) (j+1) (by omega)
      rw [tryBand, streamBand]
      simp [hm0,he,hgap,htail]
    · rw [tryBand, streamBand]
      simp [hm0,he,hgap]

variable {Level State Reply : Type*}

/-- The partial form of the paid reader short-circuits a missing gap or
control response. It returns the same request counter as the total form. -/
def tryRun (n cap : ℕ) (draw : Level → List ℕ → ℕ → ℕ → Option ℕ)
    (ctl : State → Level → List ℕ → Option (Reply × Option State)) :
    List Level → State → List ℕ → Option (Run Level Reply × ℕ)
  | [], _, _ => some (.finished, 0)
  | level :: later, state, old =>
    match tryBand old (draw level old) (cap-old.length) 0 (n-old.length) 0 with
    | none => none
    | some (.dense bought trigger, used) => some (.overrun level old bought trigger, used)
    | some (.complete bought, used) =>
      let paid := old.merge bought (· ≤ ·)
      match ctl state level paid with
      | none => none
      | some (reply, none) => some (.completed level paid reply .finished, used)
      | some (reply, some next) =>
        (tryRun n cap draw ctl later next paid).map fun tail =>
          (.completed level paid reply tail.1, used+tail.2)

theorem tryRun_eq (n cap : ℕ) (d : Level → List ℕ → ℕ → ℕ → Option ℕ)
    (e : Level → List ℕ → ℕ → ℕ → ℕ)
    (hde : ∀ l old j, j < n+1 → ∀ m ≤ n, d l old j m = some (e l old j m))
    (ctl : PaidControl Level State Reply) (levels : List Level) (state : State) (old : List ℕ) :
    tryRun n cap d (fun st l rows => some (ctl st l rows)) levels state old =
      some (runStream n cap e ctl levels state old) := by
  induction levels generalizing state old with
  | nil => rfl
  | cons l ls ih =>
    have he := tryBand_eq n old (d l old) (e l old) (hde l old)
      (cap-old.length) 0 (n-old.length) 0 (by omega)
    rcases hstep : streamBand old (e l old) (cap-old.length) 0 (n-old.length) 0 with ⟨out, used⟩
    cases out with
    | dense bought trigger => simp [tryRun,runStream,he,hstep]
    | complete bought =>
      rcases hc : ctl state l (old.merge bought (· ≤ ·)) with ⟨reply,next⟩
      cases next <;> simp [tryRun,runStream,he,hstep,hc,ih]

end KVReads.SharedMarks.ChargedBits

namespace KVReads.SharedMarks.ChargedSeedCall

open ChargedBits ChargedDiscovery ChargedGrid ChargedLevelArithmetic ChargedReader ChargedRefinement

variable {H State Reply : Type*} [Fintype H]

/-- Finite-fuel execution takes only independent bit streams, the finite
header, and the paid controller. The rational survival operand is exact. -/
def bitRun (p : Parameters H) (n k fuel : ℕ) (bits : Fin (k+1) → Fin (n+1) → ℕ → Bool)
    (ctl : State → Fin (k+1) → List ℕ → Option (Reply × Option State)) (state : State) :
    Option (Run (Fin (k+1)) Reply × ℕ) :=
  tryRun n (addressCap (n+1) (target p k))
    (fun l _ serial m => if hs : serial < n+1 then
      readGap (survival (n+1) (target p k) k l) (n+1) m (bits l ⟨serial,hs⟩) fuel else none)
    ctl (List.finRange (k+1)) state []

noncomputable def seedGapBits (p : Parameters H) (n k : ℕ) (z : Seeds p n k) :
    Fin (k+1) → Fin (n+1) → ℕ → Bool :=
  fun l i => uniformBit (z.1 (cutoffIndex p n k l) i)

/-- Almost surely the finite-bit execution stabilizes to the exact same
funded transcript and request count. The fuel bound only witnesses termination.
The machine stops drawing bits as soon as its integer comparisons certify. -/
theorem ae_bitRun_eq (p : Parameters H) (n k : ℕ) :
    ∀ᵐ z ∂seedMeasure p n k, ∃ bound, ∀ fuel ≥ bound,
      ∀ (ctl : PaidControl (Fin (k+1)) State Reply) (st : State),
        bitRun p n k fuel (seedGapBits p n k z) (fun s j r => some (ctl s j r)) st =
          some (freshRun p k z ctl st) := by
  let q := survival (n+1) (target p k) k
  have hall : ∀ᵐ z ∂seedMeasure p n k, ∀ j (i m : Fin (n+1)),
      let w := z.1 (cutoffIndex p n k j) i
      w ∈ Ioc (0:ℝ) 1 ∧ ∃ f, ∀ g ≥ f,
        readGap (q j) (n+1) m.val (uniformBit w) g = some (inverse (q j) w m.val) := by
    apply ae_all_iff.2
    intro j
    apply ae_all_iff.2
    intro i
    apply ae_all_iff.2
    intro m
    have hq := survival_valid (n+1) (target p k) k j
    exact (evalGap_preserving p n k j i).quasiMeasurePreserving.ae
      (ae_readGap hq.1 hq.2 m.isLt.le)
  filter_upwards [hall] with z hz
  classical
  choose f hf using fun j i m => (hz j i m).2
  let upper := Finset.univ.sup fun t : Fin (k+1) × Fin (n+1) × Fin (n+1) => f t.1 t.2.1 t.2.2
  refine ⟨upper,fun fuel hbound ctl st => ?_⟩
  apply tryRun_eq
  intro j _ serial hs m hm
  let i : Fin (n+1) := ⟨serial,hs⟩
  let a : Fin (n+1) := ⟨m,by omega⟩
  have hmax : f j i a ≤ upper := Finset.le_sup (f := fun t : Fin (k+1) × Fin (n+1) × Fin (n+1) =>
    f t.1 t.2.1 t.2.2) (Finset.mem_univ (j,i,a))
  have hseed := (hz j i a).1
  have hout := hf j i a fuel (hmax.trans hbound)
  dsimp only [i] at hseed
  simpa only [hs, ↓reduceDIte, freshDraw, tapeAt, unitSeed, hseed, ↓reduceIte, seedGapBits] using hout

end KVReads.SharedMarks.ChargedSeedCall
