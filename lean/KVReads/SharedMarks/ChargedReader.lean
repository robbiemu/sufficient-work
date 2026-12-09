module

public import KVReads.SharedMarks.ChargedRunCost
public import KVReads.SharedMarks.ChargedAccuracySchedule
public import KVReads.SharedMarks.ChargedAccuracyWords
import Mathlib.Data.Rat.Floor

/-!
# The funded controller of the length-scaled reader

The executable controller uses only the retained key addresses, the cached
value addresses and the comparison outcomes delivered by its bit sampler.
The complete tape is used to prove an outcome correspondence.
-/

@[expose] public section

open KVReads.Moments.Parity (FiniteBF16)
open MeasureTheory Set
open scoped unitInterval

namespace KVReads.SharedMarks.ChargedReader

open ChargedAccuracy ChargedDiscovery ChargedGrid ChargedRunCost

structure Parameters (H : Type*) where
  confidence : ℚ
  ratio : ℚ
  lower : H → ℚ
  upper : H → ℚ

def accuracyRadius : ℚ := 1 / 50

def budget {H : Type*} [Fintype H] (p : Parameters H) (k : ℕ) : ℚ :=
  p.confidence / (Fintype.card H * (k + 1 : ℕ))

def target {H : Type*} [Fintype H] (p : Parameters H) (k : ℕ) : ℕ :=
  ⌈8 * (1 + (accuracyRadius ^ 2)⁻¹) * p.ratio / budget p k⌉₊

def height {H : Type*} [Fintype H] (p : Parameters H) (n k : ℕ) (j : Fin (k + 1)) (h : H) : ℚ :=
  p.upper h / cutoff (n + 1) (target p k) (k + 1) j.val

theorem budget_cast {H : Type*} [Fintype H] (p : Parameters H) (k : ℕ) :
    (budget p k : ℝ) = pairBudget H k p.confidence := by
  simp [budget, pairBudget]

theorem target_eq {H : Type*} [Fintype H] (p : Parameters H) (k : ℕ) :
    target p k = targetSize (1 / 50) (pairBudget H k p.confidence) p.ratio := by
  unfold target targetSize
  simp only [← Int.ceil_toNat]
  rw [← Rat.ceil_cast (α := ℝ)]
  congr 2
  simp [accuracyRadius, budget_cast]

theorem height_cast {H : Type*} [Fintype H] (p : Parameters H) (n k : ℕ)
    (j : Fin (k + 1)) (h : H) :
    (height p n k j h : ℝ) = (p.upper h : ℝ) / dyadicCutoff (n + 1) (target p k) k j := by
  simp [height, dyadicCutoff]

structure State (H : Type*) (n : ℕ) where
  active : Finset H
  cachedValues : Finset (Fin n)

structure Reply (H κ : Type*) (n : ℕ) where
  checked : Finset H
  hits : H → Finset (Fin n)
  newValues : Finset (Fin n)
  issued : H → Option (κ → ChargedWords.Word)

def initial {H : Type*} [Fintype H] (n : ℕ) : State H n := ⟨Finset.univ, ∅⟩

def paidFinRows (n : ℕ) (paid : List ℕ) : List (Fin n) :=
  paid.filterMap fun i => if hi : i < n then some ⟨i, hi⟩ else none

theorem paidFinRows_length_le (n : ℕ) (paid : List ℕ) : (paidFinRows n paid).length ≤ paid.length :=
  List.length_filterMap_le ..

def retained (n : ℕ) (paid : List ℕ) : Finset (Fin n) :=
  (paidFinRows n paid).toFinset

@[simp] theorem mem_retained {n : ℕ} (paid : List ℕ) (i : Fin n) :
    i ∈ retained n paid ↔ i.val ∈ paid := by
  simp only [retained, paidFinRows, List.mem_toFinset, List.mem_filterMap]
  constructor
  · rintro ⟨m, hm, h⟩
    by_cases hn : m < n
    · simp [hn] at h
      have he := congrArg Fin.val h
      exact he ▸ hm
    · simp [hn] at h
  · exact fun h => ⟨i.val, h, by simp [i.isLt]⟩

def paidHits {n k : ℕ} {H : Type*} (test : Fin (k + 1) → H → Fin n → Bool)
    (j : Fin (k + 1)) (paid : List ℕ) (h : H) : Finset (Fin n) :=
  (retained n paid).filter fun i => test j h i = true

def accepts {n k : ℕ} {H : Type*} [Fintype H] (p : Parameters H)
    (j : Fin (k + 1)) (h : H) (hits : Finset (Fin n)) : Bool :=
  decide (j = Fin.last k) || earnedRat accuracyRadius (budget p k) (height p n k j h)
    (p.upper h) (n + 1) hits

def control {n k : ℕ} {H κ : Type*} [Fintype H] [DecidableEq H] (p : Parameters H)
    (v : Option (Fin n) → κ → FiniteBF16) (test : Fin (k + 1) → H → Fin n → Bool) :
    PaidControl (Fin (k + 1)) (State H n) (Reply H κ n) :=
  fun state j paid =>
    let hits := paidHits test j paid
    let allNeeded := state.active.biUnion hits
    let bought := allNeeded \ state.cachedValues
    let issued := fun h => if h ∈ state.active ∧ accepts p j h (hits h) = true then
      some (sparseWords (height p n k j h) (hits h) v)
      else none
    let active := state.active.filter fun h => accepts p j h (hits h) = false
    let next := ⟨active, state.cachedValues ∪ bought⟩
    (⟨state.active, fun h => if h ∈ state.active then hits h else ∅, bought, issued⟩,
      if active.Nonempty then some next else none)

/-- Output follows the first issue of a head; the dense pass applies only to
heads whose preceding completed checks did not issue. -/
def output {Level H κ : Type*} {n : ℕ} (dense : H → κ → ChargedWords.Word) (h : H) :
    Run Level (Reply H κ n) → Option (κ → ChargedWords.Word)
  | .finished => none
  | .overrun .. => some (dense h)
  | .completed _ _ reply tail => (reply.issued h).orElse fun _ => output dense h tail

variable {H κ : Type*} [Fintype H] {n k : ℕ}

noncomputable section

def completeTest (p : Parameters H) (w : H → Fin n → ℝ) (u : Fin n → ℝ)
    (j : Fin (k + 1)) (h : H) (i : Fin n) : Bool := by
  classical
  exact decide (u i ≤ w h i / (height p n k j h : ℝ))

@[simp] theorem completeTest_eq (p : Parameters H) (w : H → Fin n → ℝ) (u : Fin n → ℝ)
    (j : Fin (k + 1)) (h : H) (i : Fin n) :
    completeTest p w u j h i = true ↔ u i ≤ w h i / (height p n k j h : ℝ) := by
  classical
  simp only [completeTest, decide_eq_true_eq]

def levelCut (p : Parameters H) (n k : ℕ) (j : Fin (k + 1)) : ℝ :=
  dyadicCutoff (n + 1) (target p k) k j

theorem levelCut_mono (p : Parameters H) (n k : ℕ) : Monotone (levelCut p n k) := by
  intro i j hij
  have hsub : k - j.val ≤ k - i.val := Nat.sub_le_sub_left hij k
  simp only [levelCut, dyadicCutoff, cutoff, Nat.add_sub_cancel, Rat.cast_div, Rat.cast_pow,
    Rat.cast_ofNat, Rat.cast_one]
  exact one_div_le_one_div_of_le (by positivity)
    (pow_le_pow_right₀ (by norm_num) (Nat.add_le_add_left hsub _))

def tapeEnvelope (p : Parameters H) (u : Fin n → ℝ) (j : Fin (k + 1)) (i : ℕ) : Bool :=
  tapeHit u (levelCut p n k j) i

theorem tapeEnvelope_nested (p : Parameters H) (u : Fin n → ℝ) :
    Nested (tapeEnvelope p u) (fun _ => false) (List.finRange (k + 1)) := by
  have hs : (List.finRange (k + 1)).Pairwise (· ≤ ·) := by
    rw [List.pairwise_iff_getElem]
    intro i j hi hj h
    simpa only [List.getElem_finRange, Fin.le_def, Fin.val_cast] using h.le
  suffices ∀ (levels : List (Fin (k + 1))) (prior : ℕ → Bool),
      levels.Pairwise (· ≤ ·) →
      (∀ l ∈ levels, ∀ i, prior i = true → tapeEnvelope p u l i = true) →
      Nested (tapeEnvelope p u) prior levels from this _ _ hs (by simp)
  intro levels
  induction levels with
  | nil => simp [Nested]
  | cons l ls ih =>
    intro prior hsort hprior
    rw [List.pairwise_cons] at hsort
    exact ⟨hprior l (by simp), ih (tapeEnvelope p u l) hsort.2 fun j hj =>
      tapeHit_mono u (levelCut_mono p n k (hsort.1 j hj))⟩

theorem test_below_cut (p : Parameters H) (w : H → Fin n → ℝ)
    (bounds : ∀ h, Envelope (w h) (p.lower h) (p.upper h) (p.ratio : ℝ))
    (j : Fin (k + 1)) (h : H) (i : Fin n) :
    w h i / (height p n k j h : ℝ) ≤ levelCut p n k j := by
  have hB : 0 < (p.upper h : ℝ) := zero_lt_one.trans_le (bounds h).upper_ref
  have ht : 0 < levelCut p n k j := (dyadicCutoff_valid _ _ _ j).1
  rw [height_cast]
  change w h i / ((p.upper h : ℝ) / levelCut p n k j) ≤ _
  apply (div_le_iff₀ (div_pos hB ht)).2
  rw [mul_div_cancel₀ _ ht.ne']
  exact (bounds h).upper_row i

theorem paidHits_exact (p : Parameters H) (w : H → Fin n → ℝ) (u : Fin n → ℝ)
    (bounds : ∀ h, Envelope (w h) (p.lower h) (p.upper h) (p.ratio : ℝ))
    (j : Fin (k + 1)) (h : H) (i : Fin n) :
    i ∈ paidHits (completeTest p w u) j ((List.range' 0 n).filter (tapeEnvelope p u j)) h ↔
      u i ≤ w h i / (height p n k j h : ℝ) := by
  have hm : i.val ∈ List.range' 0 n := List.mem_range'.2 ⟨i.val, i.isLt, by simp⟩
  simp only [paidHits, Finset.mem_filter, mem_retained, List.mem_filter, hm,
    true_and, tapeEnvelope, tapeHit_fin, completeTest_eq]
  exact and_iff_right_of_imp fun hi => hi.trans (test_below_cut p w bounds j h i)

def denseOutput (q : H → Fin n → ℚ) (v : Option (Fin n) → κ → FiniteBF16)
    (h : H) : κ → ChargedWords.Word :=
  ChargedWords.denseWords (extendWeights (q h)) v

variable [DecidableEq H]

/-- This run is the sparse implementation driven by the coupled streaming
responses. Its executable argument is the callback used by the addressed sampler. -/
def coupledRun (p : Parameters H) (v : Option (Fin n) → κ → FiniteBF16)
    (w : H → Fin n → ℝ) (u : Fin n → ℝ) (k : ℕ) :
    Run (Fin (k + 1)) (Reply H κ n) × ℕ :=
  runStream n (addressCap (n + 1) (target p k)) (coupledDraw n (tapeEnvelope p u))
    (control p v (completeTest p w u)) (List.finRange (k + 1)) (initial n) []

theorem coupledRun_eq (p : Parameters H) (v : Option (Fin n) → κ → FiniteBF16)
    (w : H → Fin n → ℝ) (u : Fin n → ℝ) (k : ℕ) :
    (coupledRun p v w u k).1 =
      runFull n (addressCap (n + 1) (target p k)) (tapeEnvelope p u)
        (control p v (completeTest p w u)) (List.finRange (k + 1)) (initial n) (fun _ => false) := by
  simpa only [coupledRun, List.filter_false] using
    stream_run_eq n (addressCap (n + 1) (target p k)) (tapeEnvelope p u)
      (control p v (completeTest p w u)) (List.finRange (k + 1)) (initial n) (fun _ => false)
      (tapeEnvelope_nested p u)

/-- The observable checks at every completed band. Heads already frozen
are absent, and an unfinished band contributes no check. -/
def AllChecked {Level : Type*} (P : Level → Reply H κ n → Prop) :
    Run Level (Reply H κ n) → Prop
  | .finished | .overrun .. => True
  | .completed j _ reply tail => P j reply ∧ AllChecked P tail

private theorem full_checked_exact (p : Parameters H) (v : Option (Fin n) → κ → FiniteBF16)
    (w : H → Fin n → ℝ) (u : Fin n → ℝ)
    (bounds : ∀ h, Envelope (w h) (p.lower h) (p.upper h) (p.ratio : ℝ))
    (levels : List (Fin (k+1))) (state : State H n) (prior : ℕ → Bool) :
    AllChecked (fun j reply => ∀ h ∈ reply.checked, ∀ i,
      i ∈ reply.hits h ↔ u i ≤ w h i / (height p n k j h : ℝ))
      (runFull n (addressCap (n + 1) (target p k)) (tapeEnvelope p u)
        (control p v (completeTest p w u)) levels state prior) := by
  induction levels generalizing state prior with
  | nil => trivial
  | cons j levels ih =>
    simp only [runFull]
    split
    · trivial
    · refine ⟨?_, ?_⟩
      · intro h hh i
        have ha : h ∈ state.active := hh
        simpa only [control, ite_eq_left ha] using paidHits_exact p w u bounds j h i
      · split
        · trivial
        · apply ih

theorem coupled_checked_exact (p : Parameters H) (v : Option (Fin n) → κ → FiniteBF16)
    (w : H → Fin n → ℝ) (u : Fin n → ℝ) (k : ℕ)
    (bounds : ∀ h, Envelope (w h) (p.lower h) (p.upper h) (p.ratio : ℝ)) :
    AllChecked (fun j reply => ∀ h ∈ reply.checked, ∀ i,
      i ∈ reply.hits h ↔ u i ≤ w h i / (height p n k j h : ℝ)) (coupledRun p v w u k).1 := by
  rw [coupledRun_eq]
  exact full_checked_exact p v w u bounds _ _ _

variable [Fintype κ]

def wordAccurate (w : H → Fin n → ℝ) (v : Option (Fin n) → κ → FiniteBF16)
    (h : H) (word : κ → ChargedWords.Word) : Prop :=
  ‖ChargedWords.decoded word - mean (w h) (ChargedWords.values v none)
      (fun i => ChargedWords.values v (some i))‖ ≤
    rms (w h) (ChargedWords.values v none) (fun i => ChargedWords.values v (some i)) / 20

/-- In any funded suffix that still contains its terminal level, every active
head returns one word. The per-pair event controls the actual returned word. -/
private theorem full_output (p : Parameters H) (v : Option (Fin n) → κ → FiniteBF16)
    (w : H → Fin n → ℝ) (u : Fin n → ℝ) (q : H → Fin n → ℚ)
    (bounds : ∀ h, Envelope (w h) (p.lower h) (p.upper h) (p.ratio : ℝ))
    (happrox : ∀ h i, |(q h i : ℝ) - w h i| ≤ (p.lower h : ℝ) / 1024)
    (levels : List (Fin (k + 1))) (state : State H n) (prior : ℕ → Bool)
    (hlast : Fin.last k ∈ levels) (h : H) (ha : h ∈ state.active) :
    ∃ word, output (denseOutput q v) h
        (runFull n (addressCap (n + 1) (target p k)) (tapeEnvelope p u)
          (control p v (completeTest p w u)) levels state prior) = some word ∧
      (u ∉ plannedFailure (Fin.last k) (1/50) (budget p k : ℝ)
          (fun h' => (p.upper h' : ℝ)) (levelCut p n k) w (ChargedWords.values v none)
          (fun i => ChargedWords.values v (some i)) →
        wordAccurate w v h word) := by
  induction levels generalizing state prior with
  | nil => simp at hlast
  | cons j later ih =>
    simp only [runFull]
    split
    · exact ⟨denseOutput q v h, rfl, fun _ => dense_word_of_approx _ _ _ _
        (bounds h).lower_pos (bounds h).lower_row (happrox h)⟩
    · let hits := paidHits (completeTest p w u) j ((List.range' 0 n).filter (tapeEnvelope p u j))
      have hhits (i : Fin n) := paidHits_exact p w u bounds j h i
      have haccept : accepts p j h (hits h) = true ↔
          j = Fin.last k ∨ earned (1/50) (budget p k : ℝ) (height p n k j h : ℝ)
            (p.upper h) (w h) u := by
        simpa only [accepts, Bool.or_eq_true, decide_eq_true_eq, Fintype.card_fin, accuracyRadius,
          Rat.cast_div, Rat.cast_one, Rat.cast_ofNat] using
          or_congr (Iff.rfl (a := j = Fin.last k))
            (earnedRat_iff accuracyRadius (budget p k) (height p n k j h) (p.upper h)
              (hits h) (w h) u hhits)
      cases hgate : accepts p j h (hits h) with
      | true =>
        refine ⟨sparseWords (height p n k j h) (hits h) v, ?_, ?_⟩
        · have hg' : accepts p j h
              (paidHits (completeTest p w u) j ((List.range' 0 n).filter (tapeEnvelope p u j)) h)
              = true := hgate
          simp [control, output, ha, hg', hits]
        · intro hgood
          apply sparse_word_of_good _ _ _ _ _
            (fun i => (bounds h).lower_pos.trans_le ((bounds h).lower_row i)) hhits
          intro hbad
          apply hgood
          refine ⟨h, j, ?_⟩
          have hg := haccept.mp hgate
          rw [height_cast] at hg hbad
          exact ⟨hg, hbad⟩
      | false =>
        let active := state.active.filter fun h' => accepts p j h' (hits h') = false
        let bought := state.active.biUnion hits \ state.cachedValues
        let next : State H n := ⟨active, state.cachedValues ∪ bought⟩
        have hn : h ∈ next.active := Finset.mem_filter.mpr ⟨ha, hgate⟩
        have hj : j ≠ Fin.last k := by
          intro heq
          simp [accepts, heq] at hgate
        have hrest : Fin.last k ∈ later := by
          exact (List.mem_cons.mp hlast).resolve_left (Ne.symm hj)
        rcases ih next (tapeEnvelope p u j) hrest hn with ⟨word, hout, hg⟩
        have hnonempty : active.Nonempty := ⟨h, hn⟩
        let paid := (List.range' 0 n).filter (tapeEnvelope p u j)
        have hg' : accepts p j h (paidHits (completeTest p w u) j paid h) = false := hgate
        have hnonempty' : (state.active.filter fun h' =>
            accepts p j h' (paidHits (completeTest p w u) j paid h') = false).Nonempty := hnonempty
        have hno : ((control p v (completeTest p w u)) state j paid).1.issued h = none := by
          simp [control, hg']
        have hnext : ((control p v (completeTest p w u)) state j paid).2 = some next := by
          simp only [control, ite_eq_left hnonempty']
          rfl
        refine ⟨word, ?_, hg⟩
        rw [output, hno, hnext]
        exact hout

def callOutput (p : Parameters H) (v : Option (Fin n) → κ → FiniteBF16)
    (w : H → Fin n → ℝ) (q : H → Fin n → ℚ)
    (u : Fin n → ℝ) (k : ℕ) (h : H) : Option (κ → ChargedWords.Word) :=
  if n + 1 < target p k then some (denseOutput q v h)
  else output (denseOutput q v) h (coupledRun p v w u k).1

theorem callOutput_exists (p : Parameters H) (v : Option (Fin n) → κ → FiniteBF16)
    (w : H → Fin n → ℝ) (q : H → Fin n → ℚ) (u : Fin n → ℝ) (k : ℕ) (h : H)
    (bounds : ∀ h, Envelope (w h) (p.lower h) (p.upper h) (p.ratio : ℝ))
    (happrox : ∀ h i, |(q h i : ℝ) - w h i| ≤ (p.lower h : ℝ) / 1024) :
    ∃ word, callOutput p v w q u k h = some word := by
  by_cases hn : n + 1 < target p k
  · exact ⟨_, ite_eq_left hn⟩
  · rw [callOutput, ite_eq_right hn, coupledRun_eq]
    obtain ⟨word, heq, _⟩ := full_output p v w u q bounds happrox _ (initial n) (fun _ => false)
      (List.mem_finRange (Fin.last k)) h (Finset.mem_univ h)
    exact ⟨word, heq⟩

def inaccurate (p : Parameters H) (v : Option (Fin n) → κ → FiniteBF16)
    (w : H → Fin n → ℝ) (q : H → Fin n → ℚ) (k : ℕ) : Set (Fin n → ℝ) :=
  {u | ∃ h word, callOutput p v w q u k h = some word ∧ ¬ wordAccurate w v h word}

/-- Simultaneous confidence for the FP32 words returned by the paid controller,
including calls that enter dense completion. -/
theorem callOutput_risk [Nonempty H] (p : Parameters H) (v : Option (Fin n) → κ → FiniteBF16)
    (w : H → Fin n → ℝ) (q : H → Fin n → ℚ) (k : ℕ)
    (bounds : ∀ h, Envelope (w h) (p.lower h) (p.upper h) (p.ratio : ℝ))
    (happrox : ∀ h i, |(q h i : ℝ) - w h i| ≤ (p.lower h : ℝ) / 1024)
    (hδ : 0 < (p.confidence : ℝ)) :
    (tapeLaw (Fin n)).real (inaccurate p v w q k) ≤ p.confidence := by
  by_cases hn : n + 1 < target p k
  · have hz : inaccurate p v w q k = ∅ := by
      ext u
      constructor
      · rintro ⟨h, word, he, hw⟩
        simp only [callOutput, ite_eq_left hn, Option.some.injEq] at he
        subst word
        exact (hw (dense_word_of_approx _ _ _ _ (bounds h).lower_pos
          (bounds h).lower_row (happrox h))).elim
      · simp
    simpa only [hz, measureReal_empty] using hδ.le
  · have hs : inaccurate p v w q k ⊆ plannedFailure (Fin.last k) (1/50)
        (budget p k : ℝ) (fun h => (p.upper h : ℝ)) (levelCut p n k) w (ChargedWords.values v none)
        (fun i => ChargedWords.values v (some i)) := by
      rintro u ⟨h, word, he, hw⟩
      have he' : callOutput p v w q u k h = some word := he
      rw [callOutput, ite_eq_right hn, coupledRun_eq] at he'
      obtain ⟨word', hout, hg⟩ := full_output p v w u q bounds happrox _ (initial n) (fun _ => false)
        (List.mem_finRange (Fin.last k)) h (Finset.mem_univ h)
      rw [hout, Option.some.injEq] at he'
      subst word'
      exact not_not.mp fun hgood => hw (hg hgood)
    refine (measureReal_mono hs).trans ?_
    have htarget : targetSize (1 / 50) (pairBudget H k p.confidence) (p.ratio : ℝ) ≤
        Fintype.card (Fin n) + 1 := by
      rw [← target_eq, Fintype.card_fin]
      exact Nat.le_of_not_gt hn
    have hr := lengthScaledRisk k (fun h => (p.lower h : ℝ)) (fun h => (p.upper h : ℝ)) w
      (ChargedWords.values v none) (fun i => ChargedWords.values v (some i))
      bounds (by norm_num : 0 < (1/50 : ℝ)) hδ htarget
    unfold levelCut
    rw [budget_cast, target_eq]
    simpa only [Fintype.card_fin] using hr

end
end KVReads.SharedMarks.ChargedReader
