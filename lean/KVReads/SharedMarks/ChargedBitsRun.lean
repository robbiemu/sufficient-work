module

public import KVReads.SharedMarks.ChargedGapEntry
public import KVReads.SharedMarks.ChargedLevelArithmetic

/-! # The funded reader on its own independent gap streams

At a reached band, the order embedding enumerates the unseen addresses.
Updating that embedding by the sampled misses gives the ordinary sorted
complement of the newly funded purchases.
-/

@[expose] public section

open KVReads.SharedMarks.ChargedDiscovery KVReads.SharedMarks.Gaps
open KVReads.SharedMarks.ChargedGapLaw KVReads.SharedMarks.ChargedBandLaw

namespace KVReads.SharedMarks.ChargedBits

def layoutRows {m n : ℕ} (layout : Fin m ↪o Fin n) : List ℕ :=
  List.ofFn fun i => (layout i).val

private theorem layoutRows_sorted {m n : ℕ} (layout : Fin m ↪o Fin n) :
    (layoutRows layout).Pairwise (· < ·) := List.pairwise_ofFn.mpr fun _ _ h => layout.strictMono h

theorem nextLayout_rows {m n : ℕ} (layout : Fin m ↪o Fin n) (b : Fin m → Bool)
    (hit : ℕ → Bool) (hb : ∀ i, b i = hit (layout i).val) :
    (layoutRows layout).filter (fun i => !hit i) = layoutRows (nextLayout layout b) := by
  apply ((layoutRows_sorted layout).filter _).eq_of_mem_iff (layoutRows_sorted _)
  intro i
  simp only [List.mem_filter, layoutRows, List.mem_ofFn, Bool.not_eq_true']
  constructor
  · rintro ⟨⟨j, rfl⟩, hj⟩
    have hm : j ∈ misses b := (mem_misses _ _).mpr ((hb j).trans hj)
    let a := ((misses b).orderIsoOfFin rfl).symm ⟨j,hm⟩
    refine ⟨a, ?_⟩
    have ha := ((misses b).orderIsoOfFin rfl).apply_symm_apply ⟨j,hm⟩
    exact congrArg (fun x : {i // i ∈ misses b} => (layout x.val).val) ha
  · rintro ⟨j,rfl⟩
    let k := (misses b).orderEmbOfFin rfl j
    have hk : k ∈ misses b := (misses b).orderEmbOfFin_mem _ _
    exact ⟨⟨k, rfl⟩, (hb k).symm.trans ((mem_misses _ _).mp hk)⟩

private theorem next_complement (rows : List ℕ) (prior hit : ℕ → Bool)
    (h : ∀ i, prior i = true → hit i = true) :
    rows.filter (fun i => !hit i) =
      (rows.filter fun i => !prior i).filter fun i => !hit i := by
  rw [List.filter_filter]
  apply List.filter_congr
  intro i _
  cases hp : prior i <;> simp_all

/-- All independent uniforms for the first gap, second gap, and so on at
each planned level. Neither the old addresses nor the control state enter
an individual random seed. -/
noncomputable def freshDraw {Level : Type*} {n : ℕ} (q : Level → ℝ)
    (g : Level → Fin (n+1) → ℝ) (level : Level) (_ : List ℕ) (serial remaining : ℕ) : ℕ :=
  inverse (q level) (tapeAt (g level) serial) remaining

/-- Index the fixed independent source along the supplied list of levels. -/
def along {Level : Type*} {n : ℕ} (cut : Level → ℝ) (seeds : Level → Fin (n+1) → ℝ)
    (levels : List Level) : GapSeeds n (levels.map cut) :=
  fun i => seeds (levels[i.val]'(by simpa using i.isLt))

/-- The supplied survival parameters are the conditional rates on this
preplanned grid. -/
def Rates {Level : Type*} (q cut : Level → ℝ) (s : ℝ) : List Level → Prop
  | [] => True
  | l :: ls => q l = 1 - hazard s (cut l) ∧ 0 ≤ q l ∧ q l ≤ 1 ∧ Rates q cut (cut l) ls

/-- Equality of the input pattern to its complete-tape projection at all
preplanned levels, with the complement recomputed after each full band. -/
def PatternMatches {Level : Type*} (n : ℕ) (q : Level → ℝ) (seeds : Level → Fin (n+1) → ℝ)
    (hit : Level → ℕ → Bool) (prior : ℕ → Bool) : List Level → Prop
  | [] => True
  | l :: ls =>
    let unseen := (List.range' 0 n).filter fun i => !prior i
    List.ofFn (drawBits (q l) unseen.length (n+1) (seeds l)) = unseen.map (hit l) ∧
      PatternMatches n q seeds hit (hit l) ls

/-- Funded sparse output on the fresh gap callbacks for any paid controller.
`PatternMatches` is discharged from the sampled layouts below. -/
theorem fresh_run_eq_of_patterns {Level State Reply : Type*} (n cap : ℕ) (q cut : Level → ℝ)
    (seeds : Level → Fin (n+1) → ℝ) (hit : Level → ℕ → Bool) (control : PaidControl Level State Reply)
    (levels : List Level) (s : ℝ) (state : State) (prior : ℕ → Bool)
    (qr : Rates q cut s levels) (h : Nested hit prior levels)
    (hview : PatternMatches n q seeds hit prior levels) :
    (runStream n cap (freshDraw q seeds) control levels state ((List.range' 0 n).filter prior)).1 =
      runFull n cap hit control levels state prior := by
  induction levels generalizing prior s state with
  | nil => rfl
  | cons l later ih =>
    let pool := List.range' 0 n
    let old := pool.filter prior
    let unseen := pool.filter fun i => !prior i
    let fresh := unseen.filter (hit l)
    let draw := freshDraw q seeds l old
    have hlen : unseen.length = n - old.length := by
      have hh := (List.filter_append_perm prior pool).length_eq
      dsimp only [unseen, old, pool] at *
      simp only [List.length_append, List.length_range'] at hh
      omega
    have hm := stream_drawBits qr.2.1 qr.2.2.1 old unseen.length (n+1) (cap-old.length) 0 (seeds l)
    have hc : (streamBand old draw (cap-old.length) 0 (n-old.length) 0).1 =
        fund fresh (cap-old.length) := by
      rw [← hlen]
      refine hm.trans ?_
      rw [hview.1]
      exact full_band_eq n (cap-old.length) prior (hit l)
    rcases ho : streamBand old draw (cap-old.length) 0 (n-old.length) 0 with ⟨out, used⟩
    simp only [ho] at hc
    dsimp only [draw, old, fresh, unseen, pool] at ho hc
    cases out with
    | dense bought trigger => simp only [runStream, runFull, ho, ← hc]
    | complete bought =>
      have hb := eq_of_fund_complete hc.symm
      subst bought
      have hm := merge_band pool ((List.pairwise_lt_range' 1).imp (fun h => h.le)) prior (hit l) h.1
      dsimp only [pool] at hm
      simp only [runStream, runFull, ho, ← hc, hm]
      rcases hgate : control state l (pool.filter (hit l)) with ⟨reply, opt⟩
      cases opt with
      | none => rfl
      | some st => exact congrArg (Run.completed l _ reply) (ih _ st (hit l) qr.2.2.2 h.2 hview.2)

theorem patterns_of_gapAgrees {Level : Type*} {n m : ℕ} (q cut : Level → ℝ)
    (seeds : Level → Fin (n+1) → ℝ) (hit : Level → ℕ → Bool) (u : Fin n → ℝ)
    (heval : ∀ l (i : Fin n), hit l i.val = true ↔ u i ≤ cut l) (levels : List Level)
    (s : ℝ) (prior : ℕ → Bool) (layout : Fin m ↪o Fin n)
    (qr : Rates q cut s levels) (hn : Nested hit prior levels)
    (hrows : (List.range' 0 n).filter (fun i => !prior i) = layoutRows layout)
    (ha : GapAgrees s (levels.map cut) (along cut seeds levels) (fun j => u (layout j))) :
    PatternMatches n q seeds hit prior levels := by
  induction levels generalizing m s prior with
  | nil => trivial
  | cons l later ih =>
    let b := drawBits (q l) m (n+1) (seeds l)
    let b' := drawBits (1-hazard s (cut l)) m (n+1) (seeds l)
    have hpair : (∀ i, b' i = true ↔ u (layout i) ≤ cut l) ∧
      GapAgrees (cut l) (later.map cut) (along cut seeds later)
        (fun j => u ((nextLayout layout b') j)) := ha
    have heqb : b' = b := by dsimp [b', b]; rw [qr.1]
    rw [heqb] at hpair
    have hb (j : Fin m) : b j = hit l (layout j).val := by
      have hj := (hpair.1 j).trans (heval l (layout j)).symm
      cases h : b j <;> cases h' : hit l (layout j).val <;> simp_all
    refine ⟨?_, ?_⟩
    · rw [hrows]
      dsimp only [layoutRows]
      rw [← List.ofFn_comp']
      have liftWidth (N : ℕ) (hN : N = m) :
          List.ofFn (drawBits (q l) N (n+1) (seeds l)) =
            List.ofFn (fun j : Fin m => hit l (layout j).val) := by
        subst N
        exact congrArg List.ofFn (funext hb)
      exact liftWidth _ List.length_ofFn
    · apply ih (cut l) (hit l) (nextLayout layout b) qr.2.2.2 hn.2 _ hpair.2
      rw [next_complement _ prior (hit l) hn.1, hrows, nextLayout_rows layout b (hit l) hb]

/-- The initial full pool, in address order, is the identity layout. -/
theorem all_layoutRows (n : ℕ) : List.range' 0 n = layoutRows (RelEmbedding.refl (α := Fin n) (· ≤ ·)) := by
  apply List.ext_getElem <;> simp [layoutRows, List.getElem_range']

/-- The same-sample coupling uses the actual fresh uniform requests, even
when the controller stops a level early or triggers dense completion. -/
theorem fresh_run_eq {Level State Reply : Type*} (n cap : ℕ) (q cut : Level → ℝ)
    (seeds : Level → Fin (n+1) → ℝ) (hit : Level → ℕ → Bool) (u : Fin n → ℝ)
    (heval : ∀ l (i : Fin n), hit l i.val = true ↔ u i ≤ cut l)
    (control : PaidControl Level State Reply) (levels : List Level) (state : State)
    (qr : Rates q cut 0 levels) (hn : Nested hit (fun _ => false) levels)
    (ha : GapAgrees 0 (levels.map cut) (along cut seeds levels) u) :
    (runStream n cap (freshDraw q seeds) control levels state []).1 =
      runFull n cap hit control levels state (fun _ => false) := by
  have hr : (List.range' 0 n).filter (fun _ => !false) = layoutRows
        (RelEmbedding.refl (α := Fin n) (· ≤ ·)) := by simpa using all_layoutRows n
  have hm := patterns_of_gapAgrees q cut seeds hit u heval levels 0 _ _ qr hn hr ha
  simpa using fresh_run_eq_of_patterns n cap q cut seeds hit control levels 0 state _ qr hn hm

private theorem rates_of_adjacent {Level : Type*} (q cut prev : Level → ℝ)
    (bounds : ∀ l, q l = 1 - hazard (prev l) (cut l) ∧ 0 ≤ q l ∧ q l ≤ 1)
    (levels : List Level) (s : ℝ)
    (start : ∀ l tail, levels = l :: tail → prev l = s)
    (adjacent : ∀ i (hi : i+1 < levels.length), prev levels[i+1] = cut levels[i]) :
    Rates q cut s levels := by
  induction levels generalizing s with
  | nil => trivial
  | cons l levels ih =>
    obtain ⟨hq, hl, hu⟩ := bounds l
    refine ⟨(start l levels rfl) ▸ hq, hl, hu, ih _ ?_ ?_⟩
    · rintro l' tail rfl
      exact adjacent 0 (by simp)
    · intro i hi
      exact adjacent (i+1) (Nat.succ_lt_succ hi)

/-- The inverse rate in the actual dyadic reader is exactly the conditional
survival probability from the preceding preplanned level. -/
theorem grid_rates (n K k : ℕ) :
    Rates (fun j => (ChargedLevelArithmetic.survival n K k j : ℝ))
      (fun j => (ChargedLevelArithmetic.upperCut n K k j : ℝ)) 0 (List.finRange (k+1)) := by
  open ChargedLevelArithmetic in
  apply rates_of_adjacent _ _ (fun j => (lowerCut n K k j:ℝ))
  · intro l
    have hb := ChargedLevelArithmetic.survival_valid n K k l
    have hlt : (ChargedLevelArithmetic.lowerCut n K k l:ℝ) < 1 := by
      exact_mod_cast (ChargedLevelArithmetic.lowerCut_spec n K k l).2.trans_le
        (ChargedLevelArithmetic.upperCut_le_one n K k l)
    refine ⟨?_, by exact_mod_cast hb.1, by exact_mod_cast hb.2⟩
    simp only [ChargedLevelArithmetic.survival, Rat.cast_div, Rat.cast_sub, Rat.cast_one, hazard]
    field_simp [(sub_pos.mpr hlt).ne']
    ring
  · intro l tail he
    have h0 : (List.finRange (k+1))[0] = l := by simp [he]
    have hv := congrArg Fin.val h0
    simp only [List.getElem_finRange, Fin.val_cast] at hv
    simp [ChargedLevelArithmetic.lowerCut, hv.symm]
  · intro i hi
    have hlen : i+1 < k+1 := by simpa using hi
    have hprev := ChargedLevelArithmetic.lowerCut_previous n K k ⟨i+1,hlen⟩ (by simp)
    simpa only [List.getElem_finRange, Fin.cast_mk, Nat.add_sub_cancel] using
      congrArg (fun x : ℚ => (x:ℝ)) hprev

/-- Reindexing the gap tape by the fixed original level identifiers. -/
def gridSeeds {n N : ℕ} (cut : Fin N → ℝ)
    (g : GapSeeds n ((List.finRange N).map cut)) :
    Fin N → Fin (n+1) → ℝ :=
  fun j => g ⟨j.val,by simp⟩

theorem along_gridSeeds {n N : ℕ} (cut : Fin N → ℝ) (g : GapSeeds n ((List.finRange N).map cut)) :
    along cut (gridSeeds cut g) (List.finRange N) = g := by
  funext i
  simp [along, gridSeeds]

end KVReads.SharedMarks.ChargedBits
