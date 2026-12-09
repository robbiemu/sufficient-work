module

public import KVReads.SharedMarks.ChargedTraceChecks
public import KVReads.SharedMarks.ChargedMarkWork
public import KVReads.SharedMarks.ChargedBirthHandle
public import KVReads.SharedMarks.ChargedBitsOrdered

/-! The executed shared local comparisons are charged on the actual paid trace. -/

@[expose] public section

open MeasureTheory Set
open scoped ENNReal

namespace KVReads.SharedMarks.ChargedSeedCall

open ChargedAccuracy ChargedBF16Call ChargedReader ChargedMarkWork ChargedRefinement
open ChargedWorkMeasure ChargedScores ChargedBits

noncomputable section

variable {H κ : Type*} [Fintype H] [Nonempty H] [DecidableEq H] {n d : ℕ}

def markMultiplier (H : Type*) [Fintype H] (k : ℕ) : ℝ≥0∞ :=
  (Fintype.card H * (k+1) : ℕ) * 680

/-- The code stops at the first conclusive stage and has the same fee at
every fuel at which it succeeds. Taking the least successful fee charges
exactly that trace and charges infinity if none of its stages resolves. -/
def liveMarkRowBill (input : Data H κ n d) (δ₀ : ℚ) (k : ℕ) (order : List H)
    (z : Seeds (input.prepare δ₀) n k) (birth : Fin (k+1)) (i : Fin n) : ℝ≥0∞ :=
  let p := input.prepare δ₀
  let w := localWord p k z birth i
  let queries := orderedRowChecks order i (liveTrace input δ₀ k z)
  let stages := fun q : H × Fin (k+1) =>
    meteredMark d (fixedCap d) k (input.numerator q.1 i) birth q.2 (p.upper q.1)
  ⨅ R : ℕ, (meteredChecks stages (uniformBit w) R queries PrefixCache.empty).elim
    ⊤ (fun result => (result.2.2 : ℝ≥0∞))

def liveMarkBill (input : Data H κ n d) (δ₀ : ℚ) (k : ℕ) (order : List H)
    (z : Seeds (input.prepare δ₀) n k) : ℝ≥0∞ :=
  ∑ birth : Fin (k+1), ∑ i : Fin n,
    if firstPaid i.val (liveTrace input δ₀ k z) = some birth
    then liveMarkRowBill input δ₀ k order z birth i else 0

private theorem refine_agree {X : Type*} (stage : ℕ → ℤ → Option X × ℕ)
    (bits : ℕ → Bool) (f g : ℕ) (c : PrefixCache) {a b : X × PrefixCache × ℕ}
    (ha : meteredRefine stage bits f c = some a) (hb : meteredRefine stage bits g c = some b) :
    a = b := by
  induction f generalizing g c a b with
  | zero => simp [meteredRefine] at ha
  | succ f ih =>
    cases g with
    | zero => simp [meteredRefine] at hb
    | succ g =>
      rcases h : stage c.width c.code with ⟨decision,fee⟩
      cases decision with
      | some x =>
        simp only [meteredRefine, h, Option.some.injEq] at ha hb
        exact ha.symm.trans hb
      | none =>
        simp only [meteredRefine, h, Option.map_eq_some_iff] at ha hb
        obtain ⟨r,hr,rfl⟩ := ha
        obtain ⟨s,hs,rfl⟩ := hb
        rw [ih g _ hr hs]

theorem checks_agree {Q X : Type*} (stage : Q → ℕ → ℤ → Option X × ℕ)
    (bits : ℕ → Bool) (f g : ℕ) (qs : List Q) (c : PrefixCache) {a b : List X × PrefixCache × ℕ}
    (ha : meteredChecks stage bits f qs c = some a) (hb : meteredChecks stage bits g qs c = some b) :
    a = b := by
  induction qs generalizing c a b with
  | nil =>
    simp only [meteredChecks, Option.some.injEq] at ha hb
    exact ha.symm.trans hb
  | cons q qs ih =>
    cases hleft : meteredRefine (stage q) bits (f+1-c.width) c with
    | none => simp [meteredChecks, hleft] at ha
    | some first =>
      cases hright : meteredRefine (stage q) bits (g+1-c.width) c with
      | none => simp [meteredChecks, hright] at hb
      | some second =>
        have he := refine_agree (stage q) bits _ _ c hleft hright
        subst second
        cases hl : meteredChecks stage bits f qs first.2.1 with
        | none => simp [meteredChecks, hleft, hl] at ha
        | some rest =>
          cases hr : meteredChecks stage bits g qs first.2.1 with
          | none => simp [meteredChecks, hright, hr] at hb
          | some rest' =>
            have he := ih first.2.1 hl hr
            subst rest'
            simp [meteredChecks, hleft, hl] at ha
            simp [meteredChecks, hright, hr] at hb
            exact ha.symm.trans hb

open KVReads.Moments.Parity (FiniteBF16)

local instance : Finite FiniteBF16 :=
  Finite.of_injective (fun r : FiniteBF16 => (r.negative,r.biasedExponent,r.fraction))
    (by intro a b h; exact congrArg (fun r : Bool × Fin 255 × Fin 128 =>
      FiniteBF16.mk r.1 r.2.1 r.2.2) h)

local instance : Fintype FiniteBF16 := Fintype.ofFinite _

/-- The paid header procedure has a finite input space at fixed dimension,
so its largest rational mark operand width is a format constant. -/
def uniformMarkWidth (d k : ℕ) : ℕ :=
  (Finset.univ : Finset (Key d × Key d × Key d × Key d)).sup
    (fun z => markBase d k (endpoints z.1 z.2.1 z.2.2.1 z.2.2.2).2) + 1

omit [DecidableEq H] in
theorem uniformMarkWidth_spec (input : Data H κ n d) (δ₀ : ℚ) (k : ℕ) :
    familyBase d k (input.prepare δ₀).upper + 1 ≤ uniformMarkWidth d k := by
  let X := Key d × Key d × Key d × Key d
  let f (z : X) := markBase d k (endpoints z.1 z.2.1 z.2.2.1 z.2.2.2).2
  let s : Finset X := Finset.univ
  have hle : familyBase d k (input.prepare δ₀).upper ≤ s.sup f := by
    unfold familyBase
    refine Finset.sup_le fun h _ => ?_
    let x : X := (input.query h, input.refKey, input.published.lo, input.published.hi)
    have hx : x ∈ s := Finset.mem_univ x
    have he : markBase d k ((input.prepare δ₀).upper h) = f x := rfl
    exact he.trans_le (Finset.le_sup (f := f) hx)
  exact Nat.succ_le_succ hle

private theorem stageBudget_mono {E : ℕ → Set ℝ} {a b : ℝ} (ha : 0 ≤ a) (hab : a ≤ b)
    (d : ℕ) (w : ℝ) : stageBudget E a d w ≤ stageBudget E b d w := by
  unfold stageBudget retryWork
  refine add_le_add (ENNReal.ofReal_le_ofReal (pow_le_pow_left₀ ha hab d)) (tsum_le_tsum fun r => ?_)
  by_cases hr : w ∈ retryEvent E r
  · rw [Set.indicator_of_mem hr, Set.indicator_of_mem hr]
    exact ENNReal.ofReal_le_ofReal <| pow_le_pow_left₀ (by positivity) (by linarith) _
  · simp [hr]

theorem liveMarkBill_le_budget (input : Data H κ n d) (δ₀ : ℚ) (k width : ℕ) (order : List H)
    (horder : order.Nodup) (hd : 0 < d)
    (hvalid : input.headerValid) (hwidth : familyBase d k (input.prepare δ₀).upper + 1 ≤ width) :
    let p := input.prepare δ₀
    ∀ᵐ z ∂seedMeasure p n k,
      liveMarkBill input δ₀ k order z ≤ markMultiplier H k *
        markBudget input p k (stageBase (n+1) k width) 5 z := by
  let p := input.prepare δ₀
  have hB (h : H) : 1 ≤ p.upper h := by
    exact_mod_cast (input.envelopes δ₀ hd hvalid h).upper_ref
  filter_upwards [ae_metered_installed input p k hd hB, live_checkedLevels_nodup input δ₀ k,
    live_firstPaid input δ₀ k] with z hf hnodup hfirst
  have ha : (familyBase d k p.upper : ℝ) + 1 ≤ stageBase (n+1) k width := by
    have hw' : familyBase d k p.upper + 1 ≤ width := hwidth
    have h := (Nat.cast_le (α := ℝ)).mpr hw'
    push_cast at h
    unfold stageBase
    linarith only [h, Nat.cast_nonneg (α := ℝ) k,
      Nat.cast_nonneg (α := ℝ) (ChargedGrid.addressWidth (n+1))]
  unfold liveMarkBill markBudget
  simp only [Finset.mul_sum]
  refine Finset.sum_le_sum fun birth _ => Finset.sum_le_sum fun i _ => ?_
  by_cases hborn : firstPaid i.val (liveTrace input δ₀ k z) = some birth
  · rw [ite_eq_left hborn]
    let qs := orderedRowChecks order i (liveTrace input δ₀ k z)
    by_cases hn : qs = []
    · have hzero : liveMarkRowBill input δ₀ k order z birth i ≤ 0 := by
        unfold liveMarkRowBill
        refine (iInf_le _ 0).trans_eq ?_
        change orderedRowChecks order i (liveTrace input δ₀ k z) = [] at hn
        simp [hn, meteredChecks]
      exact hzero.trans bot_le
    · obtain ⟨q,hq⟩ := List.exists_mem_of_ne_nil qs hn
      obtain ⟨birth', hborn', hb, _⟩ := hfirst i q (orderedRowChecks_mem order i _ hq)
      rw [hborn, Option.some.injEq] at hborn'
      subst birth'
      obtain ⟨R,hR⟩ := hf i birth hb
      obtain ⟨cache,fee,hr,hle⟩ := hR qs (orderedRowChecks_nodup order horder i _ hnodup)
      have hw : liveMarkRowBill input δ₀ k order z birth i ≤ (fee : ℝ≥0∞) := by
        unfold liveMarkRowBill
        refine (iInf_le _ R).trans_eq ?_
        dsimp only [qs] at hr
        rw [hr]
        rfl
      rw [Set.indicator_of_mem hb, one_mul]
      refine hw.trans (hle.trans ?_)
      apply mul_le_mul_right
      unfold markFee localWord
      exact stageBudget_mono (by positivity) ha 5 _
  · rw [ite_eq_right hborn]
    exact bot_le

end
end KVReads.SharedMarks.ChargedSeedCall
