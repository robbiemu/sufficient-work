module

public import KVReads.SharedMarks.FiniteView
public import Mathlib.Logic.Equiv.Fin.Basic

/-!
# Deferred sampling across a cutoff increase

Raising each unseen cutoff from `s` to `t` partitions its residual codes
into the newly eligible band `(s,t]` and the upper band `(t,M]`.
The joint count gives the probability of each complete pattern of new
addresses. Conditioning on that pattern gives one independent uniform
offset per newly eligible or still-unseen row. Paid words are retained.
-/

@[expose] public section

namespace KVReads.SharedMarks

variable {ι : Type*} {M : ℕ}

/-- The two branches partition an unseen row's entire offset space, even at equal or full cutoffs. -/
def splitResidual {s t : ℕ} (hs : s ≤ t) (ht : t ≤ M) :
    Fin (M - s) ≃ Fin (t - s) ⊕ Fin (M - t) :=
  (finCongr (by omega : M - s = (t - s) + (M - t))).trans finSumFinEquiv.symm

theorem splitResidual_left_val {s t : ℕ} (hs : s ≤ t) (ht : t ≤ M) (j : Fin (t - s)) :
    ((splitResidual hs ht).symm (.inl j)).val = j.val := rfl

theorem splitResidual_right_val {s t : ℕ} (hs : s ≤ t) (ht : t ≤ M) (j : Fin (M - t)) :
    ((splitResidual hs ht).symm (.inr j)).val = t - s + j.val := rfl

/-- All unseen coordinates can be split at once. Different cutoffs are allowed in different rows. -/
def splitResidualTape (s t : ι → ℕ) (hs : ∀ i, s i ≤ t i) (ht : ∀ i, t i ≤ M) :
    ((i : ι) → Fin (M - s i)) ≃ ((i : ι) → Fin (t i - s i) ⊕ Fin (M - t i)) :=
  Equiv.piCongrRight fun i => splitResidual (hs i) (ht i)

/-- The positive codes in the new band are indexed consecutively starting at `s+1`. -/
def lowerBandEquiv (s t : ℕ) (ht : t ≤ M) :
    {u : Fin M // s < u.val + 1 ∧ u.val + 1 ≤ t} ≃ Fin (t - s) where
  toFun u := ⟨u.1.val - s, by obtain ⟨h₁, h₂⟩ := u.2; omega⟩
  invFun j := ⟨⟨s + j.val, by have := j.isLt; omega⟩, by dsimp; have := j.isLt; omega⟩
  left_inv u := by
    apply Subtype.ext
    apply Fin.ext
    dsimp
    obtain ⟨h₁, h₂⟩ := u.2
    omega
  right_inv j := by apply Fin.ext; dsimp; omega

/-- Only an unseen row with a positive code at or below `t` can be newly revealed. -/
def NewlyHit (t : ℕ) (seen : Option (Fin M)) (u : Fin M) : Prop :=
  seen = none ∧ u.val + 1 ≤ t

/-- The exact local constraints given the old observation and the new reveal flag. -/
def BandFits (s t : ℕ) (seen : Option (Fin M)) (hit : Bool) (u : Fin M) : Prop :=
  match seen, hit with
  | none, true => s < u.val + 1 ∧ u.val + 1 ≤ t
  | none, false => t < u.val + 1
  | some _, true => False
  | some x, false => u = x

/-- The size of the selected interval. Requesting a new reveal at a paid row is impossible. -/
def bandWidth (s t : ℕ) (seen : Option (Fin M)) (hit : Bool) : ℕ :=
  match seen, hit with
  | none, true => t - s
  | none, false => M - t
  | some _, true => 0
  | some _, false => 1

theorem bandFits_iff {s t : ℕ} (hs : s ≤ t) (seen : Option (Fin M)) (hit : Bool) (u : Fin M) :
    BandFits s t seen hit u ↔ RowFits s seen u ∧ (NewlyHit t seen u ↔ hit = true) := by
  cases seen <;> cases hit <;> simp [BandFits, RowFits, NewlyHit]
  omega

/-- The row's conditional mark is a uniform offset in the selected interval. -/
def bandEquiv (s t : ℕ) (ht : t ≤ M) (seen : Option (Fin M)) (hit : Bool) :
    {u : Fin M // BandFits s t seen hit u} ≃ Fin (bandWidth s t seen hit) := by
  cases seen with
  | none =>
    cases hit with
    | false => exact unseenEquiv t
    | true => exact lowerBandEquiv s t ht
  | some x =>
    cases hit with
    | false => exact rowEquiv s (some x)
    | true =>
      change {u : Fin M // False} ≃ Fin 0
      exact { toFun := fun u => u.2.elim
              invFun := Fin.elim0
              left_inv := fun u => u.2.elim
              right_inv := fun j => j.elim0 }

theorem bandFits_card (s t : ℕ) (ht : t ≤ M) (seen : Option (Fin M)) (hit : Bool) :
    Nat.card {u : Fin M // BandFits s t seen hit u} = bandWidth s t seen hit :=
  (Nat.card_congr (bandEquiv s t ht seen hit)).trans (Nat.card_fin _)

/-- The observation fixes the old view and the exact set of all newly revealed addresses. -/
def BandObservation (s t : ι → ℕ) (seen : ι → Option (Fin M)) (hit : ι → Bool)
    (u : ι → Fin M) : Prop :=
  ViewFits s seen u ∧ ∀ i, NewlyHit (t i) (seen i) (u i) ↔ hit i = true

theorem bandObservation_iff (s t : ι → ℕ) (hs : ∀ i, s i ≤ t i)
    (seen : ι → Option (Fin M)) (hit : ι → Bool) (u : ι → Fin M) :
    BandObservation s t seen hit u ↔ ∀ i, BandFits (s i) (t i) (seen i) (hit i) (u i) := by
  simp only [BandObservation, ViewFits, bandFits_iff (hs _), forall_and]

/-- Each tape realizing an exact reveal pattern has one freely chosen offset per allowed row. -/
def bandPatternEquiv (s t : ι → ℕ) (hs : ∀ i, s i ≤ t i) (ht : ∀ i, t i ≤ M)
    (seen : ι → Option (Fin M)) (hit : ι → Bool) :
    {u : ι → Fin M // BandObservation s t seen hit u} ≃
      ((i : ι) → Fin (bandWidth (s i) (t i) (seen i) (hit i))) :=
  (Equiv.subtypeEquivRight (bandObservation_iff s t hs seen hit)).trans
    (Equiv.subtypePiEquivPi.trans
      (Equiv.piCongrRight fun i => bandEquiv (s i) (t i) (ht i) (seen i) (hit i)))

/-- Empty bands give zero count. The empty product gives one possible tape on no rows. -/
theorem bandPattern_card [Fintype ι] (s t : ι → ℕ) (hs : ∀ i, s i ≤ t i)
    (ht : ∀ i, t i ≤ M) (seen : ι → Option (Fin M)) (hit : ι → Bool) :
    Nat.card {u : ι → Fin M // BandObservation s t seen hit u} =
      ∏ i, bandWidth (s i) (t i) (seen i) (hit i) := by
  rw [Nat.card_congr (bandPatternEquiv s t hs ht seen hit), Nat.card_pi]
  simp only [Nat.card_fin]

/-- Joint probability of any prescribed reveal pattern under the old view.
Each unseen hit contributes `(t-s)/(M-s)` and each unseen miss contributes `(M-t)/(M-s)`. -/
theorem bandPattern_probability [Fintype ι] (s t : ι → ℕ) (hs : ∀ i, s i ≤ t i)
    (ht : ∀ i, t i ≤ M) (seen : ι → Option (Fin M)) (hit : ι → Bool)
    (w : Nonempty {u : ι → Fin M // ViewFits s seen u}) :
    0 < Nat.card {u : ι → Fin M // ViewFits s seen u} ∧
    (Nat.card {u : ι → Fin M // BandObservation s t seen hit u} : ℚ) /
      Nat.card {u : ι → Fin M // ViewFits s seen u} =
      ∏ i, (bandWidth (s i) (t i) (seen i) (hit i) : ℚ) / rowWidth (s i) (seen i) := by
  refine ⟨Nat.card_pos_iff.2 ⟨w, inferInstance⟩, ?_⟩
  rw [bandPattern_card s t hs ht, viewFits_card, Finset.prod_div_distrib]
  simp only [Finset.prod_natCast]

/-- Given a possible pattern, the joint conditional law of arbitrary tests on the actual
words factors. Thus the new marks and all remaining upper-band coordinates are independent. -/
theorem conditionalBandPattern_rectangle [Fintype ι] (s t : ι → ℕ) (hs : ∀ i, s i ≤ t i)
    (ht : ∀ i, t i ≤ M) (seen : ι → Option (Fin M)) (hit : ι → Bool)
    (E : ι → Fin M → Prop) (w : Nonempty {u : ι → Fin M // BandObservation s t seen hit u}) :
    0 < Nat.card {u : ι → Fin M // BandObservation s t seen hit u} ∧
    (Nat.card {u : ι → Fin M // BandObservation s t seen hit u ∧ ∀ i, E i (u i)} : ℚ) /
      Nat.card {u : ι → Fin M // BandObservation s t seen hit u} =
      ∏ i, (Nat.card {x : Fin M // BandFits (s i) (t i) (seen i) (hit i) x ∧ E i x} : ℚ) /
        bandWidth (s i) (t i) (seen i) (hit i) := by
  simp only [bandObservation_iff s t hs] at w ⊢
  simpa only [bandFits_card _ _ (ht _)] using
    conditionalRectangle (fun i x => BandFits (s i) (t i) (seen i) (hit i) x) E w

/-- The conditional hazard for one unseen row. The old residual must have positive size.
The numerator may vanish when the cutoff stays put, or equal the denominator at full reveal. -/
theorem reveal_probability (s t : ℕ) (ht : t ≤ M) (hs : s < M) :
    0 < Nat.card {u : Fin M // RowFits s none u} ∧
    (Nat.card {u : Fin M // RowFits s none u ∧ u.val + 1 ≤ t} : ℚ) /
      Nat.card {u : Fin M // RowFits s none u} = (↑(t - s) : ℚ) / ↑(M - s) := by
  change 0 < Nat.card {u : Fin M // RowFits s none u} ∧
    (Nat.card {u : Fin M // BandFits s t none true u} : ℚ) /
      Nat.card {u : Fin M // RowFits s none u} = _
  rw [rowFits_card, bandFits_card s t ht]
  exact ⟨by change 0 < M - s; omega, rfl⟩

end KVReads.SharedMarks
