module

public import KVReads.SharedMarks.ChargedReader

/-!
# Counting original value purchases in the funded reader

The cache grows by a disjoint set of newly needed values at each completed
level. All these addresses belong to the retained keys. At an overrun the
unfinished level issues nothing and the dense pass may reread every row.
-/

@[expose] public section

open KVReads.Moments.Parity (FiniteBF16)

namespace KVReads.SharedMarks.ChargedValueReads

open ChargedReader ChargedDiscovery ChargedRunCost

variable {H κ Level : Type*} {n k : ℕ}

/-- Pool value buys at completed levels, plus a full dense reread on overrun.
The common initial reference buy is charged separately. -/
def valuePurchases (denseRows : ℕ) : Run Level (Reply H κ n) → ℕ
  | .finished => 0
  | .completed _ _ reply tail => reply.newValues.card + valuePurchases denseRows tail
  | .overrun .. => denseRows

theorem retained_card_le (n : ℕ) (paid : List ℕ) : (retained n paid).card ≤ paid.length := by
  unfold retained
  apply le_trans (List.toFinset_card_le _)
  exact List.length_filterMap_le _ _

variable [Fintype H] [DecidableEq H]

/-- Observed value purchases are fresh, are among the funded keys, and enter the next cache. -/
theorem control_purchases (p : Parameters H) (v : Option (Fin n) → κ → FiniteBF16)
    (test : Fin (k + 1) → H → Fin n → Bool) (state : State H n) (j : Fin (k + 1))
    (paid : List ℕ) :
    let step := control p v test state j paid
    Disjoint state.cachedValues step.1.newValues ∧ step.1.newValues ⊆ retained n paid ∧
      ∀ next, step.2 = some next → next.cachedValues = state.cachedValues ∪ step.1.newValues := by
  dsimp only
  constructor
  · exact Finset.disjoint_left.mpr fun i hi bought => (Finset.mem_sdiff.mp bought).2 hi
  constructor
  · intro i bought
    obtain ⟨h, _, mem⟩ := Finset.mem_biUnion.mp (Finset.mem_sdiff.mp bought).1
    exact (Finset.mem_filter.mp mem).1
  · intro next hn
    unfold ChargedReader.control at hn
    dsimp only at hn
    split at hn
    · cases hn
      rfl
    · contradiction

private theorem retained_mono (rows : List ℕ) {p q : ℕ → Bool}
    (h : ∀ i, p i = true → q i = true) :
    retained n (rows.filter p) ⊆ retained n (rows.filter q) := by
  intro i hi
  rw [mem_retained, List.mem_filter] at hi ⊢
  exact ⟨hi.1, h _ hi.2⟩

/-- Every suffix pays for at most one value per funded key address, including
the previously cached values. A dense reread is counted on both sides. -/
theorem full_valuePurchases_le_keys (p : Parameters H) (v : Option (Fin n) → κ → FiniteBF16)
    (test : Fin (k + 1) → H → Fin n → Bool) (cap : ℕ) (hit : Fin (k + 1) → ℕ → Bool)
    (levels : List (Fin (k + 1))) (state : State H n) (prior : ℕ → Bool)
    (hnest : Nested hit prior levels)
    (hcache : state.cachedValues ⊆ retained n ((List.range' 0 n).filter prior)) :
    let run := runFull n cap hit (control p v test) levels state prior
    state.cachedValues.card + valuePurchases (n + 1) run ≤
      keyPurchases (n + 1) ((List.range' 0 n).filter prior).length run := by
  induction levels generalizing state prior with
  | nil =>
    simpa only [runFull, valuePurchases, keyPurchases, Nat.add_zero] using
      (Finset.card_le_card hcache).trans (retained_card_le n _)
  | cons l ls ih =>
    let pool := List.range' 0 n
    let old := pool.filter prior
    let paid := pool.filter (hit l)
    have hold : state.cachedValues.card ≤ old.length :=
      (Finset.card_le_card hcache).trans (retained_card_le _ _)
    have hpaid : state.cachedValues ⊆ retained n paid :=
      hcache.trans (retained_mono pool hnest.1)
    change state.cachedValues.card + valuePurchases (n + 1) (runFull n cap hit (control p v test)
      (l :: ls) state prior) ≤ keyPurchases (n + 1) old.length (runFull n cap hit
      (control p v test) (l :: ls) state prior)
    simp only [runFull]
    generalize fund (((List.range' 0 n).filter fun i => !prior i).filter (hit l))
      (cap - ((List.range' 0 n).filter prior).length) = funding
    cases funding with
    | dense bought trigger =>
      change state.cachedValues.card + (n + 1) ≤ old.length + bought.length + (n + 1)
      omega
    | complete bought =>
      rcases hc : control p v test state l ((List.range' 0 n).filter (hit l)) with ⟨reply, next⟩
      have hstep := control_purchases p v test state l paid
      rw [hc] at hstep
      dsimp only at hstep
      obtain ⟨hd, hb, hnext⟩ := hstep
      have hs : state.cachedValues ∪ reply.newValues ⊆ retained n paid := Finset.union_subset hpaid hb
      have hcard := Finset.card_union_of_disjoint hd
      simp only [valuePurchases, keyPurchases]
      cases next with
      | none =>
        change state.cachedValues.card + (reply.newValues.card + 0) ≤ paid.length
        simpa only [Nat.add_zero, hcard] using
          (Finset.card_le_card hs).trans (retained_card_le n paid)
      | some more =>
        have heq := hnext more rfl
        have hmore := ih more (hit l) hnest.2 (heq ▸ hs)
        rw [heq, hcard] at hmore
        simpa only [Nat.add_assoc] using hmore

/-- The actual coupled streaming trace, starting with the empty value cache. -/
theorem coupled_valuePurchases_le_keys (p : Parameters H) (v : Option (Fin n) → κ → FiniteBF16)
    (w : H → Fin n → ℝ) (u : Fin n → ℝ) (k : ℕ) :
    valuePurchases (n + 1) (coupledRun p v w u k).1 ≤
      keyPurchases (n + 1) 0 (coupledRun p v w u k).1 := by
  rw [coupledRun_eq]
  have h := full_valuePurchases_le_keys p v (completeTest p w u)
    (ChargedGrid.addressCap (n + 1) (target p k)) (tapeEnvelope p u)
    (List.finRange (k + 1)) (initial n) (fun _ => false) (tapeEnvelope_nested p u)
    (by simp [initial])
  simpa only [initial, Finset.card_empty, Nat.zero_add, List.filter_false, List.length_nil] using h

end KVReads.SharedMarks.ChargedValueReads
