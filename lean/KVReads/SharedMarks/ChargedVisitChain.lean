module

public import KVReads.SharedMarks.ChargedMeteredRun

/-! History of successful funded controls, including the concrete continuation
state supplied to the next completed level. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedBits

open ChargedSeedCall ChargedDiscovery

variable {L S R : Type}

inductive Followed (ctl : PartialControl L S R) : S → List ℕ → List (Visit L S R) → Prop where
  | done (s old) : Followed ctl s old []
  | overrun (l s old ranks bought trigger) :
      Followed ctl s old [⟨l,s,old,ranks,bought,.inl trigger⟩]
  | halt (l s old ranks bought reply)
      (step : ctl s l (old.merge bought (· ≤ ·)) = some (reply,none)) :
      Followed ctl s old [⟨l,s,old,ranks,bought,.inr reply⟩]
  | more (l s old ranks bought reply next tail)
      (step : ctl s l (old.merge bought (· ≤ ·)) = some (reply,some next))
      (rest : Followed ctl next (old.merge bought (· ≤ ·)) tail) :
      Followed ctl s old (⟨l,s,old,ranks,bought,.inr reply⟩::tail)

theorem tryMeteredRun_followed (n cap : ℕ) (draw : L → List ℕ → ℕ → ℕ → Option (ℕ × ℕ))
    (ctl : PartialControl L S R) (levels : List L) (s : S) (old : List ℕ) {r}
    (h : tryMeteredRun n cap draw ctl levels s old = some r) : Followed ctl s old r.1 := by
  induction levels generalizing s old r with
  | nil =>
    simp [tryMeteredRun] at h
    exact h ▸ Followed.done ..
  | cons l ls ih =>
    rw [tryMeteredRun] at h
    cases hb : tryMeteredBand l old (draw l old) (cap-old.length) 0 (n-old.length) 0 with
    | none => simp [hb] at h
    | some b =>
      cases hf : b.funded with
      | dense bought trigger =>
        simp [hb,hf] at h
        subst r
        exact .overrun ..
      | complete bought =>
        cases hc : ctl s l (old.merge bought (·≤·)) with
        | none => simp [hb,hf,hc] at h
        | some out =>
          rcases out with ⟨reply,next⟩
          cases next with
          | none =>
            simp [hb,hf,hc] at h
            subst r
            exact .halt _ _ _ _ _ _ hc
          | some next =>
            cases ht : tryMeteredRun n cap draw ctl ls next (old.merge bought (·≤·)) with
            | none => simp [hb,hf,hc,ht] at h
            | some tail =>
              simp [hb,hf,hc,ht] at h
              subst r
              exact .more _ _ _ _ _ _ _ _ hc (ih _ _ ht)

end KVReads.SharedMarks.ChargedBits

