module

public import KVReads.SharedMarks.ChargedArrivals
public import KVReads.SharedMarks.ChargedBitsOnline

/-!
# Selecting replies from the paid local computations

A proved arrival property on the funded trace suffices to establish the
online step invariant. The argument considers only the states and paid
lists actually reached by the partial gap decoder.
-/

@[expose] public section

namespace KVReads.SharedMarks.ChargedSeedCall

open ChargedBits ChargedReader ChargedDiscovery

variable {H κ StateType Extended : Type*} {n k : ℕ}

theorem controlsAgree_of_arrivals (cap : ℕ)
    (draw : Fin (k+1) → List ℕ → ℕ → ℕ → Option ℕ)
    (erase : Extended → StateType) (ctl : PaidControl (Fin (k+1)) StateType (Reply H κ n))
    (online : PartialControl (Fin (k+1)) Extended (Reply H κ n))
    (born : Fin (k+1) → Fin n → Prop)
    (inv : List ℕ → Extended → Prop)
    (step : ∀ (s : Extended) old paid j, inv old s →
      (∀ i ∈ retained n paid, i ∉ retained n old → born j i) →
      StepAgreement erase ctl online s j paid (inv paid))
    (levels : List (Fin (k+1))) (st : Extended) (old : List ℕ)
    (r : Run (Fin (k+1)) (Reply H κ n)) (requests : ℕ) (hi : inv old st)
    (htry : tryRun n cap draw (fun s j paid => some (ctl s j paid)) levels (erase st) old =
        some (r,requests))
    (ha : PaidArrivals born old r) :
    ControlsAgree n cap draw erase ctl online levels st old := by
  induction levels generalizing st old r requests with
  | nil => trivial
  | cons l later ih =>
    cases hband : tryBand old (draw l old) (cap-old.length) 0 (n-old.length) 0 with
    | none => simp [ControlsAgree, hband]
    | some band =>
      rcases band with ⟨out,used⟩
      cases out with
      | dense bought trigger => simp [ControlsAgree, hband]
      | complete bought =>
        let paid := old.merge bought (· ≤ ·)
        rcases hc : ctl (erase st) l paid with ⟨reply,nextCore⟩
        have hc' : ctl (erase st) l (old.merge bought (· ≤ ·)) = (reply, nextCore) := hc
        simp only [ControlsAgree, hband]
        cases nextCore with
        | none =>
          have hr : Run.completed l paid reply .finished = r := by
            simpa only [tryRun, hband, hc', Option.map_some, Option.some.injEq] using
              congrArg (Option.map Prod.fst) htry
          rw [← hr] at ha
          obtain ⟨reply', next, ho, hc₂, hnext⟩ := step st old paid l hi ha.2.1
          rw [hc, Prod.mk.injEq] at hc₂
          rcases hc₂ with ⟨rfl, hmap⟩
          refine ⟨reply, next, ho, hc.trans (congrArg (Prod.mk reply) hmap), ?_⟩
          cases next with
          | none => simp
          | some s => simp at hmap
        | some core =>
          cases htail : tryRun n cap draw (fun s j rows => some (ctl s j rows)) later core paid with
          | none =>
            have htail' : tryRun n cap draw (fun s j rows => some (ctl s j rows)) later core
                (old.merge bought (· ≤ ·)) = none := htail
            simp [tryRun, hband, hc', htail'] at htry
          | some tail =>
            rcases tail with ⟨tail,more⟩
            have htail' : tryRun n cap draw (fun s j rows => some (ctl s j rows)) later core
                (old.merge bought (· ≤ ·)) = some (tail,more) := htail
            have hr : Run.completed l paid reply tail = r := by
              simpa only [tryRun, hband, hc', htail', Option.map_some, Option.some.injEq] using
                congrArg (Option.map Prod.fst) htry
            rw [← hr] at ha
            obtain ⟨reply', next, ho, hc₂, hnext⟩ := step st old paid l hi ha.2.1
            rw [hc, Prod.mk.injEq] at hc₂
            rcases hc₂ with ⟨rfl, hmap⟩
            refine ⟨reply, next, ho, hc.trans (congrArg (Prod.mk reply) hmap), ?_⟩
            intro s hs
            change next = some s at hs
            subst next
            have he : erase s = core := (Option.some.inj hmap).symm
            refine ih s paid tail more (hnext s rfl) ?_ ha.2.2
            rw [he]
            exact htail

end KVReads.SharedMarks.ChargedSeedCall
