module

public import KVReads.SharedMarks.ChargedPacketDispatch
public import KVReads.SharedMarks.ChargedMeteredRun

/-! Erasing a successful metered execution recovers the finite-fuel
specification, including its failure case. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedPacketReader

open ChargedBits ChargedDiscovery ChargedSeedCall

variable {L S T A B : Type}

theorem tryMeteredRun_project (n cap : ℕ) (draw : L → List ℕ → ℕ → ℕ → Option (ℕ × ℕ))
    (ctl : S → L → List ℕ → Option (A × Option S)) (plain : T → L → List ℕ → Option (B × Option T))
    (es : S → T) (er : A → B) (valid : S → Prop)
    (hc : ∀ st, valid st → ∀ l paid, (ctl st l paid).map (fun x => (er x.1,x.2.map es))=plain (es st) l paid)
    (hn : ∀ st, valid st → ∀ l paid r t, ctl st l paid=some (r,some t) → valid t)
    (levels : List L) (st : S) (old : List ℕ) (hs : valid st) :
    (tryMeteredRun n cap draw ctl levels st old).map
      (fun x => (projectRun er (replayVisits x.1),x.2.length)) =
      tryRun n cap (fun l xs j m => (draw l xs j m).map Prod.fst) plain levels (es st) old := by
  induction levels generalizing st old with
  | nil => rfl
  | cons l ls ih =>
    let b := cap-old.length
    let m := n-old.length
    have he := tryMeteredBand_projection l old (draw l old) b 0 m 0
    cases hb : tryMeteredBand l old (draw l old) b 0 m 0 with
    | none =>
      rw [hb] at he
      dsimp only [b,m] at he hb
      rw [tryMeteredRun,tryRun,←he,hb]
      rfl
    | some band =>
      rw [hb] at he
      simp only [Option.map_some] at he
      dsimp only [b,m] at he hb
      rw [tryMeteredRun,tryRun,←he,hb]
      dsimp only [bind,Option.bind]
      cases ho : band.funded with
      | dense bought trigger => rfl
      | complete bought =>
        dsimp only
        let paid := old.merge bought (·≤·)
        have hp := hc st hs l paid
        cases hr : ctl st l paid with
        | none =>
          rw [hr] at hp
          dsimp only [paid] at hp
          rw [←hp]
          rfl
        | some pair =>
          rcases pair with ⟨r,next⟩
          rw [hr] at hp
          simp only [Option.map_some] at hp
          dsimp only [paid] at hp
          rw [←hp]
          cases next with
          | none => rfl
          | some t =>
            simp only [Option.map_some]
            have ht := ih t paid (hn st hs l paid r t hr)
            cases hv : tryMeteredRun n cap draw ctl ls t paid with
            | none =>
              rw [hv] at ht
              dsimp only [paid] at ht
              rw [←ht]
              rfl
            | some logs =>
              rw [hv] at ht
              simp only [Option.map_some] at ht
              dsimp only [paid] at ht
              rw [←ht]
              simp [replayVisits,projectRun,Visit.paid]

theorem projectRun_comp (f : A → B) (g : B → T) (t : Run L A) :
    projectRun g (projectRun f t)=projectRun (fun a => g (f a)) t := by
  induction t with
  | finished | overrun => rfl
  | completed l rows r tail ih => simp only [projectRun,ih]

end KVReads.SharedMarks.ChargedPacketReader
