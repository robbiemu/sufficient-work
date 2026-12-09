module

public import KVReads.SharedMarks.ChargedTraceChecks
public import KVReads.SharedMarks.ChargedFixedTariffs

/-! Instrumented rank and state snapshots of the same streaming run. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedSeedCall

open ChargedDiscovery

structure RankedBand where
  result : Funded
  requests : ℕ
  ranks : List ℕ

/-- Each successful gap records its exact complement rank before lifting,
including the rank that triggers the cap. -/
def rankedBand (old : List ℕ) (draw : ℕ → ℕ → ℕ) :
    ℕ → ℕ → ℕ → ℕ → RankedBand
  | budget, pos, remaining, request =>
    if remaining=0 then ⟨.complete [],0,[]⟩ else
      let g := draw request remaining
      if g<remaining then
        let rank := pos+g
        let row := liftRank old rank
        match budget with
        | 0 => ⟨.dense [] row,1,[rank]⟩
        | b+1 =>
          let tail := rankedBand old draw b (rank+1) (remaining-(g+1)) (request+1)
          ⟨tail.result.prepend row,tail.requests+1,rank::tail.ranks⟩
      else ⟨.complete [],1,[]⟩
termination_by budget => budget

theorem rankedBand_spec (old : List ℕ) (draw : ℕ → ℕ → ℕ) (budget pos remaining request : ℕ) :
    let v := rankedBand old draw budget pos remaining request
    (v.result,v.requests) = streamBand old draw budget pos remaining request ∧ v.ranks.length ≤ budget+1 := by
  induction budget generalizing pos remaining request with
  | zero =>
    by_cases hr : remaining=0 <;> by_cases hg : draw request remaining<remaining <;>
      simp [rankedBand,streamBand,hr,hg]
  | succ b ih =>
    by_cases hr : remaining=0
    · simp [rankedBand,streamBand,hr]
    by_cases hg : draw request remaining<remaining
    · let rank := pos+draw request remaining
      let rest := remaining-(draw request remaining+1)
      let t := rankedBand old draw b (rank+1) rest (request+1)
      obtain ⟨he,hl⟩ := ih (rank+1) rest (request+1)
      rw [rankedBand,streamBand]
      simp only [hr,hg,↓reduceIte,List.length_cons]
      rw [← he]
      exact ⟨rfl,Nat.succ_le_succ hl⟩
    · simp [rankedBand,streamBand,hr,hg]

structure Visit (Level State Reply : Type*) where
  level : Level
  state : State
  old : List ℕ
  ranks : List ℕ
  bought : List ℕ
  outcome : Sum ℕ Reply

def Visit.paid {L S R : Type*} (v : Visit L S R) : List ℕ := v.old.merge v.bought (·≤·)

variable {Level State Reply : Type*}

def visits (n cap : ℕ) (draw : Level → List ℕ → ℕ → ℕ → ℕ)
    (control : PaidControl Level State Reply) : List Level → State → List ℕ → List (Visit Level State Reply)
  | [],_,_ => []
  | l::ls,state,old =>
    let v := rankedBand old (draw l old) (cap-old.length) 0 (n-old.length) 0
    match v.result with
    | .dense bought trigger => [⟨l,state,old,v.ranks,bought,.inl trigger⟩]
    | .complete bought =>
      let paid := old.merge bought (·≤·)
      let step := control state l paid
      ⟨l,state,old,v.ranks,bought,.inr step.1⟩ ::
        match step.2 with
        | none => []
        | some next => visits n cap draw control ls next paid

def replayVisits : List (Visit Level State Reply) → Run Level Reply
  | [] => .finished
  | v::rest => match v.outcome with
    | .inl trigger => .overrun v.level v.old v.bought trigger
    | .inr reply => .completed v.level v.paid reply (replayVisits rest)

theorem replayVisits_stream (n cap : ℕ) (draw : Level → List ℕ → ℕ → ℕ → ℕ)
    (control : PaidControl Level State Reply) (levels : List Level) (state : State) (old : List ℕ) :
    replayVisits (visits n cap draw control levels state old) = (runStream n cap draw control levels state old).1 := by
  induction levels generalizing state old with
  | nil => rfl
  | cons l ls ih =>
    let v := rankedBand old (draw l old) (cap-old.length) 0 (n-old.length) 0
    have he : (v.result,v.requests) = _ := (rankedBand_spec old (draw l old) (cap-old.length) 0 (n-old.length) 0).1
    simp only [visits,runStream,← he]
    change replayVisits (match v.result with | .dense .. => _ | .complete .. => _) =
      ((match v.result with | .dense .. => _ | .complete .. => _) : Run Level Reply × ℕ).1
    cases ho : v.result with
    | dense bought trigger => rfl
    | complete bought =>
      let paid := old.merge bought (·≤·)
      rcases hs : control state l paid with ⟨reply,opt⟩
      change replayVisits (_ :: (match (control state l paid).2 with | none => [] | some next => _)) = _
      cases opt with
      | none => simp [hs,paid,replayVisits,Visit.paid] at *
      | some next => simpa [hs,paid,replayVisits,Visit.paid] using congrArg (Run.completed l paid reply) (ih next paid)

theorem visits_funded (n cap : ℕ) (draw : Level → List ℕ → ℕ → ℕ → ℕ)
    (ctl : PaidControl Level State Reply) (I : State → List ℕ → Prop)
    (next_ok : ∀ s l old bought t, I s old → (ctl s l (old.merge bought (·≤·))).2 = some t →
      I t (old.merge bought (·≤·)))
    (levels : List Level) (state : State) (old : List ℕ) (hs : I state old) (hold : old.length≤cap) :
    let vs := visits n cap draw ctl levels state old
    vs.length ≤ levels.length ∧ ∀ v ∈ vs,
      I v.state v.old ∧ v.old.length≤cap ∧ v.ranks.length≤cap+1 ∧ v.paid.length≤cap := by
  induction levels generalizing state old with
  | nil => simp [visits]
  | cons l ls ih =>
    let b := rankedBand old (draw l old) (cap-old.length) 0 (n-old.length) 0
    obtain ⟨he,hr⟩ := rankedBand_spec old (draw l old) (cap-old.length) 0 (n-old.length) 0
    have hcost := streamBand_cost old (draw l old) (cap-old.length) 0 (n-old.length) 0
    rw [← he] at hcost
    change (match b.result with | .complete bought => _ | .dense bought _ => _) at hcost
    have hrank : b.ranks.length≤cap+1 := hr.trans (Nat.succ_le_succ (Nat.sub_le ..))
    simp only [visits]
    change ((match b.result with | .dense .. => _ | .complete .. => _) : List (Visit Level State Reply)).length ≤ _ ∧
      ∀ v ∈ ((match b.result with | .dense .. => _ | .complete .. => _) : List (Visit Level State Reply)), _
    cases ho : b.result with
    | dense bought trigger =>
      rw [ho] at hcost
      have hb : (old.merge bought (·≤·)).length ≤ cap := by rw [List.length_merge]; omega
      simpa [Visit.paid] using And.intro (Nat.succ_le_succ (Nat.zero_le ls.length)) ⟨hs,hold,hrank,by simpa using hb⟩
    | complete bought =>
      rw [ho] at hcost
      let paid := old.merge bought (·≤·)
      have hb : paid.length ≤ cap := by dsimp [paid]; rw [List.length_merge]; omega
      rcases ht : ctl state l paid with ⟨r,opt⟩
      change (_ :: (match (ctl state l paid).2 with | none => [] | some next => _)).length ≤ _ ∧
        ∀ v ∈ (_ :: (match (ctl state l paid).2 with | none => [] | some next => _)), _
      rw [ht]
      cases opt with
      | none => simpa [Visit.paid] using And.intro (Nat.succ_le_succ (Nat.zero_le ls.length)) ⟨hs,hold,hrank,by simpa [paid] using hb⟩
      | some t =>
        have ht' : (ctl state l paid).2 = some t := by rw [ht]
        obtain ⟨hl,hv⟩ := ih t paid (next_ok state l old bought t hs ht') hb
        refine ⟨Nat.succ_le_succ hl,?_⟩
        intro v hm
        obtain h|h := List.mem_cons.mp hm
        · subst v; exact ⟨hs,hold,hrank,hb⟩
        · exact hv v h


theorem visits_control (n cap : ℕ) (draw : Level → List ℕ → ℕ → ℕ → ℕ)
    (ctl : PaidControl Level State Reply) (levels : List Level) (state : State) (old : List ℕ)
    (v : Visit Level State Reply) (hv : v ∈ visits n cap draw ctl levels state old)
    (r : Reply) (hr : v.outcome = .inr r) : (ctl v.state v.level v.paid).1 = r := by
  induction levels generalizing state old with
  | nil => simp [visits] at hv
  | cons j js ih =>
    simp only [visits] at hv
    split at hv
    · simp only [List.mem_singleton] at hv
      subst v
      contradiction
    · obtain h|h := List.mem_cons.mp hv
      · subst v
        exact Sum.inr.inj hr
      · split at h
        · simp at h
        · exact ih _ _ h

end KVReads.SharedMarks.ChargedSeedCall
