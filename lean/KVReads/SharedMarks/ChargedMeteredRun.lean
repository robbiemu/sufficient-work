module

public import KVReads.SharedMarks.ChargedLiveTariffTrace
public import KVReads.SharedMarks.ChargedMeteredGap
public import KVReads.SharedMarks.ChargedBitsOnline

/-! A successful funded run preserves the decisions, bills and addresses
from the same calls to the online controllers. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedBits

open ChargedDiscovery ChargedSeedCall

structure GapAttempt (Level : Type*) where
  level : Level
  serial : ℕ
  remaining : ℕ
  gap : ℕ
  fee : ℕ
  rankSteps : ℕ

def GapAttempt.slot {L : Type*} (a : GapAttempt L) := (a.level, a.serial, a.remaining)

structure MeteredBand (Level : Type*) where
  funded : Funded
  ranks : List ℕ
  attempts : List (GapAttempt Level)

variable {Level State Reply : Type}

def tryMeteredBand (level : Level) (old : List ℕ) (draw : ℕ → ℕ → Option (ℕ × ℕ)) :
    ℕ → ℕ → ℕ → ℕ → Option (MeteredBand Level)
  | budget, pos, remaining, serial => do
    if remaining = 0 then return ⟨.complete [], [], []⟩
    let (gap, fee) ← draw serial remaining
    if gap < remaining then
      let rank := pos + gap
      let (row, steps) := scanRank old rank
      let attempt := ⟨level, serial, remaining, gap, fee, steps⟩
      match budget with
      | 0 => return ⟨.dense [] row, [rank], [attempt]⟩
      | b+1 =>
        let tail ← tryMeteredBand level old draw b (rank+1) (remaining-(gap+1)) (serial+1)
        return ⟨tail.funded.prepend row, rank :: tail.ranks, attempt :: tail.attempts⟩
    else return ⟨.complete [], [], [⟨level, serial, remaining, gap, fee, 0⟩]⟩
termination_by budget => budget

def tryMeteredRun (n cap : ℕ) (draw : Level → List ℕ → ℕ → ℕ → Option (ℕ × ℕ))
    (ctl : State → Level → List ℕ → Option (Reply × Option State)) :
    List Level → State → List ℕ → Option
      (List (Visit Level State Reply) × List (GapAttempt Level))
  | [], _, _ => some ([], [])
  | l::ls, state, old => do
    let band ← tryMeteredBand l old (draw l old) (cap-old.length) 0 (n-old.length) 0
    match band.funded with
    | .dense bought trigger => return ([⟨l,state,old,band.ranks,bought,.inl trigger⟩], band.attempts)
    | .complete bought =>
      let paid := old.merge bought (· ≤ ·)
      let (reply, next) ← ctl state l paid
      let visit := ⟨l,state,old,band.ranks,bought,.inr reply⟩
      match next with
      | none => return ([visit], band.attempts)
      | some s =>
        let tail ← tryMeteredRun n cap draw ctl ls s paid
        return (visit :: tail.1, band.attempts ++ tail.2)

theorem tryMeteredBand_projection (l : Level) (old : List ℕ) (draw : ℕ → ℕ → Option (ℕ × ℕ))
    (b pos m j : ℕ) :
    (tryMeteredBand l old draw b pos m j).map (fun v => (v.funded, v.attempts.length)) =
      tryBand old (fun i r => (draw i r).map Prod.fst) b pos m j := by
  induction b generalizing pos m j with
  | zero =>
    rw [tryMeteredBand, tryBand]
    by_cases hm : m=0
    · simp [hm]
    cases hd : draw j m with
    | none => simp [hm]
    | some result =>
      rcases result with ⟨g,f⟩
      by_cases hg : g < m <;> simp [hm, hg]
  | succ b ih =>
    rw [tryMeteredBand, tryBand]
    by_cases hm : m=0
    · simp [hm]
    cases hd : draw j m with
    | none => simp [hm]
    | some result =>
      rcases result with ⟨g,f⟩
      by_cases hg : g < m
      · have he := ih (pos+g+1) (m-(g+1)) (j+1)
        cases ht : tryMeteredBand l old draw b (pos+g+1) (m-(g+1)) (j+1) <;>
          simp [hm, hg, ht, ← he]
      · simp [hm, hg]

private theorem tryMeteredBand_sound (l : Level) (old : List ℕ) (draw : ℕ → ℕ → Option (ℕ × ℕ))
    (e : ℕ → ℕ → ℕ) (n : ℕ) (he : ∀ j < n+1, ∀ m ≤ n, (draw j m).map Prod.fst = some (e j m))
    (b pos m j : ℕ) (hm : j+m ≤ n) :
    ∃ v, tryMeteredBand l old draw b pos m j = some v ∧
      v.funded = (rankedBand old e b pos m j).result ∧
      v.ranks = (rankedBand old e b pos m j).ranks ∧
      v.attempts.map GapAttempt.slot = (bandRequests e b m j).map (Prod.mk l) ∧
      (∀ a ∈ v.attempts, a.level = l ∧ draw a.serial a.remaining = some (a.gap,a.fee)) ∧
      (v.attempts.map GapAttempt.rankSteps).sum = (v.ranks.map (fun r => (scanRank old r).2)).sum := by
  induction b generalizing pos m j with
  | zero =>
    by_cases hm0 : m=0
    · exact ⟨⟨.complete [], [], []⟩,by simp [tryMeteredBand, rankedBand, bandRequests, hm0]⟩
    obtain ⟨val, hd, hval⟩ := Option.map_eq_some_iff.mp (he j (by omega) m (by omega))
    rcases val with ⟨g,f⟩
    change g = e j m at hval
    subst g
    by_cases hg : e j m < m
    · let rank := pos + e j m
      refine ⟨⟨.dense [] (liftRank old rank), [rank], [⟨l,j,m,e j m,f,(scanRank old rank).2⟩]⟩, ?_⟩
      simp [tryMeteredBand, rankedBand, bandRequests, hm0, hd, hg, GapAttempt.slot, rank]
    · refine ⟨⟨.complete [], [], [⟨l,j,m,e j m,f,0⟩]⟩, ?_⟩
      rw [tryMeteredBand, rankedBand, bandRequests]
      simp [hm0, hd, hg, GapAttempt.slot]
  | succ b ih =>
    by_cases hm0 : m=0
    · exact ⟨⟨.complete [], [], []⟩,by simp [tryMeteredBand, rankedBand, bandRequests, hm0]⟩
    obtain ⟨val, hd, hval⟩ := Option.map_eq_some_iff.mp (he j (by omega) m (by omega))
    rcases val with ⟨g,f⟩
    change g = e j m at hval
    subst g
    by_cases hg : e j m < m
    · obtain ⟨t, ht, hfunded, hranks, hslots, hs, hc⟩ :=
        ih (pos+e j m+1) (m-(e j m+1)) (j+1) (by omega)
      let rank := pos+e j m
      let attempt : GapAttempt Level := ⟨l,j,m,e j m,f,(scanRank old rank).2⟩
      refine ⟨⟨t.funded.prepend (liftRank old rank), rank :: t.ranks, attempt :: t.attempts⟩,
        ?_, ?_, ?_, ?_, ?_, ?_⟩
      · rw [tryMeteredBand]
        simp [hm0, hd, hg, ht, rank, attempt]
      · rw [rankedBand]
        simp [hm0, hg, hfunded, rank]
      · rw [rankedBand]
        simp [hm0, hg, hranks, rank]
      · simp [bandRequests, hm0, hg, GapAttempt.slot, hslots, attempt]
      · intro a ha
        rcases List.mem_cons.mp ha with rfl | ha
        · exact ⟨rfl,hd⟩
        · exact hs a ha
      · simp [hc,attempt]
    · refine ⟨⟨.complete [], [], [⟨l,j,m,e j m,f,0⟩]⟩, ?_⟩
      rw [tryMeteredBand, rankedBand, bandRequests]
      simp [hm0, hd, hg, GapAttempt.slot]


def eraseVisit {S R : Type} (es : State → S) (er : Reply → R)
    (v : Visit Level State Reply) : Visit Level S R :=
  ⟨v.level, es v.state, v.old, v.ranks, v.bought, v.outcome.map id er⟩

def projectControl {R : Type} (er : Reply → R) (ctl : PartialControl Level State Reply) :
    PartialControl Level State R :=
  fun st l paid => (ctl st l paid).map (fun r => (er r.1, r.2))

/-- The metered run has the specification's funded visits and the exact gap
slots on each such visit. Every billed gap is a returned machine result. -/
theorem tryMeteredRun_sound {S R : Type} (n cap : ℕ)
    (draw : Level → List ℕ → ℕ → ℕ → Option (ℕ × ℕ))
    (actual : PartialControl Level State Reply) (e : Level → List ℕ → ℕ → ℕ → ℕ)
    (ideal : PaidControl Level S R) (es : State → S) (er : Reply → R)
    (hdraw : ∀ l old j, j < n+1 → ∀ m ≤ n, (draw l old j m).map Prod.fst = some (e l old j m))
    (levels : List Level) (st : State) (old : List ℕ)
    (hctl : ControlsAgree n cap (fun l xs j m => (draw l xs j m).map Prod.fst)
      es ideal (projectControl er actual) levels st old) :
    ∃ result, tryMeteredRun n cap draw actual levels st old = some result ∧
      result.1.map (eraseVisit es er) = visits n cap e ideal levels (es st) old ∧
      result.2.map GapAttempt.slot = runRequests n cap e ideal levels (es st) old ∧
      (∀ a ∈ result.2, ∃ xs, draw a.level xs a.serial a.remaining = some (a.gap,a.fee)) ∧
      (result.2.map GapAttempt.rankSteps).sum =
        (result.1.map (fun v => (v.ranks.map (fun r => (scanRank v.old r).2)).sum)).sum := by
  induction levels generalizing st old with
  | nil => exact ⟨([], []),rfl,rfl,rfl,by simp,rfl⟩
  | cons l ls ih =>
    let b := cap - old.length
    let m := n - old.length
    obtain ⟨band, hband, hv, hr, ha, hfee, hsteps⟩ := tryMeteredBand_sound l old
      (draw l old) (e l old) n (hdraw l old) b 0 m 0 (by dsimp [m]; omega)
    have hplain : tryBand old (fun j u => (draw l old j u).map Prod.fst) b 0 m 0 =
        some (band.funded,band.attempts.length) :=
      (tryMeteredBand_projection l old (draw l old) b 0 m 0).symm.trans (by rw [hband]; rfl)
    have hstream := (rankedBand_spec old (e l old) b 0 m 0).1
    dsimp only [b,m] at hband hv hr ha hplain hstream
    cases hout : band.funded with
    | dense bought trigger =>
      let v : Visit Level State Reply := ⟨l,st,old,band.ranks,bought,.inl trigger⟩
      refine ⟨([v],band.attempts), ?_, ?_, ?_, ?_, ?_⟩
      · rw [tryMeteredRun]
        simp [hband, hout, v]
      · rw [visits]
        simp [← hv, ← hr, hout, v, eraseVisit]
      · rw [runRequests, ← hstream]
        simp [← hv, hout, nextRequestState, ha]
      · intro a hm
        obtain ⟨hl,hd⟩ := hfee a hm
        exact ⟨old,hl ▸ hd⟩
      · simp [v,hsteps]
    | complete bought =>
      let paid := old.merge bought (· ≤ ·)
      have hactive := hctl
      rw [ControlsAgree, hplain, hout] at hactive
      obtain ⟨r,next,hrun,hideal,hafter⟩ := hactive
      change (actual st l paid).map (fun x => (er x.1,x.2)) = some (r,next) at hrun
      obtain ⟨pair,hpair,hfields⟩ := Option.map_eq_some_iff.mp hrun
      rcases pair with ⟨reply,option⟩
      change (er reply,option) = (r,next) at hfields
      obtain ⟨hreply,hn⟩ := Prod.mk.inj hfields
      subst r
      subst next
      let v : Visit Level State Reply := ⟨l,st,old,band.ranks,bought,.inr reply⟩
      change ideal (es st) l paid = (er reply,option.map es) at hideal
      dsimp only [paid] at hideal hpair
      cases option with
      | none =>
        refine ⟨([v],band.attempts), ?_, ?_, ?_, ?_, ?_⟩
        · rw [tryMeteredRun]
          simp [hband, hout, hpair, v]
        · rw [visits]
          simp [← hv, ← hr, hout, hideal, v, eraseVisit]
        · rw [runRequests, ← hstream]
          simp [← hv, hout, nextRequestState, hideal, ha]
        · intro a hm
          obtain ⟨hl,hd⟩ := hfee a hm
          exact ⟨old,hl ▸ hd⟩
        · simp [v,hsteps]
      | some next =>
        obtain ⟨tail,ht,hvis,hatt,hs,hsteps'⟩ := ih next paid (hafter next rfl)
        dsimp only [paid] at ht hvis hatt
        refine ⟨(v :: tail.1, band.attempts ++ tail.2), ?_, ?_, ?_, ?_, ?_⟩
        · rw [tryMeteredRun]
          simp [hband, hout, hpair, ht, v]
        · rw [visits]
          simp [← hv, ← hr, hout, hideal, v, eraseVisit, hvis]
        · rw [runRequests, ← hstream]
          simp [← hv, hout, nextRequestState, hideal, ha, hatt]
        · intro a hm
          rcases List.mem_append.mp hm with hm | hm
          · obtain ⟨hl,hd⟩ := hfee a hm
            exact ⟨old,hl ▸ hd⟩
          · exact hs a hm
        · simp [v,hsteps,hsteps']

end KVReads.SharedMarks.ChargedBits
