module

public import KVReads.SharedMarks.ChargedPacketControl

/-! Dispatch the packets that actually issued. The dense supplier materializes
one shared pool image only when the call reaches the dense path. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedPacketReader

open ChargedReader ChargedSeedCall ChargedDiscovery

variable {H V n : ℕ} {L S A B : Type*}

def projectRun (f : A → B) : Run L A → Run L B
  | .finished => .finished
  | .overrun j old bought i => .overrun j old bought i
  | .completed j paid r tail => .completed j paid (f r) (projectRun f tail)

inductive Selection (V : ℕ) where
  | missing
  | sparse (packet : Packet V)
  | dense

def select (h : Fin H) : Run L (Frame H V n) → Selection V
  | .finished => .missing
  | .overrun .. => .dense
  | .completed _ _ frame tail =>
    match (frame.heads.get h).issued with
    | some packet => .sparse packet
    | none => select h tail

def hasOverrun : Run L A → Bool
  | .finished => false
  | .overrun .. => true
  | .completed _ _ _ tail => hasOverrun tail

theorem selected_dense_overrun (h : Fin H) (t : Run L (Frame H V n)) (hc : select h t=.dense) :
    hasOverrun t=true := by
  induction t with
  | finished => cases hc
  | overrun => rfl
  | completed j paid f tail ih =>
    cases he : (f.heads.get h).issued with
    | none => exact ih (by simpa [select,he] using hc)
    | some p => simp [select,he] at hc

def Selection.resume (s : Selection V) (runDense : Unit → Option (Packet V)) : Option (Packet V) × ℕ :=
  match s with
  | .missing => (none,0)
  | .sparse p => (some p,0)
  | .dense =>
    match runDense () with
    | none => (none,0)
    | some p => (some p,p.work)

/-- No dense row is materialized when a completed sparse trace has no overrun.
Across an overrun, previously issued heads keep their stored packet. -/
def dispatch (load : Unit → A) (dense : A → Fin H → Packet V)
    (trace : Option (Run L (Frame H V n))) : Table (Option (Packet V) × ℕ) H :=
  if trace.elim true hasOverrun then
    let data := load ()
    Table.ofFn H fun h => (trace.elim .dense (select h)).resume (fun _ => some (dense data h))
  else Table.ofFn H fun h => (trace.elim .dense (select h)).resume (fun _ => none)

theorem dispatch_get (load : Unit → A) (dense : A → Fin H → Packet V)
    (trace : Option (Run L (Frame H V n))) (h : Fin H) :
    (dispatch load dense trace).get h=(trace.elim .dense (select h)).resume (fun _ => some (dense (load ()) h)) := by
  cases trace with
  | none => simp [dispatch]
  | some t =>
    cases ov : hasOverrun t with
    | true => simp [dispatch,ov]
    | false =>
      simp only [dispatch,Option.elim_some,ov,Bool.false_eq_true,ite_false,Table.get_ofFn]
      cases hs : select h t with
      | missing | sparse => rfl
      | dense => exact (Bool.false_ne_true (ov.symm.trans (selected_dense_overrun h t hs))).elim

theorem select_word_fee (dense : Fin H → Packet V) (h : Fin H) (t : Run L (Frame H V n)) :
    let result := (select h t).resume (fun _ => some (dense h))
    result.1.map Packet.word = output (fun h => (dense h).word) h (projectRun Frame.reply t) ∧
      result.2 = if denseFor h (projectRun Frame.reply t) then (dense h).work else 0 := by
  induction t with
  | finished | overrun => exact ⟨rfl,rfl⟩
  | completed j paid frame tail ih =>
    cases hs : (frame.heads.get h).issued with
    | none => simpa [select,hs,projectRun,output,denseFor,Frame.reply] using ih
    | some p => simp [select,hs,projectRun,output,denseFor,Frame.reply,Selection.resume]

theorem dispatch_spec (load : Unit → A) (dense : A → Fin H → Packet V)
    (trace : Option (Run L (Frame H V n))) (h : Fin H) :
    let out := (dispatch load dense trace).get h
    let expected := fun head => (dense (load ()) head).word
    out.1.map Packet.word = trace.elim (some (expected h)) (fun t => output expected h (projectRun Frame.reply t)) ∧
      out.2 = if trace.elim true (fun t => denseFor h (projectRun Frame.reply t)) then (dense (load ()) h).work else 0 := by
  dsimp only
  rw [dispatch_get]
  cases trace with
  | none => exact ⟨rfl,rfl⟩
  | some t => exact select_word_fee (dense (load ())) h t

/-- The erased all-fuel loop has exactly the same abort, sparse or fallback
outcome and request count, with the projected reply at each completed band. -/
theorem tryRun_project {L S A B : Type} (n cap : ℕ) (draw : L → List ℕ → ℕ → ℕ → Option ℕ)
    (ctl : S → L → List ℕ → Option (A × Option S)) (plain : S → L → List ℕ → Option (B × Option S))
    (er : A → B) (hc : ∀ st l paid, (ctl st l paid).map (fun x => (er x.1,x.2))=plain st l paid)
    (levels : List L) (st : S) (old : List ℕ) :
    (ChargedBits.tryRun n cap draw ctl levels st old).map (fun x => (projectRun er x.1,x.2)) =
      ChargedBits.tryRun n cap draw plain levels st old := by
  induction levels generalizing st old with
  | nil => rfl
  | cons l ls ih =>
    simp only [ChargedBits.tryRun]
    cases hb : ChargedBits.tryBand old (draw l old) (cap-old.length) 0 (n-old.length) 0 with
    | none => rfl
    | some b =>
      rcases b with ⟨funded,used⟩
      cases funded with
      | dense bought trigger => rfl
      | complete bought =>
        dsimp only
        let paid := old.merge bought (· ≤ ·)
        have he := hc st l paid
        cases hs : ctl st l paid with
        | none =>
          rw [hs] at he
          dsimp only [paid] at hs he
          rw [←he]
          rfl
        | some pair =>
          rcases pair with ⟨r,next⟩
          rw [hs] at he
          dsimp only [Option.map] at he
          dsimp only [paid] at hs he
          rw [←he]
          cases next with
          | none => rfl
          | some st' =>
            dsimp only
            have ht := ih st' paid
            cases h : ChargedBits.tryRun n cap draw ctl ls st' paid <;>
              (rw [h] at ht; dsimp only [paid] at ht h; rw [←ht]; rfl)

end KVReads.SharedMarks.ChargedPacketReader
