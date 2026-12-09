module

public import KVReads.SharedMarks.ChargedCachedBand

/-! The row's strict head/score table returns its actual dot fee alongside the
mark decisions generated from exactly those scores. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedPayloadCache

open ChargedBF16Call ChargedSeedCall ChargedReader ChargedScores ChargedMarkWork

variable {H : Type} [Fintype H] [DecidableEq H] {n d V k : ℕ}

def scoreVisit (input : Data H (Fin V) n d) (p : Parameters H)
    (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ) (state : OnlineState H n k)
    (j : Fin (k+1)) (heads : List H) (i : Fin n) : Option (RowRecord n k × ℕ) × ℕ :=
  let h := (state.handles i).getD (RowHandle.install j)
  let scores := paidScores input.query (input.poolKey i) input.refKey heads
  let stages := fun (e : H × ChargedExp.Dyadic) =>
    meteredMark d (fixedCap d) k e.2 h.birth j (p.upper e.1)
  let rows := (meteredChecks stages (bits h.birth i) R scores.1 h.cache).map fun (ans,c,fee) =>
    (⟨i,⟨h.birth,c⟩,ans⟩,fee)
  (rows,scores.2)

omit [DecidableEq H] in
theorem scoreVisit_spec (input : Data H (Fin V) n d) (p : Parameters H)
    (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ) (state : OnlineState H n k)
    (j : Fin (k+1)) (heads : List H) (i : Fin n) :
    let r := scoreVisit input p bits R state j heads i
    r.1 = serveRowMetered input p bits R state j heads i ∧ r.2 ≤ heads.length * (33*d*(d.size+525)^2) := by
  refine ⟨?_,(paidScores_spec _ _ _ heads).2⟩
  simp [scoreVisit,serveRowMetered,askPaidRowMetered,Option.map_map,Function.comp_def]

def collectPaid {α β : Type} (f : α → Option β × ℕ) : List α → Option (List β × ℕ)
  | [] => some ([],0)
  | a::as => do
    let r := f a
    let x ← r.1
    let tail ← collectPaid f as
    pure (x::tail.1,r.2+tail.2)

theorem collectPaid_project {α β : Type} (f : α → Option β × ℕ) (qs : List α) :
    (collectPaid f qs).map Prod.fst = collect (fun a => (f a).1) qs := by
  induction qs with
  | nil => rfl
  | cons q qs ih =>
    rcases h : f q with ⟨val,fee⟩
    cases val with
    | none => simp [collectPaid,collect,h]
    | some x =>
      cases ht : collectPaid f qs <;> rw [ht] at ih <;> simp [collectPaid,collect,h,ht,← ih]

theorem collectPaid_bound {α β : Type} (f : α → Option β × ℕ) (qs : List α) (A : ℕ)
    (hf : ∀ x, (f x).2 ≤ A) {r} (hr : collectPaid f qs = some r) : r.2 ≤ qs.length*A := by
  induction qs generalizing r with
  | nil => simp [collectPaid] at hr; subst r; simp
  | cons x xs ih =>
    cases hc : (f x).1 with
    | none => simp [collectPaid,hc] at hr
    | some a =>
      cases ht : collectPaid f xs with
      | none => simp [collectPaid,hc,ht] at hr
      | some rest =>
        simp [collectPaid,hc,ht] at hr
        subst r
        have hrest := ih ht
        simpa [Nat.add_mul,Nat.add_comm] using Nat.add_le_add (hf x) hrest

def fundedBand (input : Data H (Fin V) n d) (p : Parameters H) (order : List H)
    (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ) (st : OnlineState H n k)
    (old : Store n d V) (j : Fin (k+1)) (paid : List ℕ) : Option (Band H n d V k × ℕ) := do
  let heads := order.filter fun h => h ∈ st.core.active
  let rows := paidFinRows n paid
  let keys := buyKeys input rows old
  let result ← collectPaid (scoreVisit (inputView input keys.1) p bits R st j heads) rows
  let served := result.1
  let records := served.map Prod.fst
  let values := buyValues input (allHits heads records rows) keys.1
  return (⟨values.1,heads,records,served.map (fun e => (e.1.row,e.2)),keys.2,values.2⟩,result.2)

theorem fundedBand_project (input : Data H (Fin V) n d) (p : Parameters H) (order : List H)
    (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ) (st : OnlineState H n k)
    (old : Store n d V) (j : Fin (k+1)) (paid : List ℕ) :
    (fundedBand input p order bits R st old j paid).map Prod.fst =
      prepareBand input p order bits R st old j paid := by
  let heads := order.filter (fun h => h ∈ st.core.active)
  let rows := paidFinRows n paid
  let data := inputView input (buyKeys input rows old).1
  let service := scoreVisit data p bits R st j heads
  have h := (collectPaid_project service rows).trans
    (collect_congr _ (serveRowMetered data p bits R st j heads) rows (fun i _ => (scoreVisit_spec ..).1))
  dsimp only [fundedBand,prepareBand]
  rw [← h]
  cases collectPaid service rows with
  | none => rfl
  | some r => rfl

theorem fundedBand_score (input : Data H (Fin V) n d) (p : Parameters H) (order : List H)
    (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ) (st : OnlineState H n k)
    (old : Store n d V) (j : Fin (k+1)) (paid : List ℕ) {b score}
    (hb : fundedBand input p order bits R st old j paid = some (b,score)) :
    score ≤ (paidFinRows n paid).length * ((order.filter (· ∈ st.core.active)).length * (33*d*(d.size+525)^2)) := by
  let heads := order.filter (fun h => h ∈ st.core.active)
  let rows := paidFinRows n paid
  let data := inputView input (buyKeys input rows old).1
  let service := scoreVisit data p bits R st j heads
  dsimp only [fundedBand] at hb
  change (Option.bind (collectPaid service rows) _) = _ at hb
  cases hg : collectPaid service rows with
  | none => rw [hg] at hb; contradiction
  | some r =>
    rw [hg] at hb
    have hscore : r.2 = score := congrArg Prod.snd (Option.some.inj hb)
    rw [← hscore]
    exact collectPaid_bound service rows _ (fun i => (scoreVisit_spec data p bits R st j heads i).2) hg

end KVReads.SharedMarks.ChargedPayloadCache

