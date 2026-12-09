module

public import KVReads.SharedMarks.ChargedPayloadCache

/-! One fully funded sparse band with persistent raw payloads. Its report
carries the individual local mark charges and both physical purchase lists. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedPayloadCache

open ChargedBF16Call ChargedReader ChargedSeedCall ChargedDiscovery
open KVReads.Moments.Parity (FiniteBF16)

def collect {α β : Type*} (f : α → Option β) : List α → Option (List β)
  | [] => some []
  | a::as => do
    let x ← f a
    let xs ← collect f as
    pure (x::xs)

theorem collect_congr {α β : Type*} (f g : α → Option β) (rows : List α)
    (h : ∀ i ∈ rows, f i = g i) : collect f rows = collect g rows := by
  induction rows with
  | nil => rfl
  | cons a as ih =>
    rw [collect,collect,h a List.mem_cons_self,ih (fun i hi => h i (List.mem_cons_of_mem _ hi))]

theorem collect_project {n k : ℕ} (f : Fin n → Option (RowRecord n k × ℕ))
    (g : Fin n → Option (RowRecord n k)) (rows : List (Fin n)) (h : ∀ i ∈ rows, (f i).map Prod.fst = g i) :
    (collect f rows).map (List.map Prod.fst) = gatherRows g rows := by
  induction rows with
  | nil => rfl
  | cons a as ih =>
    rw [collect,gatherRows,← h a List.mem_cons_self]
    cases hf : f a with
    | none => rfl
    | some first =>
      dsimp only [Option.map,bind,Option.bind]
      rw [← ih (fun i hi => h i (List.mem_cons_of_mem _ hi))]
      cases collect f as with
      | none => rfl
      | some rest => rfl

def answers {H : Type*} [DecidableEq H] {n k : ℕ} (heads : List H) (rs : List (RowRecord n k)) :
    H → Fin n → Bool := fun h i => ((findRow rs i).map fun r => answerAt heads r.answers h).getD false

def allHits {H : Type*} [DecidableEq H] {n k : ℕ} (heads : List H) (rs : List (RowRecord n k))
    (rows : List (Fin n)) : List (Fin n) :=
  rows.filter fun i => heads.any fun h => answers heads rs h i

theorem allHits_mem {H : Type*} [DecidableEq H] {n k : ℕ} (heads : List H) (rs : List (RowRecord n k))
    (rows : List (Fin n)) (i : Fin n) :
    i ∈ allHits heads rs rows ↔ i ∈ rows ∧ ∃ h ∈ heads, answers heads rs h i = true := by
  simp [allHits]

structure Band (H : Type*) (n d V k : ℕ) where
  store : Store n d V
  heads : List H
  records : List (RowRecord n k)
  markFees : List (Fin n × ℕ)
  keyMisses : List (Fin n)
  valueMisses : List (Fin n)

def Band.carry {H : Type*} {n d V k : ℕ} (b : Band H n d V k) (st : State H n) : OnlineState H n k :=
  ⟨st,fun i => (findRow b.records i).map RowRecord.handle⟩

def Band.mask {H : Type*} [DecidableEq H] {n d V k : ℕ} (b : Band H n d V k) : H → Fin n → Bool :=
  answers b.heads b.records

def Band.markWork {H : Type*} {n d V k : ℕ} (b : Band H n d V k) : ℕ :=
  (b.markFees.map Prod.snd).sum

/-- Each paid address batch is handled by a permanent cache. A miss copies a
row just once; all score and output operations receive the copied-word view. -/
def prepareBand {H : Type} [Fintype H] [DecidableEq H] {n d V k : ℕ}
    (input : Data H (Fin V) n d) (p : Parameters H) (order : List H)
    (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ) (st : OnlineState H n k)
    (old : Store n d V) (j : Fin (k+1)) (paid : List ℕ) : Option (Band H n d V k) := do
  let heads := order.filter fun h => h ∈ st.core.active
  let rows := paidFinRows n paid
  let keys := buyKeys input rows old
  let served ← collect (serveRowMetered (inputView input keys.1) p bits R st j heads) rows
  let records := served.map Prod.fst
  let values := buyValues input (allHits heads records rows) keys.1
  return ⟨values.1,heads,records,served.map (fun e : RowRecord n k × ℕ => (e.1.row,e.2)),keys.2,values.2⟩

/-- Concrete cached execution equals the independently metered mark table,
including all failure outcomes and individual per-row fees. -/
theorem prepareBand_eq {H : Type} [Fintype H] [DecidableEq H] {n d V k : ℕ}
    (input : Data H (Fin V) n d) (p : Parameters H) (order : List H)
    (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ) (st : OnlineState H n k)
    (old : Store n d V) (ho : old.Valid input) (j : Fin (k+1)) (paid : List ℕ) :
    prepareBand input p order bits R st old j paid = (do
      let heads := order.filter fun h => h ∈ st.core.active
      let rows := paidFinRows n paid
      let keys := buyKeys input rows old
      let served ← collect (serveRowMetered input p bits R st j heads) rows
      let records := served.map Prod.fst
      let values := buyValues input (allHits heads records rows) keys.1
      return ⟨values.1,heads,records,served.map (fun e : RowRecord n k × ℕ => (e.1.row,e.2)),keys.2,values.2⟩) := by
  dsimp only [prepareBand]
  rw [collect_congr _ (serveRowMetered input p bits R st j _) _ (fun i hi =>
    serveRowMetered_view input p bits R st j _ i _ old ho hi)]

/-- The mark and payload branches used by the unmetered semantic control
match this physical completed band. -/
theorem prepareBand_spec {H : Type} [Fintype H] [DecidableEq H] {n d V k : ℕ}
    (input : Data H (Fin V) n d) (p : Parameters H) (order : List H)
    (bits : Fin (k+1) → Fin n → ℕ → Bool) (R : ℕ) (st : OnlineState H n k)
    (old : Store n d V) (ho : old.Valid input) (j : Fin (k+1)) (paid : List ℕ) (b : Band H n d V k)
    (h : prepareBand input p order bits R st old j paid = some b) :
    b.store.Valid input ∧ b.heads = order.filter (fun h => h ∈ st.core.active) ∧
    gatherRows (serveRow input p bits R st j b.heads) (paidFinRows n paid) = some b.records ∧
    valueView b.store none = input.value none ∧
    (∀ a ∈ b.heads, ∀ i ∈ retained n paid, b.mask a i = true → valueView b.store (some i) = input.value (some i)) ∧
    b.keyMisses.Nodup ∧ b.valueMisses.Nodup ∧
    (∀ i, i ∈ b.keyMisses ↔ i ∈ retained n paid ∧ lookup old.keys i = none) ∧
    (∀ i, i ∈ b.valueMisses ↔ i ∈ allHits b.heads b.records (paidFinRows n paid) ∧ lookup old.values i = none) := by
  rw [prepareBand_eq _ _ _ _ _ _ _ ho] at h
  dsimp only at h
  let heads := order.filter (fun h => h ∈ st.core.active)
  let rows := paidFinRows n paid
  let keys := buyKeys input rows old
  have hkeys : keys.1.Valid input := buyKeys_valid _ rows old ho
  cases hg : collect (serveRowMetered input p bits R st j heads) rows with
  | none =>
    change (Option.bind (collect _ rows) _) = _ at h
    rw [hg] at h
    contradiction
  | some served =>
    let rs := served.map Prod.fst
    let needed := allHits heads rs rows
    let values := buyValues input needed keys.1
    have he : b = ⟨values.1,heads,rs,served.map (fun e => (e.1.row,e.2)),keys.2,values.2⟩ := by
      change (Option.bind (collect (serveRowMetered input p bits R st j heads) rows) _) = _ at h
      rw [hg] at h
      exact (Option.some.inj h).symm
    subst b
    have hr := collect_project (serveRowMetered input p bits R st j heads) (serveRow input p bits R st j heads)
      rows (fun i _ => serveRowMetered_project ..)
    rw [hg] at hr
    have hkey := fill_spec (fun i => copyRow (input.poolKey i)) rows old.keys ho.1
    have hvalue := fill_spec (fun i => copyRow (input.value (some i))) needed keys.1.values hkeys.2.1
    refine ⟨buyValues_valid _ needed keys.1 hkeys,rfl,hr.symm,valueView_paid _ needed keys.1 hkeys none (by simp),?_,
      hkey.2.2.1,hvalue.2.2.1,?_,hvalue.2.1⟩
    · intro a ha i hi hit
      apply valueView_paid _ needed keys.1 hkeys
      intro x hx
      obtain rfl : i=x := Option.some.inj hx
      exact (allHits_mem _ _ _ _).2 ⟨(mem_paidFinRows _ _).2 hi,a,ha,hit⟩
    · intro i
      simpa only [keys,buyKeys,rows,mem_paidFinRows] using hkey.2.1 i

end KVReads.SharedMarks.ChargedPayloadCache

