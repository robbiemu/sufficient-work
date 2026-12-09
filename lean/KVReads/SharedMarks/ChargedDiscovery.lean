module

public import KVReads.SharedMarks.Adaptive
public import KVReads.SharedMarks.Gaps
public import Mathlib.Data.List.Sort

/-!
# Sparse address discovery on a sorted paid list

Addresses and complement ranks are zero based. The decoder keeps the prior
list fixed throughout a band and scans only that list. The dense mask and
its run-length encoding occur in the coupling proof.
-/

@[expose] public section

namespace KVReads.SharedMarks.ChargedDiscovery

open Gaps

/-- Lift one complement rank, counting the old addresses examined. -/
def scanRank : List ℕ → ℕ → ℕ × ℕ
  | [], r => (r, 0)
  | a :: rest, r =>
    if a ≤ r then
      let (row, steps) := scanRank rest (r + 1)
      (row, steps + 1)
    else (r, 1)

abbrev liftRank (old : List ℕ) (r : ℕ) : ℕ := (scanRank old r).1

theorem lift_checks_le (old : List ℕ) (r : ℕ) :
    (scanRank old r).2 ≤ old.length := by
  induction old generalizing r with
  | nil => simp [scanRank]
  | cons a rest ih =>
    by_cases h : a ≤ r <;> simp [scanRank, h, ih]

theorem lift_le (old : List ℕ) (r : ℕ) : liftRank old r ≤ r + old.length := by
  induction old generalizing r with
  | nil => simp [liftRank, scanRank]
  | cons a rest ih =>
    by_cases h : a ≤ r
    · simpa [liftRank, scanRank, h, Nat.add_assoc, Nat.add_left_comm, Nat.add_comm]
        using ih (r + 1)
    · simp [liftRank, scanRank, h]

/-- Dense specification of the addresses selected by a consecutive mask. -/
def picks (base : ℕ) : List Bool → List ℕ
  | [] => []
  | b :: bs => if b then base :: picks (base + 1) bs else picks (base + 1) bs

private theorem le_of_mem_picks {bs : List Bool} {base x : ℕ}
    (hx : x ∈ picks base bs) : base ≤ x := by
  induction bs generalizing base with
  | nil => simp [picks] at hx
  | cons b bs ih =>
    cases b <;> simp [picks] at hx
    · exact (Nat.le_succ _).trans (ih hx)
    · rcases hx with rfl | h
      · rfl
      · exact (Nat.le_succ _).trans (ih h)

private theorem lift_below {r : ℕ} {old : List ℕ} (h : ∀ x ∈ old, r < x) :
    liftRank old r = r := by
  cases old with
  | nil => rfl
  | cons a rest => simp [liftRank, scanRank, Nat.not_le_of_lt (h a (by simp))]

/-- Every valid complement index is translated to its actual pool address. -/
theorem lift_eq_unseen (bs : List Bool) (base r : ℕ)
    (hr : r < (picks base (bs.map (!·))).length) :
    liftRank (picks base bs) (base + r) = (picks base (bs.map (!·)))[r] := by
  induction bs generalizing base r with
  | nil => simp [picks] at hr
  | cons b bs ih =>
    cases b with
    | true =>
      simp only [List.map_cons, Bool.not_true, picks, Bool.false_eq_true, ↓reduceIte] at hr ⊢
      simpa [liftRank, scanRank, Nat.add_assoc, Nat.add_left_comm, Nat.add_comm]
        using ih (base + 1) r hr
    | false =>
      cases r with
      | zero =>
        simp only [List.map_cons, Bool.not_false, picks, Bool.false_eq_true, ↓reduceIte,
          Nat.add_zero, List.getElem_cons_zero]
        exact lift_below fun x hx => le_of_mem_picks hx
      | succ r =>
        simp only [List.map_cons, Bool.not_false, picks, ↓reduceIte,
          List.length_cons, Nat.succ_lt_succ_iff] at hr
        simpa [picks, Nat.add_assoc, Nat.add_left_comm, Nat.add_comm] using ih (base + 1) r hr

/-- Sparse decoder. Each gap advances a numeric index, independently of its size. -/
def emit (address : ℕ → ℕ) : Trace → ℕ → List ℕ
  | .done _, _ => []
  | .hit g rest, pos => address (pos + g) :: emit address rest (pos + g + 1)

private theorem emit_prependMiss (address : ℕ → ℕ) (tr : Trace) (pos : ℕ) :
    emit address tr.prependMiss pos = emit address tr (pos + 1) := by
  cases tr <;> simp [emit, Trace.prependMiss, Nat.add_left_comm, Nat.add_comm]

private theorem emit_encode (rows : List ℕ) (hit : ℕ → Bool) (address : ℕ → ℕ) (pos : ℕ)
    (haddress : ∀ i (hi : i < rows.length), address (pos + i) = rows[i]) :
    emit address (encode (rows.map hit)) pos = rows.filter hit := by
  induction rows generalizing pos with
  | nil => rfl
  | cons row rest ih =>
    have hhead : address pos = row := by
      calc
        address pos = address (pos + 0) := rfl
        _ = (row :: rest)[0] := haddress 0 (by simp)
        _ = row := List.getElem_cons_zero _ _ _
    have htail (i : ℕ) (hi : i < rest.length) : address (pos + 1 + i) = rest[i] := by
      rw [show pos + 1 + i = pos + (i + 1) by omega]
      exact haddress (i + 1) (by simpa using hi)
    cases h : hit row <;> simp [h, encode, emit_prependMiss, emit, hhead, ih (pos + 1) htail]

/-- `dense paid trigger` records exactly the purchases preceding the proposal
that exhausted the budget. The triggering address has not been purchased. -/
inductive Funded where
  | complete (paid : List ℕ)
  | dense (paid : List ℕ) (trigger : ℕ)
  deriving DecidableEq, Repr

def Funded.prepend (a : ℕ) : Funded → Funded
  | .complete rows => .complete (a :: rows)
  | .dense rows trigger => .dense (a :: rows) trigger

/-- Dense reference semantics for the first unfunded proposal. -/
def fund : List ℕ → ℕ → Funded
  | [], _ => .complete []
  | a :: _, 0 => .dense [] a
  | a :: rest, b + 1 => (fund rest b).prepend a

/-- Stop decoding at the triggering hit, before lifting any later rank. -/
def emitFunded (old : List ℕ) : Trace → ℕ → ℕ → Funded
  | .done _, _, _ => .complete []
  | .hit g rest, pos, budget =>
    let row := liftRank old (pos + g)
    match budget with
    | 0 => .dense [] row
    | b + 1 => (emitFunded old rest (pos + g + 1) b).prepend row

theorem emitFunded_eq (old : List ℕ) (tr : Trace) (pos budget : ℕ) :
    emitFunded old tr pos budget = fund (emit (liftRank old) tr pos) budget := by
  induction tr generalizing pos budget with
  | done => rfl
  | hit g rest ih => cases budget <;> simp [emitFunded, emit, fund, ih]

/-- Equality with the complete mask, including the address of a triggering hit. -/
theorem funded_band_eq (bs : List Bool) (base budget : ℕ) (hit : ℕ → Bool) :
    let prior := picks base bs
    let unseen := picks base (bs.map (!·))
    emitFunded prior (encode (unseen.map hit)) base budget = fund (unseen.filter hit) budget := by
  dsimp only
  rw [emitFunded_eq, emit_encode _ _ _ _ (lift_eq_unseen bs base)]

theorem fund_complete {rows : List ℕ} {budget : ℕ} (h : rows.length ≤ budget) :
    fund rows budget = .complete rows := by
  induction rows generalizing budget with
  | nil => rfl
  | cons row rest ih =>
    cases budget with
    | zero => simp at h
    | succ b => simp [fund, ih (Nat.le_of_succ_le_succ h), Funded.prepend]

theorem fund_overrun {rows : List ℕ} {budget : ℕ} (h : budget < rows.length) :
    fund rows budget = .dense (rows.take budget) rows[budget] := by
  induction rows generalizing budget with
  | nil => simp at h
  | cons row rest ih =>
    cases budget with
    | zero => rfl
    | succ b => simp [fund, ih (Nat.lt_of_succ_lt_succ h), Funded.prepend]

/-- Dense mask projection over a consecutive address range. -/
theorem picks_map_range (base width : ℕ) (selected : ℕ → Bool) :
    picks base ((List.range' base width).map selected) =
      (List.range' base width).filter selected := by
  induction width generalizing base with
  | zero => rfl
  | succ width ih =>
    rw [List.range'_succ]
    cases h : selected base <;> simp [picks, h, ih]

theorem full_band_eq (n cap : ℕ) (prior hit : ℕ → Bool) :
    let pool := List.range' 0 n
    let old := pool.filter prior
    let unseen := pool.filter fun i => !prior i
    emitFunded old (encode (unseen.map hit)) 0 cap = fund (unseen.filter hit) cap := by
  simpa only [picks_map_range, List.map_map, Function.comp_def] using
    funded_band_eq ((List.range' 0 n).map prior) 0 cap hit

theorem merge_band (rows : List ℕ) (hs : rows.Pairwise (· ≤ ·)) (prior hit : ℕ → Bool)
    (h : ∀ i, prior i = true → hit i = true) :
    (rows.filter prior).merge ((rows.filter fun i => !prior i).filter hit) (· ≤ ·) =
      rows.filter hit := by
  have h₁ : (rows.filter hit).filter prior = rows.filter prior := by
    rw [List.filter_filter]
    congr 1
    funext i
    cases h' : prior i <;> simp_all
  have h₂ : (rows.filter hit).filter (fun i => !prior i) =
      (rows.filter fun i => !prior i).filter hit := by
    simp [List.filter_filter, Bool.and_comm]
  have hp := List.filter_append_perm prior (rows.filter hit)
  rw [h₁, h₂] at hp
  exact ((List.merge_perm_append _).trans hp).eq_of_pairwise'
    ((hs.filter _).merge ((hs.filter _).filter _)) (hs.filter _)

/-- A single level may produce one reply per active head. The state carries
the previous observations, frozen words, or any other paid history. -/
abbrev PaidControl (Level State Reply : Type*) :=
  State → Level → List ℕ → Reply × Option State

inductive Run (Level Reply : Type*) where
  | finished
  | completed (level : Level) (paid : List ℕ) (reply : Reply) (tail : Run Level Reply)
  | overrun (level : Level) (old bought : List ℕ) (trigger : ℕ)
  deriving Repr

variable {Level State Reply : Type*}

/-- The sparse reader takes a fresh gap stream for each reached band. It
never constructs the complement or fetches the triggering row. -/
def runSparse (cap : ℕ) (gaps : Level → List ℕ → Trace)
    (control : PaidControl Level State Reply) : List Level → State → List ℕ → Run Level Reply
  | [], _, _ => .finished
  | level :: later, state, old =>
    match emitFunded old (gaps level old) 0 (cap - old.length) with
    | .dense bought trigger => .overrun level old bought trigger
    | .complete bought =>
      let paid := old.merge bought (· ≤ ·)
      let (reply, next) := control state level paid
      .completed level paid reply (match next with
        | none => .finished
        | some state' => runSparse cap gaps control later state' paid)

/-- Independent full-pool reference semantics, with explicit complete masks.
The gate runs only when a level has been funded in full. -/
def runFull (n cap : ℕ) (hit : Level → ℕ → Bool) (control : PaidControl Level State Reply) :
    List Level → State → (ℕ → Bool) → Run Level Reply
  | [], _, _ => .finished
  | level :: later, state, prior =>
    let pool := List.range' 0 n
    let old := pool.filter prior
    let fresh := (pool.filter fun i => !prior i).filter (hit level)
    match fund fresh (cap - old.length) with
    | .dense bought trigger => .overrun level old bought trigger
    | .complete _ =>
      let paid := pool.filter (hit level)
      let (reply, next) := control state level paid
      .completed level paid reply (match next with
        | none => .finished
        | some state' => runFull n cap hit control later state' (hit level))

/-- A coupling supplies only the gap pattern on rows outside the fixed
previous list. The decoder itself accepts the trace directly. -/
def coupledGaps (n : ℕ) (hit : Level → ℕ → Bool) (level : Level) (old : List ℕ) : Trace :=
  let unseen := (List.range' 0 n).filter fun i => !(old.contains i)
  encode (unseen.map (hit level))

def Nested (hit : Level → ℕ → Bool) (prior : ℕ → Bool) : List Level → Prop
  | [] => True
  | level :: tail => (∀ i, prior i = true → hit level i = true) ∧ Nested hit (hit level) tail

private theorem prior_complement (rows : List ℕ) (prior : ℕ → Bool) :
    (rows.filter fun i => !(rows.filter prior).contains i) = rows.filter fun i => !prior i := by
  apply List.filter_congr
  intro i hi
  by_cases h : prior i <;> simp [hi, h]

theorem eq_of_fund_complete {rows bought : List ℕ} {budget : ℕ}
    (h : fund rows budget = .complete bought) : bought = rows := by
  by_cases hle : rows.length ≤ budget
  · simpa [fund_complete hle] using h.symm
  · rw [fund_overrun (Nat.lt_of_not_ge hle)] at h
    contradiction

/-- Pathwise equality includes each reply, stop, completed view, purchased
prefix of the unfinished band, and first unfunded proposal. -/
theorem sparse_run_eq (n cap : ℕ) (hit : Level → ℕ → Bool) (control : PaidControl Level State Reply)
    (levels : List Level) (state : State) (prior : ℕ → Bool) (h : Nested hit prior levels) :
    runSparse cap (coupledGaps n hit) control levels state ((List.range' 0 n).filter prior) =
      runFull n cap hit control levels state prior := by
  induction levels generalizing prior state with
  | nil => rfl
  | cons level later ih =>
    let pool := List.range' 0 n
    let old := pool.filter prior
    let fresh := (pool.filter fun i => !prior i).filter (hit level)
    have hstep : emitFunded old (coupledGaps n hit level old) 0 (cap - old.length) =
        fund fresh (cap - old.length) := by
      simpa only [coupledGaps, old, fresh, pool, prior_complement] using
        full_band_eq n (cap - old.length) prior (hit level)
    change (match emitFunded old _ 0 _ with | .dense .. => _ | .complete .. => _) =
      (match fund fresh _ with | .dense .. => _ | .complete .. => _)
    rw [hstep]
    cases hr : fund fresh (cap - old.length) with
    | dense bought trigger => rfl
    | complete bought =>
      have hb := eq_of_fund_complete hr
      subst bought
      have hmerge := merge_band pool ((List.pairwise_lt_range' 1).imp (fun h => h.le))
        prior (hit level) h.1
      dsimp only [old, fresh] at *
      rw [hmerge]
      rcases hc : control state level (pool.filter (hit level)) with ⟨reply, next⟩
      cases next with
      | none => rfl
      | some next => exact congrArg (Run.completed level _ reply) (ih next (hit level) h.2)

/-- A predicate on each completed snapshot, with no issue at an overrun. -/
def Run.AllPaid (P : Level → List ℕ → Prop) : Run Level Reply → Prop
  | .finished | .overrun .. => True
  | .completed level paid _ tail => P level paid ∧ tail.AllPaid P

theorem full_paid (n cap : ℕ) (hit : Level → ℕ → Bool) (control : PaidControl Level State Reply)
    (levels : List Level) (state : State) (prior : ℕ → Bool) :
    (runFull n cap hit control levels state prior).AllPaid
      (fun l paid => paid = (List.range' 0 n).filter (hit l)) := by
  induction levels generalizing state prior with
  | nil => trivial
  | cons l ls ih =>
    simp only [runFull]
    split
    · trivial
    · simp only [Run.AllPaid, true_and]
      split
      · trivial
      · apply ih

/-- At every reached and completed level, all head tests dominated by the
envelope agree with their full-tape tests, including equality. -/
theorem sparse_masks {Head : Type*} (n cap : ℕ) (hit : Level → ℕ → Bool)
    (control : PaidControl Level State Reply) (levels : List Level) (state : State)
    (prior : ℕ → Bool) (h : Nested hit prior levels) (test : Level → Head → ℕ → Bool)
    (dominated : ∀ l head i, test l head i = true → hit l i = true) :
    (runSparse cap (coupledGaps n hit) control levels state ((List.range' 0 n).filter prior)).AllPaid
      (fun l paid => ∀ head i, i < n → (paid.contains i && test l head i) = test l head i) := by
  rw [sparse_run_eq n cap hit control levels state prior h]
  clear h
  induction levels generalizing state prior with
  | nil => trivial
  | cons l ls ih =>
    simp only [runFull]
    split
    · trivial
    · refine ⟨?_, ?_⟩
      · intro head i hi
        cases ht : test l head i with
        | false => simp
        | true =>
          simp [List.mem_range', hi, dominated l head i ht]
      · split
        · trivial
        · apply ih

/-- The next gap is requested only after the previous hit has been funded.
`request` identifies a fresh stream and `remaining` passes its truncation
length. A zero-length complement requires no random call. -/
def streamBand (old : List ℕ) (draw : ℕ → ℕ → ℕ) :
    ℕ → ℕ → ℕ → ℕ → Funded × ℕ
  | budget, pos, remaining, request =>
    if remaining = 0 then (.complete [], 0) else
    let g := draw request remaining
    if g < remaining then
      let row := liftRank old (pos + g)
      match budget with
      | 0 => (.dense [] row, 1)
      | b + 1 =>
        let tail := streamBand old draw b (pos + g + 1) (remaining - (g + 1)) (request + 1)
        (tail.1.prepend row, tail.2 + 1)
    else (.complete [], 1)
termination_by budget => budget

/-- The coupling tape supplies each successive gap in its iteration order.
It is used only to identify the law of the streaming calls. -/
def traceGap : Trace → ℕ → ℕ
  | .done m, _ => m
  | .hit g _, 0 => g
  | .hit _ rest, k+1 => traceGap rest k

theorem streamBand_replay (old : List ℕ) (draw : ℕ → ℕ → ℕ) (tr : Trace)
    (budget pos request : ℕ) (hdraw : ∀ i u, draw (request + i) u = traceGap tr i) :
    (streamBand old draw budget pos tr.span request).1 = emitFunded old tr pos budget := by
  induction tr generalizing pos budget request with
  | done m =>
    have h := hdraw 0 m
    simp only [Nat.add_zero, traceGap] at h
    by_cases hm : m = 0 <;> simp [streamBand, Trace.span, emitFunded, hm, h]
  | hit g rest ih =>
    have h := hdraw 0 (g + 1 + rest.span)
    simp only [Nat.add_zero, traceGap] at h
    have hn : g + 1 + rest.span ≠ 0 := by omega
    have hg : g < g + 1 + rest.span := by omega
    have ht (i u : ℕ) : draw (request + 1 + i) u = traceGap rest i := by
      rw [show request + 1 + i = request + (i + 1) by omega]
      exact hdraw (i + 1) u
    cases budget <;> rw [streamBand] <;>
      simp only [Trace.span, hn, hg, h, ↓reduceIte, Nat.add_sub_cancel_left, emitFunded]
    apply congrArg
    exact ih _ _ _ ht

/-- Each nonterminal successful proposal pays for one request. At most one
additional request can terminate the band or trigger dense completion. -/
theorem streamBand_cost (old : List ℕ) (draw : ℕ → ℕ → ℕ) (budget pos remaining request : ℕ) :
    let out := streamBand old draw budget pos remaining request
    match out.1 with
    | .complete bought => bought.length ≤ budget ∧ out.2 ≤ bought.length + 1
    | .dense bought _ => bought.length = budget ∧ out.2 ≤ budget + 1 := by
  induction budget generalizing pos remaining request with
  | zero =>
    by_cases he : remaining = 0 <;>
      by_cases hg : draw request remaining < remaining <;> simp [streamBand, he, hg]
  | succ b ih =>
    by_cases he : remaining = 0
    · simp [streamBand, he]
    by_cases hg : draw request remaining < remaining
    · let g := draw request remaining
      have hj := ih (pos + g + 1) (remaining - (g+1)) (request + 1)
      rw [streamBand]
      simp only [he, hg, ↓reduceIte]
      rcases ho : streamBand old draw b (pos + g + 1) (remaining - (g+1)) (request+1) with ⟨out, count⟩
      cases out <;> simp_all [Funded.prepend, g]
    · simp [streamBand, he, hg]

/-- Executing a funded schedule directly from successive random requests.
Its counter includes the request that triggers dense completion. -/
def runStream (n cap : ℕ) (draw : Level → List ℕ → ℕ → ℕ → ℕ)
    (control : PaidControl Level State Reply) : List Level → State → List ℕ → Run Level Reply × ℕ
  | [], _, _ => (.finished, 0)
  | level :: later, state, old =>
    let (out, used) := streamBand old (draw level old) (cap - old.length) 0 (n - old.length) 0
    match out with
    | .dense bought trigger => (.overrun level old bought trigger, used)
    | .complete bought =>
      let paid := old.merge bought (· ≤ ·)
      let (reply, next) := control state level paid
      match next with
      | none => (.completed level paid reply .finished, used)
      | some state' =>
        let tail := runStream n cap draw control later state' paid
        (.completed level paid reply tail.1, used + tail.2)

theorem runStream_requests (n cap : ℕ) (draw : Level → List ℕ → ℕ → ℕ → ℕ)
    (control : PaidControl Level State Reply) (levels : List Level) (state : State) (old : List ℕ) :
    (runStream n cap draw control levels state old).2 ≤ cap - old.length + levels.length := by
  induction levels generalizing state old with
  | nil => simp [runStream]
  | cons l later ih =>
    have hcost := streamBand_cost old (draw l old) (cap - old.length) 0 (n - old.length) 0
    rcases hstep : streamBand old (draw l old) (cap - old.length) 0 (n - old.length) 0 with
      ⟨out, used⟩
    simp only [hstep] at hcost
    cases out with
    | dense bought trigger => simp [runStream, hstep]; omega
    | complete bought =>
      let paid := old.merge bought (· ≤ ·)
      rcases hc : control state l paid with ⟨reply, opt⟩
      dsimp only [paid] at hc
      cases opt with
      | none =>
        simp only [runStream, hstep, hc, List.length_cons]
        omega
      | some state' =>
        have hlength : paid.length = old.length + bought.length := List.length_merge _ _ _
        have htail := ih state' paid
        simp only [runStream, hstep, hc, List.length_cons]
        change used + (runStream n cap draw control later state' paid).2 ≤ _
        omega

def coupledDraw (n : ℕ) (hit : Level → ℕ → Bool) (l : Level) (old : List ℕ) (k _ : ℕ) : ℕ :=
  traceGap (coupledGaps n hit l old) k

private theorem coupled_span (n : ℕ) (hit : Level → ℕ → Bool) (l : Level) (prior : ℕ → Bool) :
    let rows := List.range' 0 n
    let old := rows.filter prior
    (coupledGaps n hit l old).span = n - old.length := by
  have h := (List.filter_append_perm prior (List.range' 0 n)).length_eq
  simp only [List.length_append, List.length_range'] at h
  simp only [coupledGaps, prior_complement, span_encode, List.length_map]
  omega

/-- End-to-end equivalence for the capped streaming implementation. -/
theorem stream_run_eq (n cap : ℕ) (hit : Level → ℕ → Bool) (control : PaidControl Level State Reply)
    (levels : List Level) (state : State) (prior : ℕ → Bool) (h : Nested hit prior levels) :
    (runStream n cap (coupledDraw n hit) control levels state ((List.range' 0 n).filter prior)).1 =
      runFull n cap hit control levels state prior := by
  induction levels generalizing prior state with
  | nil => rfl
  | cons l later ih =>
    let pool := List.range' 0 n
    let old := pool.filter prior
    let fresh := (pool.filter fun i => !prior i).filter (hit l)
    let draw := coupledDraw n hit l old
    have hr := streamBand_replay old draw (coupledGaps n hit l old) (cap-old.length) 0 0
      (fun i _ => by simp [draw, coupledDraw])
    rw [coupled_span n hit l prior] at hr
    have hstep : (streamBand old draw (cap-old.length) 0 (n-old.length) 0).1 =
        fund fresh (cap-old.length) := by
      refine hr.trans ?_
      simpa only [coupledGaps, old, fresh, pool, prior_complement] using
        full_band_eq n (cap - old.length) prior (hit l)
    rcases ho : streamBand old draw (cap-old.length) 0 (n-old.length) 0 with ⟨out, used⟩
    simp only [ho] at hstep
    dsimp only [draw, old, fresh, pool] at ho hstep
    cases out with
    | dense bought trigger =>
      simp only [runStream, runFull, ho, ← hstep]
    | complete bought =>
      have hb := eq_of_fund_complete hstep.symm
      subst bought
      have hm := merge_band pool ((List.pairwise_lt_range' 1).imp (fun h => h.le)) prior (hit l) h.1
      dsimp only [pool] at hm
      simp only [runStream, runFull, ho, ← hstep, hm]
      rcases hc : control state l (pool.filter (hit l)) with ⟨reply, opt⟩
      cases opt with
      | none => rfl
      | some state' => exact congrArg (Run.completed l _ reply) (ih state' (hit l) h.2)

end KVReads.SharedMarks.ChargedDiscovery
