module

public import KVReads.RefineKV.Feedback.Selection.Batch
public import Mathlib.Data.Nat.Log
import Mathlib.Tactic

/-!
Count the interface calls and scalar operations of the planar reduction. This
is an exact-real model with cached directions, point pairs and head winners,
and in-place changes to the head indices. The real-valued Lean definitions
specify the operations. They are not executable dynamic hulls.
-/

@[expose] public section

namespace KVReads.RefineKV.Feedback.Selection

variable {Head Page : Type*}

/-- The same fold as `List.argmax`, charging one comparison if a previous
winner exists. -/
noncomputable def countedBest (ws : List (Page × ℝ)) (w : Option (Page × ℝ)) :
    Option (Page × ℝ) × ℕ :=
  match ws with
  | [] => (w, 0)
  | a :: rest =>
    let b := countedBest rest (List.argAux (fun b c => c.2 < b.2) w a)
    (b.1, b.2 + if w.isSome then 1 else 0)

private theorem countedBest_eq (ws : List (Page × ℝ)) (w : Option (Page × ℝ)) :
    countedBest ws w =
      (ws.foldl (List.argAux (fun b c => c.2 < b.2)) w,
        ws.length - if w.isSome then 0 else 1) := by
  induction ws generalizing w with
  | nil => simp [countedBest]
  | cons a rest ih =>
    simp only [countedBest, ih, List.foldl_cons, List.length_cons]
    cases w with
    | none => simp [List.argAux]
    | some w => by_cases h : w.2 < a.2 <;> simp [List.argAux, h]

theorem winner_comparisons [Fintype Head] [Nonempty Head] [DecidableEq Page]
    {x : Head → Page → Plane} (I : Index x) (s : Head → I.State) (u : Head → Plane) :
    countedBest (winners I s u) none = (some (select I s u), Fintype.card Head - 1) := by
  rw [countedBest_eq, winners_length]
  change ((winners I s u).argmax Prod.snd, _) = _
  simp [select]

/-- Per head there is one insertion per input ID, one query and one erasure
per returned ID, and one direction per batch. -/
structure Counts where
  insertions : ℕ
  queries : ℕ
  deletions : ℕ
  comparisons : ℕ
  directions : ℕ

def counts (H P : ℕ) (sizes : List ℕ) : Counts :=
  ⟨H * P, H * sizes.sum, H * sizes.sum, (H - 1) * sizes.sum, H * sizes.length⟩

/-- One dot costs two products and a sum. One direction costs a sum and two
reciprocals. Include four arithmetic operations per head and opened page for
`Totals.countedUpdate_eq`, with exact mass already available. -/
def Counts.scalarWork (c : Counts) : ℕ :=
  3 * c.queries + c.comparisons + 3 * c.directions + 4 * c.deletions

structure Counts.Within (c : Counts) (limit : ℕ) : Prop where
  insertions : c.insertions = limit
  queries : c.queries ≤ limit
  deletions : c.deletions ≤ limit
  comparisons : c.comparisons ≤ limit
  directions : c.directions ≤ limit
  scalarWork : c.scalarWork ≤ 11 * limit

theorem counts_bound (H P : ℕ) {sizes : List ℕ}
    (hrounds : sizes.length ≤ sizes.sum) (hfit : sizes.sum ≤ P) :
    (counts H P sizes).Within (H * P) := by
  have hq := Nat.mul_le_mul_left H hfit
  have hc := Nat.mul_le_mul (Nat.sub_le H 1) hfit
  have hd := Nat.mul_le_mul_left H (hrounds.trans hfit)
  exact ⟨rfl, hq, hq, hc, hd, by simp only [Counts.scalarWork, counts]; omega⟩

/-- Index operations in the order issued to one head. -/
inductive Call (Page : Type*) where
  | insertID (p : Page) (x : Plane)
  | query (u : Plane)
  | eraseID (p : Page)

noncomputable def Round.calls (b : Round Head Page) (h : Head) : List (Call Page) :=
  let u := direction (b.totals h)
  b.ids.flatMap fun p => [.query u, .eraseID p]

/-- Initialization uses a right fold. Each subsequent query is followed by
the erasure of the *shared* winner, regardless of what this head returned. -/
noncomputable def Trace.calls (tr : Trace Head Page) (x : Head → Page → Plane)
    (pages : List Page) (h : Head) : List (Call Page) :=
  pages.reverse.map (fun p => .insertID p (x h p)) ++ tr.flatMap (fun b => b.calls h)

/-- Assign arbitrary weights to the three call kinds. In particular a unit
weight on just one kind computes its number of calls. -/
def Call.charge (i q d : ℕ) : Call Page → ℕ
  | .insertID _ _ => i
  | .query _ => q
  | .eraseID _ => d

theorem calls_charge (tr : Trace Head Page) (x : Head → Page → Plane) (pages : List Page)
    (h : Head) (i q d : ℕ) :
    ((tr.calls x pages h).map (Call.charge i q d)).sum =
      pages.length * i + tr.ids.length * (q + d) := by
  let fee := Call.charge (Page := Page) i q d
  have hround (b : Round Head Page) : ((b.calls h).map fee).sum = b.ids.length * (q + d) := by
    unfold Round.calls
    induction b.ids with
    | nil => simp
    | cons p ps ih =>
      simp only [List.flatMap_cons, List.map_append, List.sum_append, List.map_cons, List.map_nil,
        List.sum_cons, List.sum_nil, List.length_cons, Nat.succ_mul]
      rw [ih]
      simp only [fee, Call.charge, Nat.add_zero]
      omega
  have htrace : ((tr.flatMap (fun b => b.calls h)).map fee).sum = tr.ids.length * (q + d) := by
    induction tr with
    | nil => simp [Trace.ids]
    | cons b tr ih =>
      simp only [List.flatMap_cons, List.map_append, List.sum_append, hround, ih]
      change _ = (b.ids ++ Trace.ids tr).length * (q + d)
      rw [List.length_append, add_mul]
  change ((tr.calls x pages h).map fee).sum = _
  rw [Trace.calls, List.map_append, List.sum_append, htrace]
  simp [fee, Function.comp_def, Call.charge]

theorem calls_length (tr : Trace Head Page) (x : Head → Page → Plane) (pages : List Page)
    (h : Head) :
    (tr.calls x pages h).length = pages.length + 2 * tr.ids.length := by
  have hc : Call.charge (Page := Page) 1 1 1 = fun _ => 1 := by
    funext c
    cases c <;> rfl
  simpa [hc, mul_comm] using calls_charge tr x pages h 1 1 1

variable [DecidableEq Page] {x : Head → Page → Plane}

/-- External costs for a whole sequence starting from the empty index,
including the ID lists and handles. The amortized and peak bounds must hold
uniformly for distinct insertions followed by queries and valid erasures.
Individual updates may cost more than the average. -/
structure HullBudget (I : Index x) (time space : ℕ) where
  work : Head → List (Call Page) → ℕ
  peakWords : Head → List (Call Page) → ℕ
  bound : ∀ (pages : List Page) (tr : Trace Head Page), 0 < pages.length → pages.Nodup →
    tr.ids.Nodup → tr.ids.toFinset ⊆ pages.toFinset → ∀ h,
      let calls := tr.calls x pages h
      work h calls ≤ time * calls.length * Nat.clog 2 (2 + pages.length) ∧
        peakWords h calls ≤ space * pages.length

namespace HullBudget

variable [Fintype Head] {I : Index x} {time space : ℕ} (cost : HullBudget I time space)

noncomputable def totalWork (pages : List Page) (tr : Trace Head Page) : ℕ :=
  (∑ h, cost.work h (tr.calls x pages h)) +
    (counts (Fintype.card Head) pages.length tr.sizes).scalarWork

/-- Sum of per-head peaks plus space for coefficient pairs, directions,
winners, totals and an index handle per head, and input and output ID arrays.
Only the current head states are kept. The logical trace is not stored. -/
noncomputable def words (pages : List Page) (tr : Trace Head Page) : ℕ :=
  let H := Fintype.card Head
  let P := pages.length
  (∑ h, cost.peakWords h (tr.calls x pages h)) + 2 * (H * P) + 8 * H + 2 * P

theorem bounds [Nonempty Head] {pages : List Page} {tr : Trace Head Page}
    (hP : 0 < pages.length) (hids : pages.Nodup) (hnd : tr.ids.Nodup)
    (hsub : tr.ids.toFinset ⊆ pages.toFinset) (hN : tr.ids.length ≤ pages.length)
    (hc : (counts (Fintype.card Head) pages.length tr.sizes).Within
      (Fintype.card Head * pages.length)) :
    let H := Fintype.card Head
    let P := pages.length
    cost.totalWork pages tr ≤ (3 * time + 11) * (H * P) * Nat.clog 2 (2 + P) ∧
      cost.words pages tr ≤ (space + 12) * (H * P) := by
  let P := pages.length
  let L := Nat.clog 2 (2 + P)
  let H := Fintype.card Head
  have hb := cost.bound pages tr hP hids hnd hsub
  constructor
  · have hL : 1 ≤ L := Nat.clog_pos (by decide) (by omega)
    have hcalls (h : Head) : (tr.calls x pages h).length ≤ 3 * P := by
      rw [calls_length]
      omega
    have hHull : (∑ h, cost.work h (tr.calls x pages h)) ≤ H * (time * (3 * P) * L) := by
      calc
        _ ≤ ∑ _h : Head, time * (3 * P) * L := Finset.sum_le_sum fun h _ =>
          (hb h).1.trans (Nat.mul_le_mul_right L (Nat.mul_le_mul_left time (hcalls h)))
        _ = _ := by simp [H]
    have hscalar : (counts H P tr.sizes).scalarWork ≤ (11 * (H * P)) * L :=
      hc.scalarWork.trans (Nat.le_mul_of_pos_right _ hL)
    calc
      _ ≤ H * (time * (3 * P) * L) + (11 * (H * P)) * L := Nat.add_le_add hHull hscalar
      _ = (3 * time + 11) * (H * P) * L := by ring
  · have hH : 0 < H := Fintype.card_pos
    have hhp : H ≤ H * P := Nat.le_mul_of_pos_right H hP
    have hph : P ≤ H * P := Nat.le_mul_of_pos_left P hH
    have hHull : (∑ h, cost.peakWords h (tr.calls x pages h)) ≤ space * (H * P) := by
      calc
        _ ≤ ∑ _h : Head, space * P := Finset.sum_le_sum fun h _ => (hb h).2
        _ = _ := by simp [H, mul_left_comm]
    change (∑ h, cost.peakWords h (tr.calls x pages h)) + 2 * (H * P) + 8 * H + 2 * P ≤
      (space + 12) * (H * P)
    rw [add_mul]
    omega

end HullBudget

end KVReads.RefineKV.Feedback.Selection
