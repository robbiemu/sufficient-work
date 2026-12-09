module

public import KVReads.SharedMarks.ChargedCachedBand
public import KVReads.SharedMarks.ChargedPacketAdmin

/-! Branch-by-branch counts for physical address associations, funded-row
records, short-circuit head queries and the exact union-of-hits traversal. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedPayloadCache

open ChargedSeedCall ChargedPacketReader
open KVReads.Moments.Parity (FiniteBF16)

def probe {α X : Type*} [DecidableEq α] : Bank α X → α → Option X × ℕ
  | [], _ => (none,0)
  | (a,x)::xs, b =>
    if b=a then (some x,1) else
      let r := probe xs b
      (r.1,r.2+1)

theorem probe_spec {α X : Type*} [DecidableEq α] (xs : Bank α X) (a : α) :
    (probe xs a).1 = lookup xs a ∧ (probe xs a).2 ≤ xs.length := by
  induction xs with
  | nil => exact ⟨rfl,le_rfl⟩
  | cons x xs ih =>
    rcases x with ⟨q,v⟩
    by_cases hm : a=q
    · simp [probe,lookup,hm]
    · simp [probe,lookup,hm,ih.1,ih.2]

def fillScan {α X : Type*} [DecidableEq α] (source : α → X) :
    List α → Bank α X → (Bank α X × List α) × ℕ
  | [], xs => ((xs,[]),0)
  | a::as, xs =>
    let seen := probe xs a
    match seen.1 with
    | some _ =>
      let later := fillScan source as xs
      (later.1, seen.2 + 1 + later.2)
    | none =>
      let later := fillScan source as ((a,source a)::xs)
      ((later.1.1,a::later.1.2), seen.2 + 1 + later.2)

theorem fillScan_spec {α X : Type*} [DecidableEq α] (source : α → X) (qs : List α) (xs : Bank α X) :
    (fillScan source qs xs).1 = fill source qs xs ∧
      (fillScan source qs xs).2 ≤ qs.length*(xs.length+qs.length+1) := by
  induction qs generalizing xs with
  | nil => simp [fillScan,fill]
  | cons a qs ih =>
    obtain ⟨he,hc⟩ := probe_spec xs a
    cases hs : lookup xs a with
    | none =>
      obtain ⟨hv,hw⟩ := ih ((a,source a)::xs)
      refine ⟨by simp [fillScan,fill,he,hs,hv],?_⟩
      simp only [fillScan,he,hs,List.length_cons]
      simp only [List.length_cons] at hw
      nlinarith only [hc,hw,Nat.zero_le qs.length]
    | some x =>
      obtain ⟨hv,hw⟩ := ih xs
      refine ⟨by simp [fillScan,fill,he,hs,hv],?_⟩
      simp only [fillScan,he,hs,List.length_cons]
      nlinarith only [hc,hw,Nat.zero_le qs.length]

def locate {n k : ℕ} : List (RowRecord n k) → Fin n → Option (RowRecord n k) × ℕ
  | [], _ => (none,0)
  | r::rs, i =>
    if i=r.row then (some r,1) else
      let result := locate rs i
      (result.1,result.2+1)

theorem locate_spec {n k : ℕ} (rs : List (RowRecord n k)) (i : Fin n) :
    (locate rs i).1 = findRow rs i ∧ (locate rs i).2 ≤ rs.length := by
  induction rs with
  | nil => exact ⟨rfl,le_rfl⟩
  | cons r rs ih =>
    by_cases he : i=r.row
    · simp [locate,findRow,he]
    · simp [locate,findRow,he,ih.1,ih.2]

def answerScan {H : Type*} [DecidableEq H] : List H → List Bool → H → Bool × ℕ
  | a::heads, x::answers, h =>
    if h=a then (x,1) else
      let r := answerScan heads answers h
      (r.1,r.2+1)
  | _,_,_ => (false,0)

theorem answerScan_spec {H : Type*} [DecidableEq H] (heads : List H) (xs : List Bool) (h : H) :
    (answerScan heads xs h).1 = answerAt heads xs h ∧ (answerScan heads xs h).2 ≤ heads.length := by
  induction heads generalizing xs with
  | nil => exact ⟨rfl,le_rfl⟩
  | cons a heads ih =>
    cases xs with
    | nil => simp [answerScan,answerAt]
    | cons x xs =>
      by_cases he : h=a
      · simp [answerScan,answerAt,he]
      · simp [answerScan,answerAt,he,(ih xs).1,(ih xs).2]

def maskScan {H : Type*} [DecidableEq H] {n k : ℕ} (heads : List H) (rs : List (RowRecord n k))
    (h : H) (i : Fin n) : Bool × ℕ :=
  let row := locate rs i
  match row.1 with
  | none => (false,row.2)
  | some r =>
    let ans := answerScan heads r.answers h
    (ans.1,row.2+ans.2)

theorem maskScan_spec {H : Type*} [DecidableEq H] {n k : ℕ} (heads : List H) (rs : List (RowRecord n k))
    (h : H) (i : Fin n) :
    (maskScan heads rs h i).1=answers heads rs h i ∧ (maskScan heads rs h i).2 ≤ rs.length+heads.length := by
  obtain ⟨he,hc⟩ := locate_spec rs i
  cases hr : findRow rs i with
  | none => exact ⟨by simp [maskScan,answers,he,hr],by simp [maskScan,he,hr]; omega⟩
  | some r =>
    have ha := answerScan_spec heads r.answers h
    exact ⟨by simp [maskScan,answers,he,hr,ha.1],by simpa [maskScan,he,hr] using Nat.add_le_add hc ha.2⟩

def headAny {H : Type*} (run : H → Bool × ℕ) : List H → Bool × ℕ
  | [] => (false,0)
  | h::heads =>
    let result := run h
    if result.1 then (true,result.2+1) else
      let rest := headAny run heads
      (rest.1,result.2+1+rest.2)

theorem headAny_spec {H : Type*} (run : H → Bool × ℕ) (heads : List H) (A : ℕ)
    (hr : ∀ h, (run h).2 ≤ A) :
    (headAny run heads).1 = heads.any (fun h => (run h).1) ∧ (headAny run heads).2 ≤ heads.length*(A+1) := by
  induction heads with
  | nil => simp [headAny]
  | cons h hs ih =>
    cases he : (run h).1 with
    | false =>
      refine ⟨by simp [headAny,he,ih.1],?_⟩
      simpa [headAny,he,Nat.add_mul,Nat.add_comm] using Nat.add_le_add (Nat.succ_le_succ (hr h)) ih.2
    | true =>
      refine ⟨by simp [headAny,he],?_⟩
      simp [headAny,he,Nat.add_mul]
      have hw := hr h
      omega

def filterScan {α : Type*} (test : α → Bool × ℕ) : List α → List α × ℕ
  | [] => ([],0)
  | a::as =>
    let here := test a
    let rest := filterScan test as
    (if here.1 then a::rest.1 else rest.1, here.2+1+rest.2)

theorem filterScan_spec {α : Type*} (test : α → Bool × ℕ) (xs : List α) (C : ℕ)
    (ht : ∀ x, (test x).2 ≤ C) :
    (filterScan test xs).1 = xs.filter (fun i => (test i).1) ∧ (filterScan test xs).2 ≤ xs.length*(C+1) := by
  induction xs with
  | nil => simp [filterScan]
  | cons x xs ih =>
    refine ⟨by cases he : (test x).1 <;> simp [filterScan,he,ih.1],?_⟩
    simpa [filterScan,Nat.add_mul,Nat.add_comm] using Nat.add_le_add (Nat.succ_le_succ (ht x)) ih.2

def neededScan {H : Type*} [DecidableEq H] {n k : ℕ} (heads : List H) (rs : List (RowRecord n k))
    (rows : List (Fin n)) : List (Fin n) × ℕ :=
  filterScan (fun i => headAny (fun h => maskScan heads rs h i) heads) rows

theorem neededScan_spec {H : Type*} [DecidableEq H] {n k : ℕ} (heads : List H)
    (rs : List (RowRecord n k)) (rows : List (Fin n)) :
    (neededScan heads rs rows).1 = allHits heads rs rows ∧
      (neededScan heads rs rows).2 ≤ rows.length * (heads.length*(rs.length+heads.length+1)+1) := by
  let test := fun i => headAny (fun h => maskScan heads rs h i) heads
  have hh (i : Fin n) := headAny_spec (fun h => maskScan heads rs h i) heads (rs.length+heads.length)
      (fun h => (maskScan_spec heads rs h i).2)
  have hf := filterScan_spec test rows _ (fun i => (hh i).2)
  refine ⟨hf.1.trans ?_,hf.2⟩
  unfold allHits
  apply congrArg (fun f => rows.filter f)
  funext i
  rw [(hh i).1]
  exact congrArg (fun f => heads.any f) (funext fun h => (maskScan_spec heads rs h i).1)

end KVReads.SharedMarks.ChargedPayloadCache

