module

public import ProbeLimits.Rank.Bound.Marks.Polynomial

/-! A layer contains one row per deletion count, one bucket per score, and a
frontier of unmarked coefficient vectors per bucket. Each center-out step marks
the current row or retains it with its prescribed weight. -/

@[expose] public section

namespace ProbeLimits.Rank.Bound.Marks

open Finset

variable {α β : Type*}

abbrev ScoreRow := List Front
abbrev Layer := List ScoreRow

/-- Missing scores and deletion counts have empty support. -/
def entry (fallback : α) : List α → ℕ → α
  | [], _ => fallback
  | x::_, 0 => x
  | _::xs, i+1 => entry fallback xs i

def cell (xs : Layer) (k z : ℕ) : Front := entry [] (entry [] xs k) z

theorem entry_map (f : α → β) (d : α) (xs : List α) (i : ℕ) :
    entry (f d) (xs.map f) i = f (entry d xs i) := by
  induction xs generalizing i with
  | nil => rfl
  | cons x xs ih => cases i with
    | zero => rfl
    | succ i => exact ih i

def mergeRows : ScoreRow → ScoreRow → ScoreRow
  | [], ys => ys
  | xs, [] => xs
  | x::xs, y::ys => mergeFront x y :: mergeRows xs ys

private theorem merge_at (xs ys : ScoreRow) (z : ℕ) {p : Coeffs}
    (h : Covered p (entry [] xs z) ∨ Covered p (entry [] ys z)) :
    Covered p (entry [] (mergeRows xs ys) z) := by
  induction xs generalizing ys z with
  | nil => exact h.elim (by simp [entry,Covered]) id
  | cons x xs ih =>
    cases ys with
    | nil => exact h.elim id (by simp [entry,Covered])
    | cons y ys =>
      cases z with
      | zero =>
        exact h.elim (fun a ↦ a.trans (fun _ ha ↦ merge_covers _ _ (Or.inl ha)))
          (fun b ↦ b.trans (fun _ hb ↦ merge_covers _ _ (Or.inr hb)))
      | succ z => exact ih ys z h

def shift (n : ℕ) (xs : ScoreRow) := if xs.isEmpty then [] else List.replicate n [] ++ xs

private theorem entry_shift (xs : ScoreRow) (z n : ℕ) :
    entry [] (shift n xs) (z+n) = entry [] xs z := by
  cases xs with
  | nil => rfl
  | cons x xs =>
    simp only [shift,List.isEmpty_cons,Bool.false_eq_true,ite_false]
    induction n with
    | zero => rfl
    | succ n ih =>
      rw [List.replicate_succ,List.cons_append,Nat.add_succ,entry]
      exact ih

/-- The cell with k marks receives a kept update from count k and a shifted
marked update from count k-1. Passing the preceding row keeps both lookups local. -/
def step (delta t : ℕ) : ℕ → ScoreRow → Layer → Layer
  | _, _, [] => []
  | k, prev, cur::rows =>
    mergeRows (cur.map (List.map (Coeffs.keep (weight t))))
      (shift (gain delta (t+1-k)) prev) :: step delta t (k+1) cur rows

private theorem step_length (delta t k : ℕ) (prev : ScoreRow) (xs : Layer) :
    (step delta t k prev xs).length = xs.length := by
  induction xs generalizing k prev with
  | nil => rfl
  | cons x xs ih => simp only [step,List.length_cons,ih]

private theorem step_entry (delta t start k : ℕ) (prev : ScoreRow) (xs : Layer)
    (hk : k < xs.length) :
    entry [] (step delta t start prev xs) k =
      mergeRows ((entry [] xs k).map (List.map (Coeffs.keep (weight t))))
        (shift (gain delta (t+1-(start+k))) (entry [] (prev::xs) k)) := by
  induction xs generalizing start k prev with
  | nil => simp at hk
  | cons x xs ih =>
    cases k with
    | zero => rfl
    | succ k =>
      simp only [List.length_cons,Nat.succ_lt_succ_iff] at hk
      simpa only [step,entry,show start+(k+1) = start+1+k by omega]
        using ih (start+1) k x hk

private theorem keep_covered {delta t k z : ℕ} {xs : Layer} {p : Coeffs}
    (hk : k < xs.length) (h : Covered p (cell xs k z)) :
    Covered (Coeffs.keep (weight t) p) (cell (step delta t 0 [] xs) k z) := by
  rw [cell,step_entry _ _ _ _ _ _ hk]
  apply merge_at _ _ _ (Or.inl ?_)
  have he := entry_map (List.map (Coeffs.keep (weight t))) [] (entry [] xs k) z
  simp only [List.map_nil] at he
  rw [he]
  obtain ⟨q,hq,hpq⟩ := h
  exact ⟨_,List.mem_map.mpr ⟨q,hq,rfl⟩,hpq.keep _⟩

private theorem mark_covered {delta t k z : ℕ} {xs : Layer} {p : Coeffs}
    (hk : k+1 < xs.length) (h : Covered p (cell xs k z)) :
    Covered p (cell (step delta t 0 [] xs) (k+1) (z+gain delta (t-k))) := by
  rw [cell,step_entry _ _ _ _ _ _ hk]
  apply merge_at _ _ _ (Or.inr ?_)
  simpa only [cell,Nat.zero_add,Nat.add_sub_add_right,entry,entry_shift] using h

def scan (delta cap : ℕ) : ℕ → Layer
  | 0 => [[Coeffs.seed]] :: List.replicate cap []
  | t+1 => step delta t 0 [] (scan delta cap t)

@[simp] theorem scan_length (delta cap t : ℕ) : (scan delta cap t).length = cap+1 := by
  induction t with
  | zero => simp [scan]
  | succ t ih => simpa only [scan,step_length] using ih

def prefixRows (p : Finset ℕ) (t : ℕ) := p.filter (· < t)

private theorem count_prefix (p : Finset ℕ) (t : ℕ) :
    (range t \ p).card + (prefixRows p t).card = t := by
  have h : range t ∩ p = prefixRows p t := by ext; simp [prefixRows,and_comm]
  simp only [← h,card_sdiff_add_card_inter,card_range]

theorem scan_covers (delta cap t : ℕ) (p : Finset ℕ) (hk : (range t \ p).card ≤ cap) :
    Covered (Coeffs.exact (prefixRows p t))
      (cell (scan delta cap t) (range t \ p).card (score delta p t)) := by
  induction t with
  | zero =>
    simp [prefixRows,cell,score,scan,entry,Covered,Coeffs.Below.refl]
  | succ t ih =>
    have ht0 : t ∉ prefixRows p t := by simp [prefixRows]
    have ht1 : t ∉ range t \ p := by simp
    by_cases ht : t ∈ p
    · have hkeep : prefixRows p (t+1) = insert t (prefixRows p t) := by
        ext x
        simp only [prefixRows,mem_filter,mem_insert]
        rcases eq_or_ne x t with rfl|hne <;> simp_all
        omega
      have hdel : range (t+1) \ p = range t \ p := by
        ext x
        simp only [mem_sdiff,mem_range]
        rcases eq_or_ne x t with rfl|hne <;> simp_all
        omega
      have hz : score delta p (t+1) = score delta p t := by unfold score; rw [hdel]
      rw [hdel] at hk
      rw [hkeep,Coeffs.exact_insert ht0,hdel,hz,scan]
      exact keep_covered (by rw [scan_length]; omega) (ih hk)
    · have hkeep : prefixRows p (t+1) = prefixRows p t := by
        ext x
        simp only [prefixRows,mem_filter]
        rcases eq_or_ne x t with rfl|hne <;> simp_all
        omega
      have hdel : range (t+1) \ p = insert t (range t \ p) := by
        ext x
        simp only [mem_sdiff,mem_range,mem_insert]
        rcases eq_or_ne x t with rfl|hne <;> simp_all
        omega
      have hz : score delta p (t+1) = score delta p t +
          gain delta (t-(range t \ p).card) := by
        have he := count_prefix p t
        have hbelow : below p t = t-(range t \ p).card := by change (prefixRows p t).card = _; omega
        unfold score
        rw [hdel,sum_insert ht1,hbelow,Nat.add_comm]
      rw [hdel,card_insert_of_notMem ht1] at hk
      rw [hkeep,hdel,card_insert_of_notMem ht1,hz,scan]
      exact mark_covered (by rw [scan_length]; omega) (ih (by omega))

theorem full_scan {p : Finset ℕ} (hp : p ⊆ range 32) {k cap delta : ℕ}
    (hk : k+p.card = 32) (hcap : k ≤ cap) :
    Covered (Coeffs.exact p) (cell (scan delta cap 32) k (score delta p 32)) := by
  have he : (range 32 \ p).card = k := by rw [card_sdiff_of_subset hp,card_range]; omega
  have hs : prefixRows p 32 = p := filter_eq_self.mpr fun _ h ↦ mem_range.mp (hp h)
  simpa only [hs,he] using scan_covers delta cap 32 p (he ▸ hcap)

end ProbeLimits.Rank.Bound.Marks
