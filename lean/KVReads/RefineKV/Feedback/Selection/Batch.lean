module

public import KVReads.RefineKV.Feedback.Selection.Index
import Mathlib.Tactic

/-! Fixed directions within each batch, arbitrary new directions between batches. -/

@[expose] public section

namespace KVReads.RefineKV.Feedback.Selection

variable {Head Page : Type*} [Fintype Head] [Nonempty Head] [DecidableEq Page]
    {x : Head → Page → Plane} (I : Index x)

noncomputable def batch (u : Head → Plane) (s : Head → I.State) :
    ℕ → List Page × (Head → I.State)
  | 0 => ([], s)
  | n + 1 =>
    let p := (select I s u).1
    let next := batch u (eraseAll I s p) n
    (p :: next.1, next.2)

/-- Exact top batch with no prescribed tie breaking, including at the cutoff. -/
structure TopBatch (f : Page → ℝ) (A : Finset Page) (n : ℕ) (ps : List Page) : Prop where
  length_eq : ps.length = n
  nodup : ps.Nodup
  subset : ps.toFinset ⊆ A
  sorted : ps.Pairwise (fun p q => f q ≤ f p)
  dominates : ∀ p ∈ ps, ∀ q ∈ A \ ps.toFinset, f q ≤ f p

theorem batch_exact (u : Head → Plane) {s : Head → I.State} {A : Finset Page}
    (hs : Represents I s A) (n : ℕ) (hn : n ≤ A.card) :
    let b := batch I u s n
    TopBatch (score x u) A n b.1 ∧ Represents I b.2 (A \ b.1.toFinset) := by
  induction n generalizing s A with
  | zero =>
    simp only [batch, List.toFinset_nil, Finset.sdiff_empty]
    exact ⟨⟨rfl, by simp, by simp, by simp, by simp⟩, hs⟩
  | succ n ih =>
    let p := (select I s u).1
    obtain ⟨hp, he, hm⟩ := select_exact I hs (Finset.card_pos.mp (by omega)) u
    rw [he] at hm
    have hn' : n ≤ (A.erase p).card := by
      rw [Finset.card_erase_of_mem hp]
      omega
    let b := batch I u (eraseAll I s p) n
    obtain ⟨hb, hs'⟩ := ih (eraseAll_exact I hs hp) hn'
    have htail {q} (hq : q ∈ b.1) : q ≠ p ∧ q ∈ A :=
      Finset.mem_erase.mp (hb.subset (List.mem_toFinset.mpr hq))
    have hrest : A \ (p :: b.1).toFinset = A.erase p \ b.1.toFinset := by
      ext q
      simp [and_assoc, and_comm]
    change TopBatch (score x u) A (n + 1) (p :: b.1) ∧
      Represents I b.2 (A \ (p :: b.1).toFinset)
    rw [hrest]
    refine ⟨⟨?_, ?_, ?_, ?_, ?_⟩, hs'⟩
    · exact congrArg Nat.succ hb.length_eq
    · exact List.nodup_cons.mpr ⟨fun h => (htail h).1 rfl, hb.nodup⟩
    · rw [List.toFinset_cons, Finset.insert_subset_iff]
      exact ⟨hp, hb.subset.trans (Finset.erase_subset _ _)⟩
    · exact List.pairwise_cons.mpr ⟨fun q hq => hm q (htail hq).2, hb.sorted⟩
    · intro a ha q hq
      rcases List.mem_cons.mp ha with rfl | ha
      · exact hm q (Finset.mem_sdiff.mp hq).1
      · exact hb.dominates a ha q (hrest ▸ hq)

theorem risk_batch_exact (t : Head → Totals ℝ) {s : Head → I.State} {A : Finset Page}
    (hs : Represents I s A) (n : ℕ) (hn : n ≤ A.card) :
    let b := batch I (direction ∘ t) s n
    TopBatch (sharedRisk x t) A n b.1 ∧ Represents I b.2 (A \ b.1.toFinset) := by
  simpa only [score_direction] using batch_exact I (direction ∘ t) hs n hn

/-- Specification record of one refresh and the resulting ordered batch. -/
structure Round (Head Page : Type*) where
  totals : Head → Totals ℝ
  size : ℕ
  ids : List Page

abbrev Trace (Head Page : Type*) := List (Round Head Page)

def Trace.sizes (tr : Trace Head Page) : List ℕ := tr.map Round.size

def Trace.ids (tr : Trace Head Page) : List Page := tr.flatMap Round.ids

def Trace.exact (x : Head → Page → Plane) (A : Finset Page) : Trace Head Page → Prop
  | [] => True
  | b :: rest =>
    TopBatch (sharedRisk x b.totals) A b.size b.ids ∧ Trace.exact x (A \ b.ids.toFinset) rest

/-- The next totals and batch size may depend on everything learned so far.
The remaining set and the trace are specification parameters. Neither needs
to be scanned or materialized at each step. -/
inductive Run : (Head → I.State) → Finset Page → Trace Head Page → (Head → I.State) → Prop
  | stop (s A) : Run s A [] s
  | step {s A tr last} (t : Head → Totals ℝ) (n : ℕ) (hn : 0 < n) (hfit : n ≤ A.card)
      (rest : Run (batch I (direction ∘ t) s n).2
        (A \ (batch I (direction ∘ t) s n).1.toFinset) tr last) :
      Run s A (⟨t, n, (batch I (direction ∘ t) s n).1⟩ :: tr) last

/-- The callback receives the unopened set. For page tables this can read
the totals of its complement. -/
def Trace.follows (totals : Finset Page → Head → Totals ℝ) (A : Finset Page) :
    Trace Head Page → Prop
  | [] => True
  | b :: rest => b.totals = totals A ∧ Trace.follows totals (A \ b.ids.toFinset) rest

/-- Every feasible list of positive batch sizes can be run, even when the
totals supplied at a refresh depend on which IDs survived. -/
theorem exists_run (totals : Finset Page → Head → Totals ℝ) {s : Head → I.State}
    {A : Finset Page} (hs : Represents I s A) (ns : List ℕ)
    (hn : ∀ n ∈ ns, 0 < n) (hfit : ns.sum ≤ A.card) :
    ∃ tr : Trace Head Page, ∃ last, Run I s A tr last ∧ tr.sizes = ns ∧ tr.follows totals A := by
  induction ns generalizing s A with
  | nil => exact ⟨[], s, .stop _ _, rfl, trivial⟩
  | cons n ns ih =>
    rw [List.sum_cons] at hfit
    have hnfit : n ≤ A.card := by omega
    let t := totals A
    let b := batch I (direction ∘ t) s n
    obtain ⟨hb, hb'⟩ := risk_batch_exact I t hs n hnfit
    have htail : ns.sum ≤ (A \ b.1.toFinset).card := by
      rw [Finset.card_sdiff_of_subset hb.subset, List.toFinset_card_of_nodup hb.nodup, hb.length_eq]
      omega
    obtain ⟨tr, last, hr, he, hf⟩ := ih hb' (fun m hm => hn m (List.mem_cons_of_mem _ hm)) htail
    exact ⟨⟨t, n, b.1⟩ :: tr, last, .step t n (hn n (by simp)) hnfit hr,
      congrArg (List.cons n) he, rfl, hf⟩

/-- Every batch is exact at its recorded totals. Across refreshes, the IDs
stay distinct and the number of rounds and selections are each bounded by
the initial number of unopened pages. -/
theorem run_exact {s last : Head → I.State} {A : Finset Page} {tr : Trace Head Page}
    (hr : Run I s A tr last) (hs : Represents I s A) :
    tr.exact x A ∧ tr.ids.Nodup ∧ tr.ids.toFinset ⊆ A ∧ Represents I last (A \ tr.ids.toFinset) ∧
      tr.ids.length = tr.sizes.sum ∧ tr.sizes.length ≤ tr.sizes.sum ∧ tr.sizes.sum ≤ A.card := by
  induction hr with
  | stop => simpa [Trace.exact, Trace.ids, Trace.sizes]
  | @step s A tr last t n hn hfit _ ih =>
    let b := batch I (direction ∘ t) s n
    let ns := tr.sizes
    let ps := tr.ids
    obtain ⟨hb, hb'⟩ := risk_batch_exact I t hs n hfit
    obtain ⟨he, hnd, hsub, hf, hlen, hrounds, _⟩ := ih hb'
    have hall : (b.1 ++ ps).Nodup := by
      refine List.nodup_append.mpr ⟨hb.nodup, hnd, ?_⟩
      intro a ha c hc hac
      subst c
      exact (Finset.mem_sdiff.mp (hsub (List.mem_toFinset.mpr hc))).2 (List.mem_toFinset.mpr ha)
    have hpages : (b.1 ++ ps).toFinset ⊆ A := by
      rw [List.toFinset_append]
      exact Finset.union_subset hb.subset (hsub.trans Finset.sdiff_subset)
    have heq : (b.1 ++ ps).length = (n :: ns).sum := by
      rw [List.length_append, hb.length_eq, hlen, List.sum_cons]
    refine ⟨⟨hb, he⟩, hall, hpages, ?_, heq, ?_, ?_⟩
    · change Represents I last (A \ (b.1 ++ ps).toFinset)
      simpa only [List.toFinset_append, Finset.sdiff_union_distrib, Finset.sdiff_sdiff_left']
        using hf
    · change (n :: tr.sizes).length ≤ (n :: tr.sizes).sum
      simp only [List.length_cons, List.sum_cons]
      omega
    · change (n :: ns).sum ≤ A.card
      rw [← heq, ← List.toFinset_card_of_nodup hall]
      exact Finset.card_le_card hpages

end KVReads.RefineKV.Feedback.Selection
