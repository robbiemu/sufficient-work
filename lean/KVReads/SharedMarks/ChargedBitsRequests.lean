module

public import KVReads.SharedMarks.ChargedBitsMachine

/-! Request instrumentation for the finite funded stream. A slot consists of its
original level and serial number. Its argument is the size of the current suffix. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedBits

open ChargedDiscovery

def bandRequests (draw : ℕ → ℕ → ℕ) : ℕ → ℕ → ℕ → List (ℕ × ℕ)
  | 0, m, j => if m = 0 then [] else [(j,m)]
  | b+1, m, j => if m = 0 then [] else (j,m) ::
    (if draw j m < m then bandRequests draw b (m-(draw j m+1)) (j+1) else [])

theorem bandRequests_length (old : List ℕ) (draw : ℕ → ℕ → ℕ) (b pos m j : ℕ) :
    (bandRequests draw b m j).length = (streamBand old draw b pos m j).2 := by
  induction b generalizing pos m j with
  | zero =>
    by_cases hm : m=0 <;> by_cases hg : draw j m < m <;> simp [bandRequests, streamBand, hm, hg]
  | succ b ih =>
    rw [streamBand, bandRequests]
    by_cases hm : m=0
    · simp [hm]
    by_cases hg : draw j m < m
    · simpa only [hm, hg, ↓reduceIte, List.length_cons, Nat.succ_eq_add_one] using
        congrArg (·+1) (ih (pos+draw j m+1) (m-(draw j m+1)) (j+1))
    · simp [hm,hg]

private theorem bandRequests_bounds (draw : ℕ → ℕ → ℕ) (b m j : ℕ) (v : ℕ × ℕ)
    (hv : v ∈ bandRequests draw b m j) :
    j ≤ v.1 ∧ v.1 < j+b+1 ∧ v.1 < j+m ∧ v.2 ≤ m := by
  induction b generalizing m j with
  | zero =>
    by_cases hm : m=0
    · simp [bandRequests,hm] at hv
    have he : v = (j,m) := by simpa [bandRequests,hm] using hv
    subst v
    change j ≤ j ∧ j < j+0+1 ∧ j < j+m ∧ m ≤ m
    omega
  | succ b ih =>
    by_cases hm : m=0
    · simp [bandRequests,hm] at hv
    rw [bandRequests, ite_eq_right hm, List.mem_cons] at hv
    rcases hv with rfl | ht
    · change j ≤ j ∧ j < j+(b+1)+1 ∧ j < j+m ∧ m ≤ m
      omega
    by_cases hg : draw j m < m
    · rw [ite_eq_left hg] at ht
      obtain ⟨_,_,_,_⟩ := ih _ _ ht
      omega
    · simp [hg] at ht

private theorem bandRequests_sorted (draw : ℕ → ℕ → ℕ) (b m j : ℕ) :
    ((bandRequests draw b m j).map Prod.fst).Pairwise (· < ·) := by
  induction b generalizing m j with
  | zero => by_cases hm : m=0 <;> simp [bandRequests,hm]
  | succ b ih =>
    by_cases hm : m=0
    · simp [bandRequests,hm]
    by_cases hg : draw j m < m
    · simp only [bandRequests, hm, hg, ↓reduceIte, List.map_cons, List.pairwise_cons]
      refine ⟨?_,ih _ _⟩
      intro a ha
      rcases List.mem_map.mp ha with ⟨v,hv,rfl⟩
      exact (bandRequests_bounds draw _ _ _ v hv).1
    · simp [bandRequests,hm,hg]

variable {Level State Reply : Type*}

def nextRequestState (ctl : PaidControl Level State Reply) (state : State) (l : Level) (old : List ℕ) :
    Funded → Option (State × List ℕ)
  | .dense .. => none
  | .complete bought =>
    let paid := old.merge bought (· ≤ ·)
    ((ctl state l paid).2).map fun s => (s,paid)

/-- Each entry records the current level, unique slot in that level, and the
truncation length passed to the inverse. The overrun request is included. -/
def runRequests (n cap : ℕ) (d : Level → List ℕ → ℕ → ℕ → ℕ) (ctl : PaidControl Level State Reply) :
    List Level → State → List ℕ → List (Level × ℕ × ℕ)
  | [], _, _ => []
  | l::ls, state, old =>
    let draw := d l old
    let out := (streamBand old draw (cap-old.length) 0 (n-old.length) 0).1
    ((bandRequests draw (cap-old.length) (n-old.length) 0).map (Prod.mk l)) ++
      match nextRequestState ctl state l old out with
      | none => []
      | some (next,paid) => runRequests n cap d ctl ls next paid

theorem runRequests_length (n cap : ℕ) (d : Level → List ℕ → ℕ → ℕ → ℕ)
    (ctl : PaidControl Level State Reply) (ls : List Level) (st : State) (old : List ℕ) :
    (runRequests n cap d ctl ls st old).length = (runStream n cap d ctl ls st old).2 := by
  induction ls generalizing st old with
  | nil => rfl
  | cons l ls ih =>
    let b := cap-old.length
    let m := n-old.length
    have hcount := bandRequests_length old (d l old) b 0 m 0
    rcases hout : streamBand old (d l old) b 0 m 0 with ⟨out,cnt⟩
    dsimp only [b,m] at hcount hout
    cases out with
    | dense bought trigger => simp [runRequests,runStream,hout,nextRequestState,hcount]
    | complete bought =>
      rcases hctl : ctl st l (old.merge bought (· ≤ ·)) with ⟨reply,next⟩
      cases next <;> simp [runRequests,runStream,hout,nextRequestState,hctl,hcount,ih]

/-- Every actual gap argument fits the slot count and uniform-in-length tail budget. -/
theorem runRequests_bounds (n cap : ℕ) (d : Level → List ℕ → ℕ → ℕ → ℕ)
    (ctl : PaidControl Level State Reply) (ls : List Level) (st : State) (old : List ℕ)
    (r : Level × ℕ × ℕ) (hr : r ∈ runRequests n cap d ctl ls st old) :
    r.1 ∈ ls ∧ r.2.1 < min (n+1) (cap+1) ∧ r.2.2 ≤ n := by
  induction ls generalizing st old with
  | nil => simp [runRequests] at hr
  | cons l ls ih =>
    rw [runRequests, List.mem_append] at hr
    rcases hr with h | h
    · rcases List.mem_map.mp h with ⟨v,hv,rfl⟩
      obtain ⟨_,_,_,_⟩ := bandRequests_bounds _ _ _ _ v hv
      change l ∈ l::ls ∧ v.1 < min (n+1) (cap+1) ∧ v.2 ≤ n
      exact ⟨List.mem_cons_self, lt_min (by omega) (by omega), by omega⟩
    · split at h
      · simp at h
      · obtain ⟨hl, hs⟩ := ih _ _ h
        exact ⟨List.mem_cons_of_mem _ hl, hs⟩

theorem runRequests_nodup (n cap : ℕ) (d : Level → List ℕ → ℕ → ℕ → ℕ)
    (ctl : PaidControl Level State Reply) (ls : List Level) (st : State) (old : List ℕ) (hn : ls.Nodup) :
    ((runRequests n cap d ctl ls st old).map (fun v => (v.1,v.2.1))).Nodup := by
  induction ls generalizing st old with
  | nil => simp [runRequests]
  | cons l ls ih =>
    obtain ⟨hnot, htail⟩ := List.nodup_cons.mp hn
    rw [runRequests, List.map_append, List.nodup_append]
    refine ⟨?_,?_,?_⟩
    · rw [List.map_map]
      change (List.map ((Prod.mk l) ∘ (Prod.fst : ℕ × ℕ → ℕ)) _).Nodup
      rw [← List.map_map (g := Prod.mk l) (f := Prod.fst)]
      apply List.Nodup.map (fun _ _ he => congrArg Prod.snd he)
      exact (bandRequests_sorted _ _ _ _).imp (fun h => ne_of_lt h)
    · split
      · simp
      · exact ih _ _ htail
    · intro a ha b hb he
      rcases List.mem_map.mp ha with ⟨_,hv,rfl⟩
      rcases List.mem_map.mp hv with ⟨v,_,rfl⟩
      rcases List.mem_map.mp hb with ⟨row,hr,rfl⟩
      split at hr
      · simp at hr
      · have hl := (runRequests_bounds _ _ _ _ _ _ _ _ hr).1
        apply hnot
        simpa only [show l = row.1 from congrArg Prod.fst he] using hl

end KVReads.SharedMarks.ChargedBits
