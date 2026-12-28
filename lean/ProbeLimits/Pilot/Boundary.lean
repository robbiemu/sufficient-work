module

public import ProbeLimits.Pilot.Hinge

/-! The implementation starts with zero vertices and iterates the same
two branches throughout. These identities give the manuscript's stopping
rules and show why an unavailable branch contributes zero. -/

public section

namespace ProbeLimits.Pilot

variable {n m j r : ℕ}

private theorem pairs (n : ℕ) : (n+1).choose 2 = n + n.choose 2 := by
  rw [Nat.choose_succ_succ n 1, Nat.choose_one_right]

theorem impossible_edges (h : n.choose 2 < m) : B n m j r = 0 := by
  induction n generalizing m j r with
  | zero => rw [B,ite_eq_right (by omega)]
  | succ n ih =>
    rw [pairs] at h
    have h₁ : n.choose 2 < m := by omega
    have h₂ : n.choose 2 < m-n := by omega
    simp [B,step,ih h₁,ih h₂]

theorem impossible_sample (h : n < j) : B n m j r = 0 := by
  induction n generalizing m j r with
  | zero => rw [B,ite_eq_right (by omega)]
  | succ n ih =>
    have h₁ : n < j := by omega
    have h₂ : n < j-1 := by omega
    simp [B,step,ih h₁,ih h₂]

/-- A feasible branch rule shared by the empty, singleton and full samples. -/
private theorem boundary {p q v : ℕ} (h : m ≤ (n+1).choose 2)
    (iso : p = if m ≤ n.choose 2 then v else 0)
    (uni : n ≤ m → q = v) :
    max p (if n ≤ m then q else 0) = v := by
  rw [pairs] at h
  by_cases hm : n ≤ m
  · rw [ite_eq_left hm,uni hm,iso]
    split <;> simp
  · have lo : m ≤ n.choose 2 := by
      cases n with
      | zero => omega
      | succ n =>
        rw [pairs]
        omega
    rw [ite_eq_right hm,iso,ite_eq_left lo,Nat.max_zero]

theorem empty_sample (h : m ≤ n.choose 2) : B n m 0 r = r := by
  induction n generalizing m with
  | zero =>
    have hm : m = 0 := by simpa using h
    simp [B,hm]
  | succ n ih =>
    simp only [B,step,ite_eq_left, Nat.add_zero]
    apply boundary h
    · split
      · exact ih (by assumption)
      · exact impossible_edges (by omega)
    · rw [pairs] at h
      intro
      exact ih (by omega)

theorem single_sample (h : m ≤ n.choose 2) : B n m 1 r = r*n := by
  induction n generalizing m with
  | zero => simp [B]
  | succ n ih =>
    simp only [B,step,Nat.one_ne_zero, ↓reduceIte,Nat.sub_self,Nat.sub_zero,Nat.mul_succ]
    apply boundary h
    · split
      · next he => rw [ih he,empty_sample he]
      · next he => simp [impossible_edges (Nat.lt_of_not_ge he)]
    · rw [pairs] at h
      intro
      have h' : m-n ≤ n.choose 2 := by omega
      rw [ih h',empty_sample h']

theorem full_sample (h : m ≤ n.choose 2) : B n m n r = r-m := by
  induction n generalizing m r with
  | zero =>
    have hm : m = 0 := by simpa using h
    simp [B,hm]
  | succ n ih =>
    simp only [B,step,Nat.succ_ne_zero, ↓reduceIte,Nat.add_sub_cancel,
      impossible_sample (Nat.lt_succ_self n),Nat.zero_add]
    apply boundary h
    · split
      · exact ih (by assumption)
      · exact impossible_edges (by omega)
    · rw [pairs] at h
      intro
      rw [ih (show m-n ≤ n.choose 2 by omega)]
      omega

theorem empty_graph (n j r : ℕ) : B n 0 j r = r * n.choose j := by
  induction n generalizing j with
  | zero => cases j <;> simp [B]
  | succ n ih =>
    cases j with
    | zero => simp [empty_sample]
    | succ j =>
      rw [B,step]
      cases n with
      | zero =>
        cases j with
        | zero => simp [B]
        | succ j => simp [B,Nat.choose_eq_zero_of_lt (show 1 < j+1+1 by omega)]
      | succ n =>
        rw [Nat.choose_succ_succ (n+1) j,Nat.mul_add]
        simp [ih]
        omega

end ProbeLimits.Pilot
