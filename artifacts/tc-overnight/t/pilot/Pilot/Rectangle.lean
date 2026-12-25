module

public import Pilot.Law

@[expose] public section

namespace Pilot

/-- Sampled insiders beaten by outsider `o` in the full order. -/
def hits (u : List Nat) (o : Nat) : Nat := u.countP (fun i => decide (o < i))

/-- All reversed cross pairs, counted once by their outsider. -/
def inversions (u v : List Nat) : Nat := total v (hits u)

/-- `j` outsiders have already been processed. The next outsider is number `j+1`. -/
def scan (u : List Nat) (j : Nat) : List Nat → Nat
  | [] => 0
  | o :: v => max ((j+1) * hits u o) (scan u (j+1) v)

/-- The paper's maximum rectangle area for outsiders in increasing rank. -/
def area (u v : List Nat) : Nat := scan u 0 v

/-- All marked outsiders beat all marked insiders. -/
def Crosses (u v : List Nat) (p q : Nat → Bool) : Prop :=
  ∀ i ∈ u, ∀ o ∈ v, p i → q o → o < i

variable {u v : List Nat} {p q : Nat → Bool}

/-- At the last marked outsider, all marked insiders still lie below it. -/
private theorem scan_lower (cross : Crosses u v p q) (j : Nat) (hv : 0 < v.countP q) :
    (j + v.countP q) * u.countP p ≤ scan u j v := by
  induction v generalizing j with
  | nil => simp at hv
  | cons o v ih =>
    rw [scan]
    by_cases h : 0 < v.countP q
    · have step : j + (o :: v).countP q ≤ j + 1 + v.countP q := by
        rw [List.countP_cons]
        split <;> omega
      have rest : Crosses u v p q :=
        fun i hi x hx => cross i hi x (List.mem_cons_of_mem _ hx)
      exact Nat.le_trans (Nat.mul_le_mul_right _ step)
        (Nat.le_trans (ih rest (j+1) h) (Nat.le_max_right ..))
    · have tail := Nat.eq_zero_of_not_pos h
      have marked : q o = true := by
        rw [List.countP_cons, tail] at hv
        split at hv <;> simp_all
      rw [List.countP_cons_of_pos marked, tail, Nat.zero_add]
      have one : u.countP p ≤ hits u o :=
        List.countP_mono_left (fun i hi pi =>
          decide_eq_true (cross i hi o (List.mem_cons_self ..) pi marked))
      exact Nat.le_trans (Nat.mul_le_mul_left _ one) (Nat.le_max_left ..)

theorem rectangle_lower (cross : Crosses u v p q) :
    u.countP p * v.countP q ≤ area u v := by
  by_cases h : 0 < v.countP q
  · simpa only [area, Nat.zero_add, Nat.mul_comm (v.countP q)] using scan_lower cross 0 h
  · simp [Nat.eq_zero_of_not_pos h]

private theorem scan_upper (u : List Nat) (ord : v.Pairwise (· < ·)) (j M : Nat)
    (bound : ∀ o ∈ v, hits u o ≤ M) :
    scan u j v ≤ j*M + inversions u v := by
  induction v generalizing j M with
  | nil => simp [scan]
  | cons o v ih =>
    obtain ⟨first, tail⟩ := List.pairwise_cons.mp ord
    have mono : ∀ r ∈ v, hits u r ≤ hits u o := by
      intro r hr
      apply List.countP_mono_left
      intro i _ hi
      exact decide_eq_true (Nat.lt_trans (first r hr) (of_decide_eq_true hi))
    have step : (j+1)*hits u o ≤ j*M + hits u o := by
      rw [Nat.succ_mul]
      exact Nat.add_le_add_right (Nat.mul_le_mul_left _ (bound o (List.mem_cons_self ..))) _
    rw [scan, inversions, total_cons, ← Nat.add_assoc]
    apply Nat.max_le.mpr
    exact ⟨Nat.le_trans step (Nat.le_add_right ..),
      Nat.le_trans (ih tail (j+1) _ mono) (Nat.add_le_add_right step _)⟩

theorem area_le_inversions (u : List Nat) (ord : v.Pairwise (· < ·)) :
    area u v ≤ inversions u v := by
  simpa [area] using scan_upper u ord 0 u.length (fun _ _ => List.countP_le_length)

private theorem later_zero {j : Nat} (hj : 1 ≤ j) (h : scan u j v ≤ 1) :
    inversions u v = 0 := by
  induction v generalizing j with
  | nil => rfl
  | cons o v ih =>
    rw [scan, Nat.max_le] at h
    have zero : hits u o = 0 := by
      by_cases pos : 0 < hits u o
      · have alt := Nat.mul_le_mul (show 2 ≤ j+1 by omega) pos
        omega
      · omega
    rw [inversions, total_cons, zero, Nat.zero_add]
    exact ih (Nat.le.step hj) h.2

/-- The deployed gate at one is exactly the rectangle gate at one. -/
theorem gate_iff (u : List Nat) (ord : v.Pairwise (· < ·)) :
    area u v ≤ 1 ↔ inversions u v ≤ 1 := by
  constructor
  · intro h
    cases v with
    | nil => exact Nat.zero_le _
    | cons o v =>
      rw [area, scan, Nat.max_le, Nat.one_mul] at h
      have z := later_zero (Nat.le_refl _) h.2
      rw [inversions, total_cons, ← inversions, z, Nat.add_zero]
      exact h.1
  · exact fun h => Nat.le_trans (area_le_inversions u ord) h

/-- Exact rectangle of reversed pairs. -/
theorem inversions_eq
    (exactCross : ∀ i ∈ u, ∀ o ∈ v, o < i ↔ p i ∧ q o) :
    inversions u v = u.countP p * v.countP q := by
  induction v with
  | nil => simp [inversions]
  | cons o v ih =>
    have tail := ih (fun i hi r hr => exactCross i hi r (List.mem_cons_of_mem _ hr))
    have atHead := fun i hi => exactCross i hi o (List.mem_cons_self ..)
    rw [inversions, total_cons, ← inversions, tail, List.countP_cons]
    cases ho : q o with
    | false =>
      have eq : hits u o = 0 := by
        apply List.countP_eq_zero.mpr
        intro i hi h
        exact Bool.false_ne_true (ho.symm.trans ((atHead i hi).mp (of_decide_eq_true h)).2)
      simp [eq]
    | true =>
      have eq : hits u o = u.countP p := by
        apply List.countP_congr
        intro i hi
        simp only [decide_eq_true_eq, atHead i hi, ho, and_true]
      simp [eq, Nat.mul_succ, Nat.add_comm]

end Pilot
