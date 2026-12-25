module

public import DecisionCertificates.StrictCutoff.LinearChallenge

/-! Eliminate a coordinate, orient a largest component of the resulting
null vector, then lock the adaptive path to its measurements at z. -/

@[expose] public section

namespace DecisionCertificates.StrictCutoff.Linear

open Prefix.Coefficients

variable {n k : Nat}

private theorem dot_scale (a : Rat) (x y : Vec n) :
    dot x (fun i => a * y i) = a * dot x y := by
  simpa only [Rat.zero_mul, Rat.add_zero] using dot_linear a 0 y y x

private theorem dot_zero (x : Vec n) : dot x (fun _ => 0) = 0 := by
  simpa only [Rat.zero_mul] using dot_scale 0 x x

/-- Swap the pivot row with row zero and retain the other k rows. -/
private def skip (r : Fin (k + 1)) (j : Fin k) : Fin (k + 1) :=
  if j.succ = r then 0 else j.succ

private theorem cover {r : Fin (k + 1)} {P : Fin (k + 1) → Prop} (pivot : P r)
    (rest : ∀ j, P (skip r j)) (i : Fin (k + 1)) : P i := by
  cases i using Fin.cases with
  | zero =>
    cases r using Fin.cases with
    | zero => exact pivot
    | succ r => simpa [skip] using rest r
  | succ j =>
    by_cases h : j.succ = r
    · exact h.symm ▸ pivot
    · simpa [skip, h] using rest j

private def tail (a : Vec (n + 1)) : Vec n := fun i => a i.succ

/-- Solve the pivot equation p for the leading coordinate of the vector. -/
private def lift (p : Vec (n + 1)) (y : Vec n) : Vec (n + 1) :=
  Fin.cases (-(dot (tail p) y / p 0)) y

private def reduce (p a : Vec (n + 1)) : Vec n :=
  fun j => a j.succ - (a 0 / p 0) * p j.succ

private theorem pivot_zero (p : Vec (n + 1)) (y : Vec n) (hp : p 0 ≠ 0) :
    dot p (lift p y) = 0 := by
  change p 0 * -(dot (tail p) y / p 0) + dot (tail p) y = 0
  rw [Rat.mul_neg, Rat.mul_comm, Rat.div_mul_cancel hp, Rat.neg_add_cancel]

private theorem reduce_dot (p a : Vec (n + 1)) (y : Vec n) :
    dot a (lift p y) = dot (reduce p a) y := by
  change a 0 * -(dot (tail p) y / p 0) + dot (tail a) y =
    dot (fun j => tail a j - (a 0 / p 0) * tail p j) y
  conv =>
    rhs
    rw [dot_comm, dot_sub_mul, dot_comm y, dot_comm y]
  simp only [Rat.div_def]
  grind

/-- A zero first column immediately gives a witness. Otherwise pivot on
that column. The reduced problem loses one scalar equation and one variable,
and lifting copies the entire nonzero tail. -/
theorem null_vector (A : Fin k → Vec n) (h : k < n) :
    ∃ v : Vec n, (∃ i, v i ≠ 0) ∧ ∀ j, dot (A j) v = 0 := by
  induction k generalizing n with
  | zero =>
    exact ⟨fun _ => 1, ⟨⟨0, h⟩, show (1 : Rat) ≠ 0 by decide⟩, fun j => Fin.elim0 j⟩
  | succ k ih =>
    cases n with
    | zero => omega
    | succ n =>
      by_cases pivot : ∃ r, A r 0 ≠ 0
      · obtain ⟨r, hr⟩ := pivot
        obtain ⟨y, ⟨i, hi⟩, hy⟩ :=
          ih (fun j => reduce (A r) (A (skip r j))) (Nat.lt_of_succ_lt_succ h)
        refine ⟨lift (A r) y, ⟨i.succ, hi⟩, ?_⟩
        refine cover (r := r) (P := fun j => dot (A j) (lift (A r) y) = 0) (pivot_zero _ y hr) ?_
        intro j
        rw [reduce_dot]
        exact hy j
      · let e : Vec (n + 1) := Fin.cases 1 (fun _ => 0)
        refine ⟨e, ⟨0, show (1 : Rat) ≠ 0 by decide⟩, ?_⟩
        intro j
        have hj : A j 0 = 0 := Decidable.byContradiction fun hn => pivot ⟨j, hn⟩
        change A j 0 * 1 + dot (tail (A j)) (fun _ => 0) = 0
        rw [hj, Rat.zero_mul, dot_zero, Rat.add_zero]

private theorem largest (x : Vec n) (start : Fin n) (l : List (Fin n)) :
    ∃ i, ∀ j ∈ l, (x j).abs ≤ (x i).abs := by
  induction l with
  | nil => exact ⟨start, by simp⟩
  | cons j l ih =>
    obtain ⟨i, hi⟩ := ih
    rcases Rat.le_total (a := (x j).abs) (b := (x i).abs) with h | h
    · exact ⟨i, List.forall_mem_cons.mpr ⟨h, hi⟩⟩
    · exact ⟨j, List.forall_mem_cons.mpr ⟨Rat.le_refl, fun k hk => Rat.le_trans (hi k hk) h⟩⟩

private theorem abs_scale {a : Rat} (ha : 0 ≤ a) (x : Rat) :
    (a * x).abs = a * x.abs := by
  rcases Rat.nonneg_total x with h | h
  · rw [Rat.abs_of_nonneg (Rat.mul_nonneg ha h), Rat.abs_of_nonneg h]
  · rw [← Rat.abs_neg (x := a * x), ← Rat.mul_neg, Rat.abs_of_nonneg (Rat.mul_nonneg ha h),
      ← Rat.abs_neg (x := x), Rat.abs_of_nonneg h]

/-- A rational direction in the common kernel meets the boundary of the
unit cube. This uses no bound on the magnitudes of the read coefficients. -/
theorem unit_kernel (A : Fin k → Vec n) (h : k < n) :
    ∃ (v : Vec n) (i : Fin n), (∀ j, dot (A j) v = 0) ∧
      (∀ j, (v j).abs ≤ 1) ∧ (v i).abs = 1 := by
  obtain ⟨x, ⟨r, hr⟩, hx⟩ := null_vector A h
  obtain ⟨i, hi⟩ := largest x r (List.finRange n)
  have pos : 0 < (x i).abs := by
    have := Rat.abs_pos_iff.mpr hr
    have := hi r (List.mem_finRange r)
    grind
  have nonneg := Rat.le_of_lt (Rat.inv_pos.mpr pos)
  have eq := Rat.inv_mul_cancel _ (Rat.ne_of_gt pos)
  refine ⟨fun j => (x i).abs⁻¹ * x j, i, ?_, ?_, ?_⟩
  · intro j
    rw [dot_scale, hx, Rat.mul_zero]
  · intro j
    rw [abs_scale nonneg, ← eq]
    exact Rat.mul_le_mul_of_nonneg_left (hi j (List.mem_finRange j)) nonneg
  · rw [abs_scale nonneg, eq]

variable {z σ L : Vec n} {f : Vec n → Fin n → Bool}

private theorem orient (A : Fin k → Vec n) (h : k < n) (flips : Flips z f σ L) :
    ∃ (v : Vec n) (i : Fin n), (∀ j, dot (A j) v = 0) ∧
      (∀ j, (v j).abs ≤ 1) ∧ v i = σ i := by
  obtain ⟨v, i, hv, box, hi⟩ := unit_kernel A h
  by_cases good : v i = σ i
  · exact ⟨v, i, hv, box, good⟩
  refine ⟨fun j => -v j, i, ?_, ?_, ?_⟩
  · intro j
    simpa only [Rat.neg_mul, Rat.one_mul, hv, Rat.mul_zero] using dot_scale (-1) (A j) v
  · intro j
    rw [Rat.abs_neg]
    exact box j
  · have := (flips i).1
    rw [Rat.abs] at hi
    split at hi <;> grind

/-- A concrete collision in the signed box for some claimed label. -/
theorem collision (A : Fin k → Vec n) (h : k < n) (flips : Flips z f σ L) :
    ∃ (i : Fin n) (v : Vec n), (∀ j, (v j).abs ≤ 1) ∧ v i = σ i ∧
      project A (fun j => z j + L i * v j) = project A z ∧
      f (fun j => z j + L i * v j) i ≠ f z i := by
  obtain ⟨v, i, hv, box, hi⟩ := orient A h flips
  refine ⟨i, v, box, hi, ?_, (flips i).2.2 v box hi⟩
  funext j
  simpa only [project, Rat.one_mul, hv, Rat.mul_zero, Rat.add_zero]
    using dot_linear 1 (L i) z v (A j)

/-- The fixed-query lower bound. The soundness condition needs only
the fiber at z and only the labels claimed there. -/
theorem bound (A : Fin k → Vec n) (flips : Flips z f σ L)
    (sound : ∀ x, project A x = project A z → f x = f z) : n ≤ k := by
  apply Nat.le_of_not_gt
  intro h
  obtain ⟨i, v, _, _, same, different⟩ := collision A h flips
  exact different (congrFun (sound _ same) i)

/-- On the fiber of the rows read on the original path, each continuation
is selected by the same observed scalar. -/
theorem Reads.fiber {α : Type} {t : Vec n → α} (reads : Reads z k t) :
    ∃ A : Fin k → Vec n, ∀ x, project A x = project A z → t x = t z := by
  induction reads with
  | stop a => exact ⟨Fin.elim0, fun _ _ => rfl⟩
  | step q next _ ih =>
    obtain ⟨A, hA⟩ := ih
    refine ⟨Fin.cases q A, ?_⟩
    intro x same
    have head : dot q x = dot q z := congrFun same 0
    change next (dot q x) x = next (dot q z) z
    rw [head]
    exact hA x (funext fun j => congrFun same j.succ)

theorem solve : Challenge := by
  intro n k α z f σ L t flips reads sound
  obtain ⟨A, hA⟩ := reads.fiber
  exact bound A flips fun x same => sound x (hA x same)

/-- Applied to the labels on which the certifier did not abstain at z. -/
theorem certified {t : Vec n → Fin n → Option Bool} (flips : Flips z f σ L)
    (reads : Reads z k t) (claimed : ∀ i, ∃ b, t z i = some b)
    (sound : ∀ x i b, t x i = some b → b = f x i) : n ≤ k := by
  refine solve flips reads ?_
  intro x same
  funext i
  obtain ⟨b, hb⟩ := claimed i
  exact (sound x i b ((congrFun same i).trans hb)).symm.trans (sound z i b hb)

private theorem coordinate (i : Fin n) :
    ∃ q : Vec n, ∀ x : Vec n, dot q x = x i := by
  induction n with
  | zero => exact Fin.elim0 i
  | succ n ih =>
    cases i using Fin.cases with
    | zero =>
      refine ⟨Fin.cases 1 (fun _ => 0), fun x => ?_⟩
      change 1 * x 0 + dot (fun _ => 0) (tail x) = x 0
      rw [Rat.one_mul, dot_comm, dot_zero, Rat.add_zero]
    | succ i =>
      obtain ⟨q, hq⟩ := ih i
      refine ⟨Fin.cases 0 q, fun x => ?_⟩
      change 0 * x 0 + dot q (tail x) = x i.succ
      rw [Rat.zero_mul, Rat.zero_add, hq]
      rfl

theorem Reads.coordinates {α : Type} (z : Vec n) (p : Fin k → Fin n) (g : Vec k → α) :
    Reads z k (fun x => g (fun j => x (p j))) := by
  induction k with
  | zero =>
    have h : (fun x : Vec n => g (fun j => x (p j))) = (fun _ => g Fin.elim0) :=
      funext fun _ => congrArg g (funext fun i => Fin.elim0 i)
    rw [h]
    exact .stop _
  | succ k ih =>
    obtain ⟨q, hq⟩ := coordinate (p 0)
    let next := fun (a : Rat) (x : Vec n) => g (Fin.cases a (fun j => x (p j.succ)))
    have eq : (fun x : Vec n => g (fun j => x (p j))) = fun x => next (dot q x) x := by
      funext x
      rw [hq]
      exact congrArg g (funext fun j => Fin.cases rfl (fun _ => rfl) j)
    rw [eq]
    exact .step q next (ih (fun j => p j.succ) (fun y => g (Fin.cases (dot q z) y)))

/-- The count is sharp in this information model. Reading all coordinates
permits arbitrary postprocessing, whose arithmetic cost is not modeled. -/
theorem sharp {α : Type} (z : Vec n) (t : Vec n → α) : Reads z n t :=
  Reads.coordinates z (fun i => i) t

end DecisionCertificates.StrictCutoff.Linear
