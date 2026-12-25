module

@[expose] public section

namespace Pilot

variable {α : Type}

def total (xs : List α) (f : α → Nat) : Nat := (xs.map f).sum

@[simp] theorem total_nil (f : α → Nat) : total [] f = 0 := by
  rfl

@[simp] theorem total_cons (x : α) (xs : List α) (f : α → Nat) :
    total (x :: xs) f = f x + total xs f := by
  simp [total]

theorem total_congr {xs : List α} {f g : α → Nat}
    (h : ∀ x ∈ xs, f x = g x) : total xs f = total xs g := by
  unfold total
  rw [List.map_inj_left.mpr h]

theorem total_mono {xs : List α} {f g : α → Nat}
    (h : ∀ x ∈ xs, f x ≤ g x) : total xs f ≤ total xs g := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    rw [total_cons, total_cons]
    exact Nat.add_le_add (h x (List.mem_cons_self ..))
      (ih (fun y hy => h y (List.mem_cons_of_mem _ hy)))

theorem total_const (xs : List α) (c : Nat) :
    total xs (fun _ => c) = xs.length * c := by
  induction xs <;> simp_all [Nat.succ_mul, Nat.add_comm]

private theorem total_add (xs : List α) (f g : α → Nat) :
    total xs (fun x => f x + g x) = total xs f + total xs g := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    rw [total_cons, ih, total_cons, total_cons, Nat.add_add_add_comm]

theorem total_mul (c : Nat) (xs : List α) (f : α → Nat) :
    total xs (fun x => c * f x) = c * total xs f := by
  induction xs <;> simp_all [Nat.mul_add]

variable {β : Type} [DecidableEq β]

private theorem delta (ys : List β) (z : β) (n : Nat) (hd : ys.Nodup) :
    total ys (fun y => if z = y then n else 0) = if z ∈ ys then n else 0 := by
  induction ys with
  | nil => simp
  | cons y ys ih =>
    obtain ⟨hn, ht⟩ := List.nodup_cons.mp hd
    rw [total_cons, ih ht]
    by_cases e : z = y <;> simp [e, hn]

/-- Partition a sum by the value of a finite observation. -/
theorem split_total (xs : List α) (ys : List β) (v : α → β) (f : α → Nat)
    (hd : ys.Nodup) (hv : ∀ x ∈ xs, v x ∈ ys) :
    total xs f =
      total ys (fun y => total (xs.filter (fun x => decide (v x = y))) f) := by
  induction xs with
  | nil => simp [total_const]
  | cons x xs ih =>
    have step (y : β) :
        total ((x :: xs).filter (fun a => decide (v a = y))) f =
        (if v x = y then f x else 0) + total (xs.filter (fun a => decide (v a = y))) f := by
      by_cases e : v x = y <;> simp [e]
    rw [total_cons, ih (fun y hy => hv y (List.mem_cons_of_mem _ hy))]
    simp only [step, total_add, delta _ _ _ hd, ite_eq_left (hv x (List.mem_cons_self ..))]

/-- Regroup a sum by a bounded integer statistic. -/
theorem group_by_value (xs : List α) (v : α → Nat) (f : Nat → Nat) (b : Nat)
    (hv : ∀ x ∈ xs, v x ≤ b) :
    total xs (fun x => f (v x)) =
    total (List.range (b+1)) (fun i =>
      xs.countP (fun x => decide (v x = i)) * f i) := by
  rw [split_total xs (List.range (b+1)) v _ List.nodup_range
    (fun x hx => List.mem_range.mpr (Nat.lt_succ_of_le (hv x hx)))]
  apply total_congr
  intro i _
  rw [List.countP_eq_length_filter, ← total_const]
  exact total_congr (fun _ hx => congrArg f (of_decide_eq_true (List.mem_filter.mp hx).2))

end Pilot
