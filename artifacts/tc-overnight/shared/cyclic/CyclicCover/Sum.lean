module

/-! Finite sums of natural numbers, including rotation and averaging. -/

@[expose] public section

namespace CyclicCover

def total (n : Nat) (f : Nat → Nat) : Nat := ((List.range n).map f).sum

namespace total

variable {n : Nat} {f g : Nat → Nat}

theorem zero (f : Nat → Nat) : total 0 f = 0 := rfl

theorem succ (n : Nat) (f : Nat → Nat) : total (n + 1) f = total n f + f n := by
  simp [total, List.range_succ, List.sum_append]

theorem mono (h : ∀ i, i < n → f i ≤ g i) : total n f ≤ total n g := by
  induction n with
  | zero => exact Nat.le_refl 0
  | succ n ih =>
    rw [succ, succ]
    exact Nat.add_le_add (ih fun i hi => h i (Nat.lt_succ_of_lt hi)) (h n (Nat.lt_succ_self n))

theorem congr (h : ∀ i, i < n → f i = g i) : total n f = total n g :=
  Nat.le_antisymm (mono fun i hi => Nat.le_of_eq (h i hi))
    (mono fun i hi => Nat.le_of_eq (h i hi).symm)

theorem term (f : Nat → Nat) {i : Nat} (hi : i < n) : f i ≤ total n f := by
  induction n with
  | zero => omega
  | succ n ih =>
    rw [succ]
    rcases Nat.lt_or_eq_of_le (Nat.le_of_lt_succ hi) with h | rfl
    · exact Nat.le_trans (ih h) (Nat.le_add_right _ _)
    · exact Nat.le_add_left _ _

theorem const (n a : Nat) : total n (fun _ => a) = n * a := by
  induction n with
  | zero => rw [zero, Nat.zero_mul]
  | succ n ih => rw [succ, ih, Nat.succ_mul]

theorem add (n : Nat) (f g : Nat → Nat) :
    total n (fun i => f i + g i) = total n f + total n g := by
  induction n with
  | zero => rfl
  | succ n ih => rw [succ, succ n f, succ n g, ih]; omega

theorem mul (n c : Nat) (f : Nat → Nat) :
    total n (fun i => f i * c) = total n f * c := by
  induction n with
  | zero => rw [zero, zero, Nat.zero_mul]
  | succ n ih => rw [succ, succ n f, ih, Nat.add_mul]

theorem swap (n m : Nat) (h : Nat → Nat → Nat) :
    total n (fun i => total m (h i)) = total m (fun j => total n (fun i => h i j)) := by
  induction n with
  | zero => simp only [zero, const, Nat.mul_zero]
  | succ n ih =>
    simp only [succ, ih, add]

theorem shift (n : Nat) (f : Nat → Nat) :
    total n (fun i => f (i + 1)) + f 0 = total n f + f n := by
  induction n with
  | zero => rfl
  | succ n ih => rw [succ, succ n f]; omega

theorem rotate (n t : Nat) (f : Nat → Nat) :
    total n (fun i => f ((i + t) % n)) = total n f := by
  induction t with
  | zero =>
    exact congr fun i hi => by rw [Nat.add_zero, Nat.mod_eq_of_lt hi]
  | succ t ih =>
    have h := shift n (fun i => f ((i + t) % n))
    simp only [Nat.zero_add, Nat.add_mod_left] at h
    rw [← ih]
    simpa only [Nat.succ_add, Nat.add_succ] using Nat.add_right_cancel h

/-- If every fiber requires a * count ≥ w and there are at most limit
incidences, the floor of limit/d must still suffice. -/
theorem average {d w a limit : Nat} (hd : 0 < d) (count : Nat → Nat)
    (upper : total d count ≤ limit) (lower : ∀ i, i < d → w ≤ a * count i) :
    w ≤ a * (limit / d) := by
  apply Nat.le_of_not_lt
  intro h
  have every : ∀ i, i < d → limit / d + 1 ≤ count i :=
    fun i hi => Nat.lt_of_mul_lt_mul_left (Nat.lt_of_lt_of_le h (lower i hi))
  have hsum := Nat.le_trans (mono every) upper
  rw [const, Nat.mul_comm] at hsum
  exact Nat.not_succ_le_self _ ((Nat.le_div_iff_mul_le hd).mpr hsum)

end total

end CyclicCover
