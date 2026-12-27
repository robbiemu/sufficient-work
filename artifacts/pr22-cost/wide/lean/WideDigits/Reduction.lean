module

/-! Absolute sums control every ordinary reduction of a signed integer dot. -/

@[expose] public section

namespace WideDigits

variable {α : Type}

def total (xs : List α) (f : α → Int) : Int := (xs.map f).sum
def mass (xs : List α) (f : α → Int) : Nat := (xs.map (fun p => (f p).natAbs)).sum

theorem total_append (xs ys : List α) (f : α → Int) :
    total (xs ++ ys) f = total xs f + total ys f := by simp [total]

theorem mass_append (xs ys : List α) (f : α → Int) :
    mass (xs ++ ys) f = mass xs f + mass ys f := by simp [mass]

theorem total_perm {xs ys : List α} (order : xs.Perm ys) (f : α → Int) :
    total xs f = total ys f :=
  (order.map f).foldr_eq' (f := (· + ·)) (fun _ _ _ _ _ => Int.add_left_comm ..) 0

theorem mass_perm {xs ys : List α} (order : xs.Perm ys) (f : α → Int) :
    mass xs f = mass ys f := (order.map (fun p => (f p).natAbs)).sum_nat

theorem total_le_mass (xs : List α) (f : α → Int) : (total xs f).natAbs ≤ mass xs f := by
  induction xs with
  | nil => simp [total, mass]
  | cons p xs ih =>
    exact Nat.le_trans (Int.natAbs_add_le ..) (Nat.add_le_add_left ih (f p).natAbs)

theorem product_mass_le (xs : List α) (w x : α → Int) (cap : Nat)
    (bound : ∀ p ∈ xs, (w p).natAbs ≤ cap) :
    mass xs (fun p => w p * x p) ≤ mass xs x * cap := by
  induction xs with
  | nil => simp [mass]
  | cons p ps ih =>
    have head := Nat.mul_le_mul_right (x p).natAbs (bound p (by simp))
    have tail := ih (fun q h => bound q (by simp [h]))
    simpa [mass, Int.natAbs_mul, Nat.add_mul, Nat.mul_comm cap] using Nat.add_le_add head tail

theorem mass_le_length (xs : List α) (f : α → Int) (cap : Nat)
    (bound : ∀ p ∈ xs, (f p).natAbs ≤ cap) : mass xs f ≤ xs.length * cap := by
  induction xs with
  | nil => simp [mass]
  | cons p ps ih =>
    have tail := ih (fun q h => bound q (by simp [h]))
    simpa [mass, Nat.succ_mul, Nat.add_comm] using Nat.add_le_add (bound p (by simp)) tail

/-- The selected occurrences and the omitted occurrences partition the row.
    Repeated values retain their multiplicities. -/
theorem partial_le_mass {chosen rest row : List α} (order : (chosen ++ rest).Perm row)
    (f : α → Int) : (total chosen f).natAbs ≤ mass row f := by
  rw [← mass_perm order f, mass_append]
  exact Nat.le_trans (total_le_mass chosen f) (Nat.le_add_right ..)

/-- The operands and mathematical result must be representable as integer values.
    Only operations inside this range constrain a numerical implementation. -/
structure Operations where
  mul : Int → Int → Int
  add : Int → Int → Int
  mul_exact : ∀ a b, a.natAbs < 2^53 → b.natAbs < 2^53 → (a*b).natAbs < 2^53 → mul a b = a*b
  add_exact : ∀ a b, a.natAbs < 2^53 → b.natAbs < 2^53 → (a+b).natAbs < 2^53 → add a b = a+b

inductive Tree (α : Type) where
  | zero
  | leaf (entry : α)
  | add (left right : Tree α)

namespace Tree

def leaves : Tree α → List α
  | .zero => []
  | .leaf p => [p]
  | .add l r => l.leaves ++ r.leaves

def eval (op : Operations) (w x : α → Int) : Tree α → Int
  | .zero => 0
  | .leaf p => op.mul (w p) (x p)
  | .add l r => op.add (l.eval op w x) (r.eval op w x)

theorem eval_exact (t : Tree α) (op : Operations) (w x : α → Int)
    (operands : ∀ p ∈ t.leaves, (w p).natAbs < 2^53 ∧ (x p).natAbs < 2^53)
    (budget : mass t.leaves (fun p => w p * x p) < 2^53) :
    t.eval op w x = total t.leaves (fun p => w p * x p) := by
  let term := fun p => w p * x p
  induction t with
  | zero => rfl
  | leaf p =>
    obtain ⟨hw, hx⟩ := operands p (by simp [leaves])
    simpa [eval, leaves, total] using op.mul_exact (w p) (x p) hw hx (by simpa [leaves, mass] using budget)
  | add l r ihl ihr =>
    change mass (l.leaves ++ r.leaves) term < 2^53 at budget
    have split : mass l.leaves term + mass r.leaves term < 2^53 := by
      simpa [mass_append] using budget
    have bl : mass l.leaves term < 2^53 := by omega
    have br : mass r.leaves term < 2^53 := by omega
    have el := ihl (fun p hp => operands p (List.mem_append_left _ hp)) bl
    have er := ihr (fun p hp => operands p (List.mem_append_right _ hp)) br
    have hl := total_le_mass l.leaves term
    have hr := total_le_mass r.leaves term
    have combined := Int.natAbs_add_le (total l.leaves term) (total r.leaves term)
    change op.add (l.eval op w x) (r.eval op w x) = total (l.leaves ++ r.leaves) term
    rw [el, er, total_append]
    exact op.add_exact (total l.leaves term) (total r.leaves term) (by omega) (by omega) (by omega)

end Tree
end WideDigits
