module

/-!
Tile zero is the least significant bit. Prices (first losses), costs
(second losses) and the inclusive budget are naturals in units of 2^-532.
The executable receives Rows only. Truth is an independent argument to
the specification and proofs.
-/

@[expose] public section

namespace LossGate

structure Loss where
  price : Nat
  cost : Nat

structure Bounds where
  lo : Loss
  hi : Loss

structure Point extends Bounds where
  mask : Nat

abbrev Rows := Nat → Bool → Bounds
abbrev Truth := Nat → Bool → Loss

def lower (r : Rows) : Truth := fun i b => (r i b).lo
def upper (r : Rows) : Truth := fun i b => (r i b).hi

def Contains (priced : Bool) (x : Bounds) (v : Loss) : Prop :=
  x.lo.price ≤ v.price ∧ v.price ≤ x.hi.price ∧
  x.lo.cost ≤ v.cost ∧ v.cost ≤ x.hi.cost ∧
  (priced = true → x.lo.price = x.hi.price)

def Valid (priced : Bool) (r : Rows) (t : Truth) (n : Nat) : Prop :=
  ∀ i < n, ∀ b, Contains priced (r i b) (t i b)

abbrev Earlier (p m q k : Nat) : Prop := p < q ∨ (p = q ∧ m < k)
abbrev AtMost (p m q k : Nat) : Prop := p < q ∨ (p = q ∧ m ≤ k)

/-- The integer comparison used in the protocol is lexicographic. -/
theorem packedKey {n p m q k : Nat} (hm : m < 2^n) (hk : k < 2^n) :
    ((p <<< n) + m ≤ (q <<< n) + k) ↔ AtMost p m q k := by
  rw [Nat.shiftLeft_eq, Nat.shiftLeft_eq]
  unfold AtMost
  rcases Nat.lt_trichotomy p q with h | h | h
  · have := Nat.mul_le_mul_right (2^n) h
    rw [Nat.succ_mul] at this
    omega
  · subst p
    omega
  · have := Nat.mul_le_mul_right (2^n) h
    rw [Nat.succ_mul] at this
    omega

/-- Actual key and actual cost both weakly improve. -/
def NoWorse (v : Loss) (m : Nat) (w : Loss) (k : Nat) : Prop :=
  AtMost v.price m w.price k ∧ v.cost ≤ w.cost

def Loss.add (v w : Loss) : Loss := ⟨v.price + w.price, v.cost + w.cost⟩

def Point.add (x y : Point) : Point :=
  ⟨⟨x.lo.add y.lo, x.hi.add y.hi⟩, x.mask + y.mask⟩

def bit (i : Nat) (b : Bool) : Nat := if b then 2^i else 0

def tile (r : Rows) (i : Nat) (b : Bool) : Point := ⟨r i b, bit i b⟩

/-- Read the high bit, then price the remaining bits recursively. -/
def total (t : Truth) : Nat → Nat → Loss
  | 0, _ => ⟨0,0⟩
  | i+1, m =>
    let b := decide (2^i ≤ m)
    (t i b).add (total t i (m - bit i b))

theorem splitMask {i m : Nat} (hm : m < 2^(i+1)) :
    ∃ b k, k < 2^i ∧ m = bit i b + k := by
  rw [Nat.pow_succ] at hm
  by_cases h : m < 2^i
  · exact ⟨false, m, h, by simp [bit]⟩
  · exact ⟨true, m - 2^i, by omega, by simp [bit]; omega⟩

theorem joinMask {i k : Nat} (b : Bool) (hk : k < 2^i) :
    bit i b + k < 2^(i+1) := by
  rw [Nat.pow_succ]
  cases b <;> simp only [bit, ite_true, Bool.false_eq_true, ite_false] <;> omega

theorem totalStep (t : Truth) {i k : Nat} (b : Bool) (hk : k < 2^i) :
    total t (i+1) (bit i b + k) = (t i b).add (total t i k) := by
  cases b <;> simp [total, bit, Nat.not_le.mpr hk]

theorem totalValid {priced : Bool} {r : Rows} {t : Truth} {n : Nat}
    (valid : Valid priced r t n) {m : Nat} (hm : m < 2^n) :
    Contains priced ⟨total (lower r) n m, total (upper r) n m⟩ (total t n m) := by
  induction n generalizing m with
  | zero => simp [Contains, total]
  | succ i ih =>
    obtain ⟨b, k, small, rfl⟩ := splitMask hm
    have row := valid i (by omega) b
    have tail := ih (fun j hj => valid j (by omega)) small
    rw [totalStep _ b small, totalStep _ b small, totalStep _ b small]
    cases priced <;> simp [Contains, Loss.add, lower, upper] at row tail ⊢ <;> omega

theorem NoWorse.add {v w u z : Loss} {m k l j : Nat}
    (h : NoWorse v m w k) (g : NoWorse u l z j) :
    NoWorse (v.add u) (m+l) (w.add z) (k+j) := by
  simp only [NoWorse, AtMost, Loss.add] at *
  omega

end LossGate
