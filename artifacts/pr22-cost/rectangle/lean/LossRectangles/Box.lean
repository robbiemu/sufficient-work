import Std

/-! A tile is appended on the right. Its option bit is the new high bit.
The two tasks and both options have independently variable integer cells. -/
namespace LossRectangles

def Tiles (α : Type) : Nat → Type
  | 0 => Unit
  | n + 1 => Tiles α n × α

abbrev Mask := Tiles Bool

structure Interval where
  lo : Nat
  hi : Nat
  ordered : lo ≤ hi
  deriving Repr

abbrev Ranges := Tiles (Bool → Interval)
abbrev Values := Tiles (Bool → Nat)

structure Box (n : Nat) where
  price : Ranges n
  cost : Ranges n

structure World (n : Nat) where
  price : Values n
  cost : Values n

def Admits : {n : Nat} → Ranges n → Values n → Prop
  | 0, _, _ => True
  | _ + 1, r, v => Admits r.1 v.1 ∧ ∀ b, (r.2 b).lo ≤ v.2 b ∧ v.2 b ≤ (r.2 b).hi

def Valid {n : Nat} (r : Box n) (v : World n) : Prop :=
  Admits r.price v.price ∧ Admits r.cost v.cost

def total : {n : Nat} → Values n → Mask n → Nat
  | 0, _, _ => 0
  | _ + 1, v, m => total v.1 m.1 + v.2 m.2

def unsigned : {n : Nat} → Mask n → Nat
  | 0, _ => 0
  | n + 1, m => unsigned m.1 + if m.2 then 2 ^ n else 0

def key {n : Nat} (stride : Nat) (v : World n) (m : Mask n) : Nat :=
  stride * total v.price m + unsigned m

theorem unsigned_lt {n : Nat} (m : Mask n) : unsigned m < 2 ^ n := by
  induction n with
  | zero => exact Nat.zero_lt_one
  | succ n ih =>
    obtain ⟨m, b⟩ := m
    have h := ih m
    cases b <;> simp [unsigned, Nat.pow_succ] <;> omega

theorem unsigned_injective {n : Nat} {x y : Mask n} (h : unsigned x = unsigned y) : x = y := by
  induction n with
  | zero => rfl
  | succ n ih =>
    obtain ⟨x, b⟩ := x
    obtain ⟨y, c⟩ := y
    have hx := unsigned_lt x
    have hy := unsigned_lt y
    cases b <;> cases c
    · exact Prod.ext (ih (by simpa [unsigned] using h)) rfl
    · simp [unsigned] at h
      omega
    · simp [unsigned] at h
      omega
    · exact Prod.ext (ih (by simpa [unsigned] using h)) rfl

/-- The unsigned mask can be recovered even when the first losses tie. -/
theorem key_injective {n stride : Nat} (wide : 2 ^ n ≤ stride) {v : World n} {x y : Mask n}
    (h : key stride v x = key stride v y) : x = y := by
  have recover (m : Mask n) : key stride v m % stride = unsigned m := by
    rw [key, Nat.mul_add_mod_self_left, Nat.mod_eq_of_lt (Nat.lt_of_lt_of_le (unsigned_lt m) wide)]
  apply unsigned_injective
  rw [← recover x, h, recover y]

/-- At the deployment stride, packed-key order is first-loss order followed
by unsigned-mask order on ties. -/
theorem key_lt_iff {n stride : Nat} (wide : 2 ^ n ≤ stride) (v : World n) (x y : Mask n) :
    key stride v x < key stride v y ↔
    total v.price x < total v.price y ∨
      (total v.price x = total v.price y ∧ unsigned x < unsigned y) := by
  have lower (a b : Mask n) (h : total v.price a < total v.price b) :
      key stride v a < key stride v b := by
    have maskBound := Nat.lt_of_lt_of_le (unsigned_lt a) wide
    have prices : stride * (total v.price a + 1) ≤ stride * total v.price b :=
      Nat.mul_le_mul_left stride h
    simp only [Nat.mul_add, Nat.mul_one] at prices
    unfold key
    omega
  constructor
  · intro h
    rcases Nat.lt_trichotomy (total v.price x) (total v.price y) with less | eqn | more
    · exact Or.inl less
    · exact Or.inr ⟨eqn, by simpa [key, eqn] using h⟩
    · exact False.elim (Nat.lt_asymm h (lower y x more))
  · rintro (less | ⟨eqn, maskLess⟩)
    · exact lower x y less
    · simpa [key, eqn] using maskLess

def Interval.endAt (r : Interval) (high : Bool) := if high then r.hi else r.lo

def ends : {n : Nat} → Ranges n → Bool → Values n
  | 0, _, _ => ()
  | _ + 1, r, high => (ends r.1 high, fun b => (r.2 b).endAt high)

/-- A selected option uses the indicated endpoint, the opposite option the other endpoint. -/
def tiltCell (r : Bool → Interval) (selected highSelected bit : Bool) : Nat :=
  (r bit).endAt (if bit = selected then highSelected else !highSelected)

def tilt : {n : Nat} → Ranges n → Mask n → Bool → Values n
  | 0, _, _, _ => ()
  | _ + 1, r, m, high => (tilt r.1 m.1 high, tiltCell r.2 m.2 high)

theorem Interval.endAt_bounds (r : Interval) (high : Bool) :
    r.lo ≤ r.endAt high ∧ r.endAt high ≤ r.hi := by
  cases high <;> simp [endAt, r.ordered]

theorem ends_admitted {n : Nat} (r : Ranges n) (high : Bool) : Admits r (ends r high) := by
  induction n with
  | zero => trivial
  | succ n ih => exact ⟨ih r.1, fun b => (r.2 b).endAt_bounds _⟩

theorem tilt_admitted {n : Nat} (r : Ranges n) (m : Mask n) (high : Bool) :
    Admits r (tilt r m high) := by
  induction n with
  | zero => trivial
  | succ n ih => exact ⟨ih r.1 m.1, fun b => (r.2 b).endAt_bounds _⟩

theorem total_bounds {n : Nat} {r : Ranges n} {v : Values n} (h : Admits r v) (m : Mask n) :
    total (ends r false) m ≤ total v m ∧ total v m ≤ total (ends r true) m := by
  induction n with
  | zero => exact ⟨Nat.le_refl _, Nat.le_refl _⟩
  | succ n ih =>
    obtain ⟨lo, hi⟩ := ih h.1 m.1
    exact ⟨Nat.add_le_add lo (h.2 m.2).1, Nat.add_le_add hi (h.2 m.2).2⟩

private theorem tile_differences (r : Bool → Interval) (v : Bool → Nat)
    (h : ∀ b, (r b).lo ≤ v b ∧ v b ≤ (r b).hi) (m x : Bool) :
    v x + tiltCell r m false m ≤ tiltCell r m false x + v m ∧
    tiltCell r m true x + v m ≤ v x + tiltCell r m true m := by
  have hm := h m
  have hx := h x
  by_cases same : x = m
  · subst x
    simp [Nat.add_comm]
  · simp [tiltCell, same, Interval.endAt]
    omega

/-- Both inequalities compare a rival with the same distinguished mask.
Shared cells cancel, including an uncertain cell used by both masks. -/
theorem tilt_differences {n : Nat} {r : Ranges n} {v : Values n} (h : Admits r v)
    (m x : Mask n) :
    total v x + total (tilt r m false) m ≤ total (tilt r m false) x + total v m ∧
    total (tilt r m true) x + total v m ≤ total v x + total (tilt r m true) m := by
  induction n with
  | zero => exact ⟨Nat.le_refl _, Nat.le_refl _⟩
  | succ n ih =>
    obtain ⟨prefixLo, prefixHi⟩ := ih h.1 m.1 x.1
    obtain ⟨tileLo, tileHi⟩ := tile_differences r.2 v.2 h.2 m.2 x.2
    simp only [total, tilt]
    omega

def endpoint {n : Nat} (r : Box n) (high : Bool) : World n :=
  ⟨ends r.price high, ends r.cost high⟩

def favorable {n : Nat} (r : Box n) (m : Mask n) : World n :=
  ⟨tilt r.price m false, tilt r.cost m false⟩

def adverse {n : Nat} (r : Box n) (m : Mask n) : World n :=
  ⟨tilt r.price m true, ends r.cost false⟩

theorem endpoint_valid {n : Nat} (r : Box n) (high : Bool) : Valid r (endpoint r high) :=
  ⟨ends_admitted _ _, ends_admitted _ _⟩

theorem favorable_valid {n : Nat} (r : Box n) (m : Mask n) : Valid r (favorable r m) :=
  ⟨tilt_admitted _ _ _, tilt_admitted _ _ _⟩

theorem adverse_valid {n : Nat} (r : Box n) (m : Mask n) : Valid r (adverse r m) :=
  ⟨tilt_admitted _ _ _, ends_admitted _ _⟩

end LossRectangles
