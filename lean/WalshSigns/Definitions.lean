module

public import Mathlib.Algebra.BigOperators.Fin
public import Mathlib.Analysis.Real.Sqrt
public import Mathlib.Data.Fintype.Pi
public import Mathlib.Data.ZMod.Basic
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! The paper's cube indices, sign mask, Walsh coefficients, and row normalization. -/

@[expose] public section

open scoped BigOperators

namespace WalshSigns

abbrev Bits (k : ℕ) := Fin k → ZMod 2

def bitsCons {k : ℕ} (b : ZMod 2) (t : Bits k) : Bits (k + 1) := Fin.cons b t

theorem bit_eq_zero_or_one (b : ZMod 2) : b = 0 ∨ b = 1 := by
  fin_cases b
  · exact Or.inl rfl
  · exact Or.inr rfl

theorem bitsZero_unique (b : Bits 0) : b = 0 :=
  funext fun j => Fin.elim0 j

@[simp] theorem bitsCons_zero {k : ℕ} (b : ZMod 2) (t : Bits k) : bitsCons b t 0 = b :=
  Fin.cons_zero _ _

@[simp] theorem bitsCons_succ {k : ℕ} (b : ZMod 2) (t : Bits k) (j : Fin k) :
    bitsCons b t j.succ = t j := Fin.cons_succ _ _ _

@[simp] theorem bitsTailCons {k : ℕ} (b : ZMod 2) (t : Bits k) :
    Fin.tail (bitsCons b t) = t := Fin.tail_cons _ _

theorem bitsCons_head_tail {k : ℕ} (t : Bits (k + 1)) : bitsCons (t 0) (Fin.tail t) = t :=
  Fin.cons_self_tail _

theorem bitsCons_add {k : ℕ} (a b : ZMod 2) (t s : Bits k) :
    bitsCons a t + bitsCons b s = bitsCons (a + b) (t + s) := by
  funext j
  refine Fin.cases ?_ (fun p => ?_) j <;> simp

def bitsEquiv (k : ℕ) : (ZMod 2 × Bits k) ≃ Bits (k + 1) where
  toFun p := bitsCons p.1 p.2
  invFun v := (v 0, Fin.tail v)
  left_inv p := by simp
  right_inv v := bitsCons_head_tail v

@[simp] theorem cardBits (k : ℕ) : Fintype.card (Bits k) = 2 ^ k := by
  simp [Bits, ZMod.card]

theorem sumBit {M : Type*} [AddCommMonoid M] (f : ZMod 2 → M) :
    ∑ b, f b = f 0 + f 1 := Fin.sum_univ_two f

theorem prodBit {M : Type*} [CommMonoid M] (f : ZMod 2 → M) :
    ∏ b, f b = f 0 * f 1 := Fin.prod_univ_two f

theorem bitsSumZero {M : Type*} [AddCommMonoid M] (f : Bits 0 → M) :
    ∑ t, f t = f 0 := by
  classical
  have h : (Finset.univ : Finset (Bits 0)) = {0} := by
    ext t
    simp only [Finset.mem_univ, Finset.mem_singleton, true_iff]
    exact bitsZero_unique t
  rw [h, Finset.sum_singleton]

theorem bitsProdZero {M : Type*} [CommMonoid M] (f : Bits 0 → M) :
    ∏ t, f t = f 0 := by
  classical
  have h : (Finset.univ : Finset (Bits 0)) = {0} := by
    ext t
    simp only [Finset.mem_univ, Finset.mem_singleton, true_iff]
    exact bitsZero_unique t
  rw [h, Finset.prod_singleton]

theorem bitsSumSucc {M : Type*} [AddCommMonoid M] {k : ℕ} (f : Bits (k + 1) → M) :
    ∑ t, f t = (∑ t : Bits k, f (bitsCons 0 t)) + ∑ t : Bits k, f (bitsCons 1 t) := by
  rw [← (bitsEquiv k).sum_comp f, Fintype.sum_prod_type, sumBit]
  rfl

theorem bitsProdSucc {M : Type*} [CommMonoid M] {k : ℕ} (f : Bits (k + 1) → M) :
    ∏ t, f t = (∏ t : Bits k, f (bitsCons 0 t)) * ∏ t : Bits k, f (bitsCons 1 t) := by
  rw [← (bitsEquiv k).prod_comp f, Fintype.prod_prod_type, prodBit]
  rfl

noncomputable section

def avg {α : Type*} [Fintype α] (f : α → ℝ) : ℝ :=
  (∑ a, f a) / (Fintype.card α : ℝ)

theorem avgBitsZero (f : Bits 0 → ℝ) : avg f = f 0 := by
  rw [avg, bitsSumZero]
  simp

theorem avgBitsSucc {k : ℕ} (f : Bits (k + 1) → ℝ) :
    avg f = (avg (fun t => f (bitsCons 0 t)) + avg (fun t => f (bitsCons 1 t))) / 2 := by
  simp only [avg, bitsSumSucc, cardBits, pow_succ, Nat.cast_mul, Nat.cast_pow, Nat.cast_ofNat]
  ring

def bitSign (b : ZMod 2) : ℝ := if b = 0 then 1 else -1

@[simp] theorem bitSign_zero : bitSign 0 = 1 := by simp [bitSign]

@[simp] theorem bitSign_one : bitSign 1 = -1 := by simp [bitSign]

theorem bit_add_self (a : ZMod 2) : a + a = 0 := by
  rcases bit_eq_zero_or_one a with rfl | rfl
  · simp
  · rfl

theorem bitSign_add (a b : ZMod 2) : bitSign (a + b) = bitSign a * bitSign b := by
  rcases bit_eq_zero_or_one a with rfl | rfl <;>
    rcases bit_eq_zero_or_one b with rfl | rfl <;>
    simp [bit_add_self]

@[simp] theorem bitSign_sq (a : ZMod 2) : bitSign a ^ 2 = 1 := by
  rw [pow_two, ← bitSign_add, bit_add_self, bitSign_zero]

def dot {k : ℕ} (t j : Bits k) : ZMod 2 := ∑ p, t p * j p

theorem dot_add_left {k : ℕ} (a b j : Bits k) : dot (a + b) j = dot a j + dot b j := by
  simp only [dot, Pi.add_apply, add_mul, Finset.sum_add_distrib]

theorem dot_cons {k : ℕ} (a b : ZMod 2) (t j : Bits k) :
    dot (bitsCons a t) (bitsCons b j) = a * b + dot t j := by
  simp [dot, Fin.sum_univ_succ]

def character {k : ℕ} (t j : Bits k) : ℝ := bitSign (dot t j)

theorem character_add_left {k : ℕ} (a b j : Bits k) :
    character (a + b) j = character a j * character b j := by
  rw [character, dot_add_left, bitSign_add]
  rfl

theorem character_cons {k : ℕ} (a b : ZMod 2) (t j : Bits k) :
    character (bitsCons a t) (bitsCons b j) = bitSign (a * b) * character t j := by
  rw [character, dot_cons, bitSign_add]
  rfl

def signedWalsh {k : ℕ} (s : Bits k → ZMod 2) (x : Bits k → ℝ) (t : Bits k) : ℝ :=
  ∑ j, character t j * bitSign (s j) * x j

def energy {k : ℕ} (x : Bits k → ℝ) : ℝ := ∑ j, x j ^ 2

/-- Division by zero in `ℝ` sends the zero row to zero. -/
def normalizedRow {k : ℕ} (x : Bits k → ℝ) (j : Bits k) : ℝ := x j / Real.sqrt (energy x)

end

end WalshSigns
