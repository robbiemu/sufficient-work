module

public import WalshSigns.Scan.Packing.Basic
public import WalshSigns.Scan.Packing.Division
public import Mathlib.Data.Finset.Lattice.Fold
public import Mathlib.Data.Nat.Prime.Basic
import Mathlib.Data.Fintype.Fin

/-! The first prime powers strictly beyond twice the answer bound. Arrays
are evaluated once. The work and peak counters record their construction. -/

@[expose] public section

namespace WalshSigns.Scan.Packing

variable {n : ℕ} {α : Type}

/-- Keep construction of a vector separate from indexed access. -/
@[noinline] def read (v : Vector α n) (i : Fin n) : α := v[i.val]

@[simp] theorem read_ofFn (f : Fin n → α) : read (Vector.ofFn f) = f := by
  funext i
  simp [read]

/-- The output array stores the returned fields. The counters sum work and
take the largest register bound, without rerunning any entry computation. -/
def batch (f : Fin n → Run α) : Run (Fin n → α) :=
  let a := Vector.ofFn f
  ⟨fun i => (read a i).out, 4 + ∑ i, ((read a i).work + 6),
    Finset.univ.sup fun i => (read a i).peak⟩

@[simp] theorem batch_out (f : Fin n → Run α) (i : Fin n) : (batch f).out i = (f i).out := by
  simp [batch]

theorem batch_within {f : Fin n → Run α} {W M : ℕ} (h : ∀ i, (f i).Within W M) :
    (batch f).Within (4 + n * (W+6)) M := by
  constructor
  · simp only [batch, read_ofFn]
    apply Nat.add_le_add_left
    exact (Finset.sum_le_sum (s := Finset.univ) fun i _ =>
      Nat.add_le_add_right (h i).work 6).trans_eq (by simp)
  · simp only [batch, read_ofFn]
    exact Finset.sup_le_iff.mpr fun i _ => (h i).peak

/-- The loop begins at the first positive power, retaining the answer as
soon as it strictly exceeds the threshold. -/
def grow (p limit : ℕ) : ℕ → ℕ
  | 0 => p
  | n+1 =>
    let y := grow p limit n
    if y ≤ limit then y * p else y

theorem grow_spec {p t : ℕ} (hp : 2 ≤ p) (n : ℕ) :
    (∃ e, grow p t n = p^(e+1) ∧ (e = 0 ∨ p^e ≤ t)) ∧
    (t < grow p t n ∨ 2^(n+1) ≤ grow p t n) ∧
    grow p t n ≤ max 1 t * p := by
  induction n with
  | zero =>
    exact ⟨⟨0, by simp [grow], Or.inl rfl⟩, Or.inr (by simpa [grow] using hp),
      Nat.le_mul_of_pos_left _ (show 1 ≤ max 1 t from le_max_left _ _)⟩
  | succ n ih =>
    obtain ⟨⟨e, he, hle⟩, hl, hu⟩ := ih
    rw [grow]
    split
    next h =>
      refine ⟨⟨e+1, by rw [he, pow_succ _ (e+1)], Or.inr (he ▸ h)⟩, ?_,
        Nat.mul_le_mul_right _ (h.trans (le_max_right _ _))⟩
      rw [pow_succ _ (n+1)]
      exact Or.inr (Nat.mul_le_mul (hl.resolve_left (not_lt_of_ge h)) hp)
    next h => exact ⟨⟨e, he, hle⟩, Or.inl (lt_of_not_ge h), hu⟩

variable {a P f Λ : ℕ} {p q : Fin a → ℕ}

structure Primes (p : Fin a → ℕ) (P : ℕ) : Prop where
  prime : ∀ i, (p i).Prime
  distinct : Function.Injective p
  small : ∀ i, p i ≤ 2^P

structure Moduli (q : Fin a → ℕ) (Λ b : ℕ) : Prop where
  large : ∀ i, 2*Λ < q i
  small : ∀ i, q i ≤ 2^b
  coprime : ∀ i j, i ≠ j → Nat.Coprime (q i) (q j)

/-- Each iteration tests, conditionally multiplies, and advances the loop.
All previous powers are at most the final one. -/
def moduli (f Λ : ℕ) (p : Fin a → ℕ) : Run (Fin a → ℕ) :=
  batch fun i =>
    let x := grow (p i) (2*Λ) f
    ⟨x, 4*f+4, x⟩

theorem moduli_spec (hp : Primes p P) (hΛ : 2*Λ ≤ 2^f) :
    Moduli (moduli f Λ p).out Λ (f+P) ∧
    (moduli f Λ p).Within (4 + a*(4*f+10)) (2^(f+P)) := by
  have hs (i : Fin a) := grow_spec (t := 2*Λ) (hp.prime i).two_le f
  have small (i : Fin a) : grow (p i) (2*Λ) f ≤ 2^(f+P) := by
    rw [pow_add]
    exact (hs i).2.2.trans (Nat.mul_le_mul (max_le (Nat.two_pow_pos f) hΛ) (hp.small i))
  refine ⟨⟨?_, ?_, ?_⟩, batch_within (W := 4*f+4) (fun i => ⟨le_rfl, small i⟩)⟩
  · intro i
    simp only [moduli, batch_out]
    rcases (hs i).2.1 with e | e
    · exact e
    · rw [pow_succ] at e
      have := Nat.two_pow_pos f
      omega
  · intro i
    simpa only [moduli, batch_out] using small i
  · intro i j h
    obtain ⟨e, he, _⟩ := (hs i).1
    obtain ⟨g, hg, _⟩ := (hs j).1
    simp only [moduli, batch_out, he, hg]
    exact Nat.coprime_pow_primes _ _ (hp.prime i) (hp.prime j) (hp.distinct.ne h)

end WalshSigns.Scan.Packing
