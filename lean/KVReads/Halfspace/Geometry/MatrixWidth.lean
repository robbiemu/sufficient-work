module

public import KVReads.Halfspace.Geometry.Width

/-!
# Exact linear algebra with bounded operands

The determinant implementation sums over permutations. Bound *every*
partial product and partial sum, so the estimate tolerates cancellation,
zero determinants and repeated rows. These deliberately loose constants
are independent of key precision and cache size.
-/

@[expose] public section

namespace KVReads.Halfspace.Geometry

open Matrix Finset

/-- Width multipliers for a dot, determinant, and square solve with
dimensions at most `N`. Each multiplies a positive input width. -/
def dotFactor (N : ℕ) := 3 * (N+1)
def detFactor (N : ℕ) := N.factorial * (N+1)
def solveFactor (N : ℕ) := 2 * detFactor N

theorem dotFactor_pos (N : ℕ) : 0 < dotFactor N := by unfold dotFactor; omega

theorem solveFactor_pos (N : ℕ) : 0 < solveFactor N :=
  Nat.mul_pos (by decide) (Nat.mul_pos (Nat.factorial_pos _) (Nat.succ_pos _))

namespace Fits

variable {r n b N : ℕ}

theorem partialDot {x y : Fin n → ℚ} (hn : n ≤ N) (hb : 0 < b)
    (hx : ∀ i, Fits b (x i)) (hy : ∀ i, Fits b (y i)) (s : Finset (Fin n)) :
    Fits (dotFactor N * b) (∑ i ∈ s, x i * y i) := by
  apply (Fits.sum (s := s) (fun i _ => (hx i).mul (hy i))).mono
  have hsize : s.card ≤ N := (card_le_univ s).trans ((Fintype.card_fin n).le.trans hn)
  rw [dotFactor, Nat.mul_comm 3, Nat.mul_assoc]
  exact Nat.mul_le_mul (by omega) (by omega)

theorem dotProduct {x y : Fin n → ℚ} (hn : n ≤ N) (hb : 0 < b)
    (hx : ∀ i, Fits b (x i)) (hy : ∀ i, Fits b (y i)) :
    Fits (dotFactor N * b) (x ⬝ᵥ y) := partialDot hn hb hx hy univ

variable {A : Matrix (Fin r) (Fin r) ℚ}

theorem detTerm (ha : ∀ i j, Fits b (A i j))
    (σ : Equiv.Perm (Fin r)) (s : Finset (Fin r)) :
    Fits (r*b) (((Equiv.Perm.sign σ : ℤ) : ℚ) * ∏ i ∈ s, A (σ i) i) := by
  have hsign : Fits 0 ((Equiv.Perm.sign σ : ℤ) : ℚ) := by
    apply intCast
    rcases Int.units_eq_one_or (Equiv.Perm.sign σ) with h | h <;> rw [h] <;> decide
  have hc := (card_le_univ s).trans (Fintype.card_fin _).le
  apply (hsign.mul (Fits.prod (s := s) (fun i _ => ha (σ i) i))).mono
  rw [zero_add]
  exact Nat.mul_le_mul_right _ hc

theorem detSum (hr : r ≤ N) (hb : 0 < b) (ha : ∀ i j, Fits b (A i j))
    (s : Finset (Equiv.Perm (Fin r))) :
    Fits (detFactor N * b)
      (∑ σ ∈ s, ((Equiv.Perm.sign σ : ℤ) : ℚ) * ∏ i, A (σ i) i) := by
  have hc := card_le_univ s
  rw [Fintype.card_perm, Fintype.card_fin] at hc
  apply (Fits.sum (s := s) (fun σ _ => detTerm ha σ univ)).mono
  rw [detFactor, Nat.mul_assoc, Nat.succ_mul]
  exact Nat.mul_le_mul (hc.trans (Nat.factorial_le hr))
    (Nat.add_le_add (Nat.mul_le_mul_right _ hr) hb)

theorem det (hr : r ≤ N) (hb : 0 < b) (ha : ∀ i j, Fits b (A i j)) :
    Fits (detFactor N * b) A.det := by
  rw [Matrix.det_apply']
  exact detSum hr hb ha univ

theorem cramer {y : Fin r → ℚ} (hr : r ≤ N) (hb : 0 < b)
    (ha : ∀ i j, Fits b (A i j)) (hy : ∀ i, Fits b (y i)) (j : Fin r) :
    Fits (detFactor N * b) (A.cramer y j) := by
  rw [cramer_apply]
  apply det hr hb
  intro i k
  rw [updateCol_apply]
  split
  · exact hy i
  · exact ha i k

theorem square {y : Fin r → ℚ} (hr : r ≤ N) (hb : 0 < b)
    (ha : ∀ i j, Fits b (A i j)) (hy : ∀ i, Fits b (y i)) (j : Fin r) :
    Fits (solveFactor N * b) (solve A y j) := by
  rw [solve, Pi.smul_apply, smul_eq_mul, solveFactor, Nat.mul_assoc, two_mul]
  exact (det hr hb ha).inv.mul (cramer hr hb ha hy j)

variable {B : Matrix (Fin n) (Fin r) ℚ}

theorem gram (hn : n ≤ N) (hb : 0 < b) (ha : ∀ i j, Fits b (B i j)) (i j : Fin r) :
    Fits (dotFactor N * b) ((Bᵀ * B) i j) :=
  dotProduct (x := fun k => B k i) (y := fun k => B k j) hn hb
    (fun k => ha k i) (fun k => ha k j)

theorem mulVec {y : Fin r → ℚ} (hr : r ≤ N) (hb : 0 < b)
    (ha : ∀ i j, Fits b (B i j)) (hy : ∀ i, Fits b (y i)) (i : Fin n) :
    Fits (dotFactor N * b) ((B *ᵥ y) i) :=
  dotProduct hr hb (ha i) hy

theorem tall {y : Fin n → ℚ} (hn : n ≤ N) (hr : r ≤ N) (hb : 0 < b)
    (ha : ∀ i j, Fits b (B i j)) (hy : ∀ i, Fits b (y i)) (j : Fin r) :
    Fits (solveFactor N * (dotFactor N * b)) (solveTall B y j) :=
  square hr (Nat.mul_pos (dotFactor_pos _) hb) (gram hn hb ha)
    (mulVec (B := Bᵀ) hn hb (fun i k => ha k i) hy) j

end Fits

end KVReads.Halfspace.Geometry
