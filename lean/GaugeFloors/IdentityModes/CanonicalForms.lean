module

public import GaugeFloors.IdentityModes.CanonicalBounds
import Mathlib.Data.Fintype.Pi
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.NormNum

/-! Normalize the forty ternary inverse pairs by the symmetries of the ray box. -/

@[expose] public section

namespace GaugeFloors.Stochastic

open EndpointCoupling

private def index (swap : Bool) (i : Fin 2) : Fin 2 :=
  if swap then i.rev else i

private def sign {R : Type*} [One R] [Neg R] (neg : Bool) : R :=
  if neg then -1 else 1

private def innerLeft {R : Type*} [One R] [Neg R] [Mul R]
    (swap : Bool) (neg : Fin 2 → Bool) (A : Plane R) : Plane R :=
  Matrix.of fun i j ↦ sign (neg j) * A i (index swap j)

private def innerRight {R : Type*} [One R] [Neg R] [Mul R]
    (swap : Bool) (neg : Fin 2 → Bool) (B : Plane R) : Plane R :=
  Matrix.of fun i j ↦ sign (neg i) * B (index swap i) j

private def outer {R : Type*} (swap : Bool) (A : Plane R) : Plane R :=
  Matrix.of fun i j ↦ A (index swap i) (index swap j)

private def swappedTranspose {R : Type*} (A : Plane R) : Plane R :=
  Matrix.of fun i j ↦ A j.rev i.rev

private def changePair {R : Type*} [One R] [Neg R] [Mul R]
    (swap : Bool) (neg : Fin 2 → Bool) (side exchange : Bool)
    (A B : Plane R) : Plane R × Plane R :=
  let A' := outer side (innerLeft swap neg A)
  let B' := outer side (innerRight swap neg B)
  if exchange then (swappedTranspose B', swappedTranspose A') else (A', B')

private theorem inner_mul (swap : Bool) (neg : Fin 2 → Bool) (X Y : Plane ℝ) :
    innerLeft swap neg X * innerRight swap neg Y = X*Y := by
  ext i j
  cases swap <;> cases h0 : neg 0 <;> cases h1 : neg 1 <;>
    simp [innerLeft, innerRight, index, sign, Matrix.mul_apply, Fin.sum_univ_two, h0, h1] <;> ring

private theorem outer_mul (swap : Bool) (X Y : Plane ℝ) :
    outer swap X * outer swap Y = outer swap (X*Y) := by
  ext i j
  cases swap
  · rfl
  · simp [outer, index, Matrix.mul_apply, Fin.sum_univ_two]
    ring

private theorem swappedTranspose_mul (X Y : Plane ℝ) :
    swappedTranspose Y * swappedTranspose X = swappedTranspose (X*Y) := by
  ext i j
  simp [swappedTranspose, Matrix.mul_apply, Fin.sum_univ_two]
  ring

private theorem outer_box {t r : ℝ} {M : Plane ℝ} (hM : RayBox t r M) (swap : Bool) :
    RayBox t r (outer swap M) := by
  intro i j
  cases swap
  · exact hM i j
  · fin_cases i <;> fin_cases j
    · exact hM 1 1
    · exact hM 1 0
    · exact hM 0 1
    · exact hM 0 0

private theorem swappedTranspose_box {t r : ℝ} {M : Plane ℝ} (hM : RayBox t r M) :
    RayBox t r (swappedTranspose M) := by
  intro i j
  fin_cases i <;> fin_cases j
  · exact hM 1 1
  · exact hM 0 1
  · exact hM 1 0
  · exact hM 0 0

private theorem sign_bounds (z : Bool) {x g : ℝ} {a : ℤ}
    (h : (a=0 → |x| ≤ 1-g) ∧ (a=1 → g ≤ x) ∧ (a = -1 → x ≤ -g)) :
    (sign z * a = 0 → |sign z*x| ≤ 1-g) ∧ (sign z*a = 1 → g ≤ sign z*x) ∧
      (sign z*a = -1 → sign z*x ≤ -g) := by
  cases z
  · simpa [sign] using h
  · simp only [sign, ite_true, neg_one_mul, abs_neg, neg_eq_zero]
    refine ⟨h.1, ?_, ?_⟩
    · intro he
      have he' : a = -1 := by omega
      linarith [h.2.2 he']
    · intro he
      have he' : a = 1 := by omega
      linarith [h.2.1 he']

private theorem innerLeft_modal {X : Plane ℝ} {A : Plane ℤ} {g : ℝ}
    (h : ModalBounds X A g) (swap : Bool) (neg : Fin 2 → Bool) :
    ModalBounds (innerLeft swap neg X) (innerLeft swap neg A) g :=
  fun i j ↦ sign_bounds (neg j) (h i (index swap j))

private theorem innerRight_modal {Y : Plane ℝ} {B : Plane ℤ} {h : ℝ}
    (hy : ModalBounds Y B h) (swap : Bool) (neg : Fin 2 → Bool) :
    ModalBounds (innerRight swap neg Y) (innerRight swap neg B) h :=
  fun i j ↦ sign_bounds (neg i) (hy (index swap i) j)

private theorem outer_modal {X : Plane ℝ} {A : Plane ℤ} {g : ℝ} (h : ModalBounds X A g) (s : Bool) :
    ModalBounds (outer s X) (outer s A) g :=
  fun i j ↦ h (index s i) (index s j)

private theorem swappedTranspose_modal {X : Plane ℝ} {A : Plane ℤ} {g : ℝ}
    (h : ModalBounds X A g) : ModalBounds (swappedTranspose X) (swappedTranspose A) g :=
  fun i j ↦ h j.rev i.rev

private abbrev Digits := Matrix (Fin 2) (Fin 2) (Fin 3)

private def decode (A : Digits) : Plane ℤ :=
  Matrix.of fun i j ↦ (A i j).val - 1

private theorem codes_decode (A : Plane ℤ) (hA : IntegerTernary A) : ∃ d : Digits, decode d = A := by
  let d : Digits := Matrix.of fun i j ↦ if A i j = -1 then 0 else if A i j = 0 then 1 else 2
  refine ⟨d, ?_⟩
  ext i j
  rcases hA i j with h | h | h <;> norm_num [decode, d, h]

private def Canonical (A B : Plane ℤ) : Prop :=
  (A = 1 ∧ B = 1) ∨ (A = positiveShear ∧ B = negativeShear)

private instance (A B : Plane ℤ) : Decidable (Canonical A B) := by
  unfold Canonical
  infer_instance

private theorem enumerate_inverse_pairs :
    ∀ A B : Digits, decode A * decode B = 1 →
      ∃ (swap : Bool) (neg : Fin 2 → Bool) (side exchange : Bool),
        Canonical (changePair swap neg side exchange (decode A) (decode B)).1
          (changePair swap neg side exchange (decode A) (decode B)).2 := by
  decide +kernel

/-- If the rounded modes are inverse, either canonical modal estimate applies
after a checked normalization that preserves the entrywise ray box. -/
theorem inverse_modal_contrast {t r g h : ℝ} (ht : t < 1/2) (hr : 0 ≤ r)
    (hr' : r < t/2) (hr'' : r < (1-2*t)/2) (hg : 1-t+2*r < g)
    (hh : 1-t+2*r < h) (hg' : g ≤ 1) (hh' : h ≤ 1)
    {X Y : Plane ℝ} {A B : Plane ℤ} (hA : IntegerTernary A)
    (hB : IntegerTernary B) (hAB : A*B = 1)
    (hX : ModalBounds X A g) (hY : ModalBounds Y B h) (hM : RayBox t r (X*Y)) :
    (2*g-1)*(2*h-1) ≤ 1-2*t+4*r := by
  obtain ⟨d, hd⟩ := codes_decode A hA
  obtain ⟨e, he⟩ := codes_decode B hB
  obtain ⟨swap, neg, side, exchange, hcan⟩ := enumerate_inverse_pairs d e (by rw [hd, he, hAB])
  rw [hd, he] at hcan
  let X' := outer side (innerLeft swap neg X)
  let Y' := outer side (innerRight swap neg Y)
  have hM' : RayBox t r (X'*Y') := by
    dsimp [X', Y']
    rw [outer_mul, inner_mul]
    exact outer_box hM side
  have hX' := outer_modal (innerLeft_modal hX swap neg) side
  have hY' := outer_modal (innerRight_modal hY swap neg) side
  have bound {P Q : Plane ℝ} {C D : Plane ℤ} {p q : ℝ}
      (hp : 1-t+2*r < p) (hq : 1-t+2*r < q) (hp' : p ≤ 1) (hq' : q ≤ 1)
      (hmP : ModalBounds P C p) (hmQ : ModalBounds Q D q) (hbox : RayBox t r (P*Q))
      (hcode : Canonical C D) : (2*p-1)*(2*q-1) ≤ 1-2*t+4*r := by
    rcases hcode with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩
    · exact (identity_modal_contrast ht.le (by linarith) (by linarith) hmP hmQ hbox).trans (by linarith)
    · exact shear_modal_contrast ht hr hr' hr'' hp hq hp' hq' hmP hmQ hbox
  cases exchange
  · exact bound hg hh hg' hh' hX' hY' hM' hcan
  · rw [mul_comm]
    have hbox : RayBox t r (swappedTranspose Y' * swappedTranspose X') := by
      rw [swappedTranspose_mul]
      exact swappedTranspose_box hM'
    exact bound hh hg hh' hg' (swappedTranspose_modal hY') (swappedTranspose_modal hX') hbox hcan

end GaugeFloors.Stochastic
