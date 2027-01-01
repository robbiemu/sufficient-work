module

public import WalshSigns.PaleyParity
public import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Ring

/-!
# The joint action on the five Legendre curves

The geometric input is a single word in five generators. Each letter gives
one simultaneous turn on the five curves, with an arbitrary integral
multiplicity. We use integer matrix lifts and compute the winding numbers
and the central exponent by recursion on the word.

All five-tuples use the parameter order `c, d, c/d, (1-d)/(1-c), c(1-d)/(d(1-c))`.
In particular, the cusp at one occurs at index `1` (the second curve).

`Monodromy.determinant_sum` is unconditional. For a panel, the existence of
a word matching the five basic signs and the point counts remains an input
in `Panel.joint_action`.
-/

@[expose] public section
namespace WalshSigns.PaleyParity

namespace Monodromy

abbrev Mat := Matrix (Fin 2) (Fin 2) ℤ

/-- Agreement of the actions on 16-torsion, in a fixed basis. -/
def Same (A B : Mat) : Prop := ∀ i j, A i j ≡ B i j [ZMOD 16]

theorem Same.mul {A B C D : Mat} (h : Same A B) (k : Same C D) : Same (A*C) (B*D) := by
  intro i j
  simp only [Matrix.mul_apply, Fin.sum_univ_two]
  exact ((h i 0).mul (k 0 j)).add ((h i 1).mul (k 1 j))

theorem Same.trans {A B C : Mat} (h : Same A B) (k : Same B C) : Same A C :=
  fun i j => (h i j).trans (k i j)

private theorem product {a b c d : ℤ} (ha : a ≡ c [ZMOD 16]) (hb : b ≡ d [ZMOD 16])
    (hc : 2 ∣ c) (hd : 2 ∣ d) : a*b ≡ c*d [ZMOD 32] := by
  obtain ⟨x, hx⟩ := Int.modEq_iff_add_fac.mp ha.symm
  obtain ⟨y, hy⟩ := Int.modEq_iff_add_fac.mp hb.symm
  obtain ⟨u, rfl⟩ := hc
  obtain ⟨v, rfl⟩ := hd
  rw [hx, hy, Int.modEq_iff_dvd]
  exact ⟨-(u*y + v*x + 8*x*y), by ring⟩

/-- Even cofactors recover one more bit of the point count. -/
theorem Same.count {A B : Mat} (h : Same A B) (even : ∀ i j, 2 ∣ (1-B) i j) :
    (1-A).det ≡ (1-B).det [ZMOD 32] := by
  have sub (i j) : (1-A) i j ≡ (1-B) i j [ZMOD 16] := (h i j).sub_left _
  rw [Matrix.det_fin_two, Matrix.det_fin_two]
  exact (product (sub 0 0) (sub 1 1) (even 0 0) (even 1 1)).sub
    (product (sub 0 1) (sub 1 0) (even 0 1) (even 1 0))

inductive Turn where
  | I | M | N

/-- Rows are the five geometric generators, columns the five parameters. -/
def generators : Fin 5 → Fin 5 → Turn :=
  ![![.M, .I, .M, .I, .M], ![.I, .N, .I, .M, .M], ![.I, .I, .N, .N, .N],
    ![.M, .M, .I, .N, .I], ![.N, .N, .N, .I, .I]]

/-- Signed multiplicities include inverse turns. -/
def Turn.matrix (n : ℤ) : Turn → Mat
  | .I => 1
  | .M => !![1, 2*n; 0, 1]
  | .N => !![1, 0; -2*n, 1]

abbrev Word := List (Fin 5 × ℤ)

def geometric : Word → Fin 5 → Mat
  | [], _ => 1
  | (j,n)::w, i => (generators j i).matrix n * geometric w i

/-- Windings at zero and one, and the exponent of the central commutator. -/
structure Exponents where
  r : ℤ
  s : ℤ
  h : ℤ

def Turn.prepend (n : ℤ) (x : Exponents) : Turn → Exponents
  | .I => x
  | .M => ⟨n+x.r, x.s, x.h⟩
  | .N => ⟨x.r, n+x.s, x.h-n*x.r⟩

def exponents : Word → Fin 5 → Exponents
  | [], _ => ⟨0,0,0⟩
  | (j,n)::w, i => (generators j i).prepend n (exponents w i)

/-- Entries of `M^r N^s [M,N]^h` reduced modulo 16. The induction below
checks this formula directly for words of arbitrary length. -/
def Exponents.normal (x : Exponents) : Mat :=
  !![1-4*x.r*x.s-4*x.h, 2*x.r+8*x.h*(1+x.r);
    -2*x.s+8*x.h*(1+x.s), 1+4*x.h]

private theorem parity (n : ℤ) : ∃ k : ℤ, n = 2*k ∨ n = 2*k+1 := ⟨n/2, by omega⟩

private theorem normal_step (t : Turn) (n : ℤ) (x : Exponents) :
    Same (t.matrix n * x.normal) (t.prepend n x).normal := by
  intro i j
  rcases x with ⟨r,s,h⟩
  cases t <;> fin_cases i <;> fin_cases j <;>
    simp [Turn.matrix, Turn.prepend, Exponents.normal, Int.modEq_iff_dvd] <;>
    ring_nf <;> try omega
  · obtain ⟨k, rfl | rfl⟩ := parity r <;> ring_nf <;> omega
  · obtain ⟨k, rfl | rfl⟩ := parity n <;> ring_nf <;> omega

theorem normal_form (w : Word) (i : Fin 5) :
    Same (geometric w i) (exponents w i).normal := by
  induction w with
  | nil =>
    intro a b
    rw [geometric, exponents]
    fin_cases a <;> fin_cases b <;> decide
  | cons e w ih =>
    obtain ⟨j,n⟩ := e
    rw [geometric, exponents]
    exact (Same.mul (fun _ _ => Int.ModEq.rfl) ih).trans (normal_step _ _ _)

/-! ## The joint relation -/

/-- In terms of the five total multiplicities `a,b,k,l,e`, the free entries
are `r₃=a, r₄=b, s₅=k, r₂=l, s₁=e`. The last identity says that the signed
sum of central exponents is exactly `lb` before reduction. -/
structure Relations (z : Fin 5 → Exponents) : Prop where
  r₁ : (z 0).r = (z 2).r + (z 1).r
  r₅ : (z 4).r = (z 2).r + (z 3).r
  s₂ : (z 1).s = (z 3).r + (z 0).s
  s₃ : (z 2).s = (z 4).s + (z 0).s
  s₄ : (z 3).s = (z 4).s + (z 1).r
  h₅ : (z 4).h = (z 1).r*(z 3).r - (z 0).h + (z 1).h + (z 2).h + (z 3).h

theorem relations (w : Word) : Relations (exponents w) := by
  induction w with
  | nil => constructor <;> decide
  | cons e w ih =>
    obtain ⟨j,n⟩ := e
    fin_cases j <;> constructor <;>
      simp [exponents, generators, Turn.prepend, ih.r₁, ih.r₅, ih.s₂, ih.s₃, ih.s₄, ih.h₅] <;>
      ring

def weighted (f : Fin 5 → ℤ) : ℤ := f 0 - f 1 - f 2 - f 3 + f 4

def Exponents.L (x : Exponents) : ℤ := x.r*x.s + 2*x.h

/-- Equation (10) holds over the integers for these choices of lifts. -/
theorem sum_L (w : Word) : weighted (fun i => (exponents w i).L) = 0 := by
  have h := relations w
  simp only [weighted, Exponents.L, h.r₁, h.r₅, h.s₂, h.s₃, h.s₄, h.h₅]
  ring

/-- The signed sum of `r+h` is `a+lb`, giving the correction from the first
two pairs of windings. -/
theorem correction (w : Word) :
    weighted (fun i => (exponents w i).r + (exponents w i).h) ≡
      (exponents w 0).r + (exponents w 1).r *
        (1 + (exponents w 0).s + (exponents w 1).s) [ZMOD 2] := by
  have h := relations w
  simp only [weighted, h.r₁, h.r₅, h.s₂, h.h₅, Int.modEq_iff_dvd]
  ring_nf
  omega

/-! ## The arithmetic translate -/

/-- Arithmetic lifts for `q = 4g-1`. The entries `8g` retain the action on
the square root of two when `q` is three modulo eight. -/
def arithmetic (g : ℤ) (i : Fin 5) : Mat :=
  if i = 1 then !![1, 0; 8*g, 4*g-1] else !![1-4*g, 8*g; 0, -1]

private theorem even_entries (x : Exponents) (g : ℤ) (i : Fin 5) :
    ∀ a b, 2 ∣ (1 - x.normal * arithmetic g i) a b := by
  intro a b
  by_cases hi : i = 1 <;> fin_cases a <;> fin_cases b <;>
    simp [arithmetic, hi, Exponents.normal] <;> ring_nf <;> omega

/-- Separate the contribution of conjugation from the two cusp corrections. -/
theorem determinant (x : Exponents) (g : ℤ) (i : Fin 5) :
    (1 - x.normal * arithmetic g i).det ≡
      4*x.r*x.s - 8*x.h + 16*x.h*(x.r*x.s-x.r-x.s) +
        (if i = 1 then 16*g*(x.h+x.r) else 8*g + 16*g*(x.r*x.s+x.h+x.s)) [ZMOD 32] := by
  rcases x with ⟨r,s,h⟩
  have hh : 32 ∣ 16*h^2 - 16*h := by
    obtain ⟨k, rfl | rfl⟩ := parity h <;> ring_nf <;> omega
  by_cases hi : i = 1 <;>
    simp [arithmetic, hi, Exponents.normal, Matrix.det_fin_two, Int.modEq_iff_dvd] <;>
    ring_nf <;> omega

/-- Action of an integral winding on a square root. -/
def sign (n : ℤ) : ℤ := if n % 2 = 0 then 1 else -1

def Exponents.signedCount (x : Exponents) (g : ℤ) (i : Fin 5) : ℤ :=
  4*x.L + 16*g*(x.r+x.h) - (if i = 1 then 0 else 8*g)

/-- Multiplication by `β` absorbs the quadratic part of the cusp correction.
The constant `-8g` at zero will cancel under the four corresponding weights. -/
theorem signed_determinant (x : Exponents) (g : ℤ) (i : Fin 5) :
    Signs.beta (sign x.r) (sign x.s) * (1 - x.normal * arithmetic g i).det ≡
      x.signedCount g i [ZMOD 32] := by
  refine ((determinant x g i).mul_left _).trans ?_
  rcases x with ⟨r,s,h⟩
  obtain ⟨a, rfl | rfl⟩ := parity r <;>
    obtain ⟨b, rfl | rfl⟩ := parity s <;>
    by_cases hi : i = 1 <;>
    simp [Signs.beta, sign, hi, Exponents.signedCount, Exponents.L, Int.modEq_iff_dvd] <;>
    ring_nf <;> omega

/-- The supplied point count comes from a lift of the given Frobenius action.
The matrix is constrained only modulo 16. -/
def Counted (w : Word) (g : ℤ) (i : Fin 5) (δ : ℤ) : Prop :=
  ∃ A : Mat, Same A (geometric w i * arithmetic g i) ∧ δ ≡ (1-A).det [ZMOD 32]

theorem Counted.signed {w : Word} {g : ℤ} {i : Fin 5} {δ : ℤ} (h : Counted w g i δ) :
    Signs.beta (sign (exponents w i).r) (sign (exponents w i).s) * δ ≡
      (exponents w i).signedCount g i [ZMOD 32] := by
  obtain ⟨A,hA,hδ⟩ := h
  have hF := hA.trans ((normal_form w i).mul (fun _ _ => Int.ModEq.rfl))
  have hd := hδ.trans (hF.count (even_entries _ _ _))
  exact (hd.mul_left _).trans (signed_determinant _ _ _)

private theorem bit_sign (n : ℤ) : n ≡ Signs.bit (sign n) [ZMOD 2] := by
  simp [Signs.bit, sign, Int.ModEq]
  split_ifs <;> omega

/-- The corrected five-curve congruence for an arbitrary word and arbitrary
point counts matching its translated action. -/
theorem five_curve (w : Word) (g : ℤ) (a b δ : Fin 5 → ℤ)
    (chars : ∀ i, a i = sign (exponents w i).r ∧ b i = sign (exponents w i).s)
    (counts : ∀ i, Counted w g i (δ i)) :
    weighted (fun i => Signs.beta (a i) (b i) * δ i) ≡
      16*g*(Signs.bit (a 0) + Signs.bit (a 1)*(1 + Signs.bit (b 0) + Signs.bit (b 1)))
        [ZMOD 32] := by
  have signed (i) : Signs.beta (a i) (b i) * δ i ≡
      (exponents w i).signedCount g i [ZMOD 32] := by
    rw [(chars i).1, (chars i).2]
    exact (counts i).signed
  have total : weighted (fun i => (exponents w i).signedCount g i) =
      4*weighted (fun i => (exponents w i).L) +
      16*g*weighted (fun i => (exponents w i).r + (exponents w i).h) := by
    simp [weighted, Exponents.signedCount]
    ring
  refine Int.ModEq.trans (b := weighted (fun i => (exponents w i).signedCount g i)) ?_ ?_
  · exact ((((signed 0).sub (signed 1)).sub (signed 2)).sub (signed 3)).add (signed 4)
  rw [total, sum_L, mul_zero, zero_add, mul_assoc 16 g, mul_assoc 16 g,
    (chars 0).1, (chars 1).1, (chars 0).2, (chars 1).2]
  apply Int.ModEq.mul_left' (c := 16) (n := 2)
  apply Int.ModEq.mul_left
  exact (correction w).trans ((bit_sign _).add
    ((bit_sign _).mul (((bit_sign _).add_left 1).add (bit_sign _))))

/-- The matrix identity itself, with signs and determinants read directly
from an unrestricted word. -/
theorem determinant_sum (w : Word) (g : ℤ) :
    let a := fun i => sign (exponents w i).r
    let b := fun i => sign (exponents w i).s
    weighted (fun i => Signs.beta (a i) (b i) * (1 - geometric w i * arithmetic g i).det) ≡
      16*g*(Signs.bit (a 0) + Signs.bit (a 1)*(1 + Signs.bit (b 0) + Signs.bit (b 1)))
        [ZMOD 32] :=
  five_curve w g _ _ (fun i => (1 - geometric w i * arithmetic g i).det)
    (fun _ => ⟨rfl, rfl⟩) (fun _ => ⟨_, fun _ _ => Int.ModEq.rfl, Int.ModEq.rfl⟩)

end Monodromy

/-! ## Application to a normalized panel -/

namespace Panel

open Monodromy

variable {F : Type*} [Field F] (P : Panel F)

def parameters : Fin 5 → F :=
  ![P.c, P.d, P.c/P.d, (1-P.d)/(1-P.c), P.c*(1-P.d)/(P.d*(1-P.c))]

/-- Action on the five basic square roots. The difference `d-c` winds at
generators three, four and five, with respective multiplicities `k,l,e`. -/
def windings (w : Word) : Prop :=
  P.χ P.c = sign (exponents w 0).r ∧
  P.χ P.d = sign (exponents w 1).r ∧
  P.χ (1-P.c) = sign (exponents w 0).s ∧
  P.χ (1-P.d) = sign (exponents w 1).s ∧
  P.χ (P.d-P.c) = sign ((exponents w 4).s + (exponents w 1).r + (exponents w 0).s)

private theorem sign_add (a b : ℤ) : sign (a+b) = sign a * sign b := by
  unfold sign
  split_ifs <;> omega

private theorem sign_eq {a b : ℤ} (h : a ≡ b [ZMOD 2]) : sign a = sign b := by
  rw [sign, sign, h.eq]

private theorem ratio (a : F) {b : F} (hb : b ≠ 0) : P.χ (a/b) = P.χ a * P.χ b := by
  have e := congrArg P.χ (div_mul_cancel₀ a hb)
  rw [map_mul] at e
  rcases Int.isUnit_iff.mp ((IsUnit.mk0 b hb).map P.χ) with h | h <;>
    rw [h] at e ⊢ <;> omega

/-- The five signs determine the two characters in each of the five curves. -/
theorem parameter_signs (w : Word) (hw : P.windings w) (i : Fin 5) :
    P.χ (P.parameters i) = sign (exponents w i).r ∧
    P.χ (1-P.parameters i) = sign (exponents w i).s := by
  obtain ⟨hX,hY,hU,hV,hT⟩ := hw
  have z := relations w
  have hu := sub_ne_zero.mpr P.hc1.symm
  have hd := mul_ne_zero P.hd hu
  have h₃ : 1-P.c/P.d = (P.d-P.c)/P.d := by field_simp [P.hd]
  have h₄ : 1-(1-P.d)/(1-P.c) = (P.d-P.c)/(1-P.c) := by field_simp; ring
  have h₅ : 1-P.c*(1-P.d)/(P.d*(1-P.c)) = (P.d-P.c)/(P.d*(1-P.c)) := by
    field_simp [P.hd]
    ring
  fin_cases i <;>
    simp [parameters, h₃, h₄, h₅, P.ratio _ P.hd, P.ratio _ hu, P.ratio _ hd, map_mul,
      hX, hY, hU, hV, hT, ← sign_add, z.r₁, z.r₅, z.s₂, z.s₃, z.s₄] <;>
    constructor <;> apply sign_eq <;> unfold Int.ModEq <;> omega

variable [Fintype F] [DecidableEq F]

/-- The remaining geometric and arithmetic input. The same word realizes
the five square-root signs and the five Frobenius point counts. -/
def joint_action (g : ℤ) : Prop :=
  ∃ w : Word, P.windings w ∧ ∀ i, Counted w g i (points (P.parameters i))

theorem five_curve_of_word (g : ℤ) (action : P.joint_action g) : P.five_curve g := by
  obtain ⟨w, hw, counts⟩ := action
  exact Monodromy.five_curve w g (fun i => P.χ (P.parameters i))
    (fun i => P.χ (1-P.parameters i)) (fun i => points (P.parameters i))
    (P.parameter_signs w hw) counts

theorem four_row_parity_of_word (g : ℤ) (order : (Fintype.card F : ℤ) + 1 = 4*g)
    (action : P.joint_action g) :
    P.allPlus ≡ (∑ i, (P.signs.degree i + P.signs.triangles i)*P.triples i) +
      g*P.signs.source [ZMOD 2] :=
  P.four_row_parity g order (P.five_curve_of_word g action)

theorem weighted_of_even_g (k : ℤ) (action : P.joint_action (2*k)) : 32 ∣ P.weighted :=
  (P.five_curve_of_word (2*k) action).dvd_iff.mpr ⟨k*P.signs.epsilon, by ring⟩

/-- For `8 ∣ q+1`, even restored triple counts suffice for every pattern. -/
theorem cells_even_of_word (k : ℤ) (order : (Fintype.card F : ℤ) + 1 = 8*k)
    (action : P.joint_action (2*k)) (even : ∀ i, 2 ∣ P.triples i) (a b c d : Bool) :
    2 ∣ P.cell a b c d :=
  P.cells_even k order (P.weighted_of_even_g k action) even a b c d

/-- For a uniform panel the order is `16m`, so the arithmetic parameter
`g = (q+1)/4` is `4m`. -/
theorem balanced_of_word (m : ℤ) (action : P.joint_action (4*m))
    (flat : ∀ a b c d, P.cell a b c d = m) : 32 ∣ Fintype.card F + 1 := by
  apply P.balanced m _ flat
  apply P.weighted_of_even_g (2*m)
  rwa [show 2*(2*m) = 4*m by ring]

end Panel
end WalshSigns.PaleyParity
