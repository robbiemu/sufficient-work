module

public import Mathlib.Algebra.BigOperators.Fin
public import Mathlib.Algebra.BigOperators.Ring.Finset
public import Mathlib.Algebra.Field.Basic
public import Mathlib.Algebra.GroupWithZero.Hom
public import Mathlib.Data.Fin.VecNotation
public import Mathlib.Data.Fintype.BigOperators
public import Mathlib.Data.Int.ModEq
import Mathlib.Algebra.GroupWithZero.Units.Equiv
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Ring

/-!
# Four restored Paley rows in the normalization `(0, 1, c, d)`

`Signs.parity` gives the integer reduction. `Panel.four_row_parity` supplies
its inputs from the field, leaving the corrected five-curve congruence as
an explicit hypothesis on point counts. The four cubic coordinates are indexed
by the omitted vertex, reversing the order in the five-curve formula.
-/

@[expose] public section
namespace WalshSigns.PaleyParity

open Finset

/-- The characters of `c, d, 1-c, 1-d, d-c`, respectively. -/
structure Signs where
  X : ℤ
  Y : ℤ
  U : ℤ
  V : ℤ
  T : ℤ

namespace Signs

variable (s : Signs)

def valid : Prop :=
  (s.X = 1 ∨ s.X = -1) ∧ (s.Y = 1 ∨ s.Y = -1) ∧ (s.U = 1 ∨ s.U = -1) ∧
  (s.V = 1 ∨ s.V = -1) ∧ (s.T = 1 ∨ s.T = -1)

/-- An entry of `+1` is an edge from its row to its column. -/
def edge : Fin 4 → Fin 4 → ℤ :=
  ![![0, 1, s.X, s.Y], ![-1, 0, -s.U, -s.V],
    ![-s.X, s.U, 0, s.T], ![-s.Y, s.V, -s.T, 0]]

def degree (a : Fin 4) : ℤ := ∑ b, if s.edge a b = 1 then 1 else 0

/-- Each directed triangle through `a` has a unique order `a → b → c → a`. -/
def triangles (a : Fin 4) : ℤ :=
  ∑ b, ∑ c, if s.edge a b = 1 ∧ s.edge b c = 1 ∧ s.edge c a = 1 then 1 else 0

def source : ℤ := if ∃ a, s.degree a = 3 then 1 else 0

def beta (a b : ℤ) : ℤ := if a = 1 ∧ b = 1 then -1 else 1

/-- Signed curve coefficients `wᵢ βᵢ` for the triples and for the whole panel. -/
def weight : Fin 4 → ℤ :=
  ![-beta (s.U*s.V) (s.U*s.T), -beta (s.X*s.Y) (s.Y*s.T),
    -beta s.Y s.V, beta s.X s.U]

def weight₅ : ℤ := beta (s.X*s.Y*s.U*s.V) (s.Y*s.U*s.T)

def twist : Fin 4 → ℤ := ![-s.U, s.Y, 1, 1]

def twist₅ : ℤ := -s.Y*s.U

/-- The root corrections include the border on a cubic. For the quartic it
cancels the missing term at zero in the inversion of the variable. -/
def root : Fin 4 → ℤ :=
  ![1-s.U*s.V-s.U*s.T+s.V*s.T, 1-s.X*s.Y-s.Y*s.T+s.X*s.T,
    (1-s.Y)*(1-s.V), (1-s.X)*(1-s.U)]

def root₅ : ℤ := s.X*s.Y - s.U*s.V - s.X*s.U*s.T + s.Y*s.V*s.T

def gamma (i : Fin 4) : ℤ := s.weight i * s.twist i

def gamma₅ : ℤ := s.weight₅ * s.twist₅

/-- `H - ∑ γᵢ + 4 γ₅`, where the sum in the note includes the fifth term. -/
def shift : ℤ := (∑ i, (s.weight i - s.gamma i)) + s.weight₅ + 3*s.gamma₅

def bit (a : ℤ) : ℤ := if a = -1 then 1 else 0

/-- A representative for the ordering-dependent correction modulo two. -/
def epsilon : ℤ := bit s.X + bit s.Y * (1 + bit s.U + bit s.V)

/-- The 32 tournaments with the first edge fixed. Keeping the last two
congruences scaled avoids division by signs or by two in a residue ring. -/
theorem sign_table (hs : s.valid) :
    (∀ i, s.twist i * s.twist i = 1) ∧ s.twist₅ * s.twist₅ = 1 ∧
    (∑ i, s.gamma i * s.root i) + s.gamma₅ * s.root₅ = 0 ∧
    16*s.gamma₅ ≡ 16 [ZMOD 32] ∧
    (∀ i, 8*(s.gamma i - s.gamma₅) ≡ -16*(s.degree i + s.triangles i) [ZMOD 32]) ∧
    4*s.shift ≡ 16*(s.epsilon - s.source) [ZMOD 32] := by
  rcases s with ⟨X, Y, U, V, T⟩
  simp only [valid] at hs
  rcases hs with ⟨rfl | rfl, rfl | rfl, rfl | rfl, rfl | rfl, rfl | rfl⟩ <;> decide

def value (δ : Fin 4 → ℤ) (δ₅ : ℤ) : ℤ := (∑ i, s.weight i * δ i) + s.weight₅ * δ₅

private theorem untwist {t W D n d : ℤ} (w : ℤ) (ht : t*t = 1)
    (h : W = D + t*(d-n)) : w*d = w*t*W + w*n - w*t*D := by
  rw [h, mul_add, ← mul_assoc (w*t), mul_assoc w t t, ht]
  ring

variable {g K δ₅ : ℤ} {N δ : Fin 4 → ℤ}

/-- Eliminate the five Walsh coefficients. Here `4g = q+1`, `N` counts
the restored triples and `K` counts the all-positive cell. -/
theorem signed_counts (hs : s.valid)
    (h₃ : ∀ i, 8*N i - 4*g = s.root i + s.twist i * (δ i - 4*g))
    (h₄ : 16*K - 4*g - (∑ i, (8*N i - 4*g)) = s.root₅ + s.twist₅ * (δ₅ - 4*g)) :
    s.value δ δ₅ = 16*s.gamma₅*K + (∑ i, 8*(s.gamma i - s.gamma₅)*N i) + 4*s.shift*g := by
  obtain ⟨ht, ht₅, hr, _⟩ := s.sign_table hs
  have e (i) : s.weight i * δ i =
      s.gamma i * (8*N i - 4*g) + s.weight i * (4*g) - s.gamma i * s.root i :=
    untwist (s.weight i) (ht i) (h₃ i)
  rw [value, sum_congr rfl (fun i _ => e i), untwist s.weight₅ ht₅ h₄]
  rw [show s.weight₅ * s.twist₅ = s.gamma₅ from rfl]
  conv_rhs => rw [← sub_zero (_ + _), ← hr]
  simp only [shift, Fin.sum_univ_four]
  ring

private theorem sum_four {a b : Fin 4 → ℤ} (h : ∀ i, a i ≡ b i [ZMOD 32]) :
    (∑ i, a i) ≡ ∑ i, b i [ZMOD 32] := by
  rw [Fin.sum_univ_four, Fin.sum_univ_four]
  exact (((h 0).add (h 1)).add (h 2)).add (h 3)

/-- The corrected five-curve congruence implies four-row parity. -/
theorem parity (hs : s.valid)
    (h₃ : ∀ i, 8*N i - 4*g = s.root i + s.twist i * (δ i - 4*g))
    (h₄ : 16*K - 4*g - (∑ i, (8*N i - 4*g)) = s.root₅ + s.twist₅ * (δ₅ - 4*g))
    (five : s.value δ δ₅ ≡ 16*g*s.epsilon [ZMOD 32]) :
    K ≡ (∑ i, (s.degree i + s.triangles i)*N i) + g*s.source [ZMOD 2] := by
  obtain ⟨_, _, _, hK, hN, hshift⟩ := s.sign_table hs
  rw [s.signed_counts hs h₃ h₄] at five
  have terms : (∑ i, 8*(s.gamma i - s.gamma₅)*N i) ≡
      ∑ i, -16*(s.degree i + s.triangles i)*N i [ZMOD 32] :=
    sum_four fun i => (hN i).mul_right (N i)
  have h := (((hK.mul_right K).add terms).add (hshift.mul_right g)).symm.trans five
  apply Int.ModEq.mul_left_cancel' (c := 16) (by decide)
  apply Int.ModEq.add_right_cancel' ((∑ i, -16*(s.degree i + s.triangles i)*N i)
    + 16*(s.epsilon - s.source)*g)
  rw [← add_assoc]
  refine h.trans ?_
  rw [show 16*((∑ i, (s.degree i + s.triangles i)*N i) + g*s.source) +
      ((∑ i, -16*(s.degree i + s.triangles i)*N i) + 16*(s.epsilon - s.source)*g) =
      16*g*s.epsilon by simp only [Fin.sum_univ_four]; ring]

end Signs

/-! ## From Legendre point counts to the five Walsh coefficients -/

/-- A normalized panel. Its character is multiplicative, vanishes at zero,
and sends `-1` to `-1`. The sign dichotomy follows from the units of ℤ. -/
structure Panel (F : Type*) [Field F] where
  χ : F →*₀ ℤ
  neg_one : χ (-1) = -1
  c : F
  d : F
  hc : c ≠ 0
  hd : d ≠ 0
  hc1 : c ≠ 1
  hd1 : d ≠ 1
  hdc : d ≠ c

namespace Panel

variable {F : Type*} [Field F] (P : Panel F)

def signs : Signs :=
  ⟨P.χ P.c, P.χ P.d, P.χ (1-P.c), P.χ (1-P.d), P.χ (P.d-P.c)⟩

private theorem dichotomy {x : F} (hx : x ≠ 0) : P.χ x = 1 ∨ P.χ x = -1 :=
  Int.isUnit_iff.mp ((IsUnit.mk0 x hx).map P.χ)

private theorem square {x : F} (hx : x ≠ 0) : P.χ x * P.χ x = 1 := by
  rcases P.dichotomy hx with h | h <;> rw [h] <;> decide

private theorem neg (x : F) : P.χ (-x) = -P.χ x := by
  rw [← neg_one_mul x, map_mul, P.neg_one, neg_one_mul]

private theorem reverse (a b : F) : P.χ (a-b) = -P.χ (b-a) := by
  rw [← P.neg, neg_sub]

theorem signs_valid : P.signs.valid :=
  ⟨P.dichotomy P.hc, P.dichotomy P.hd, P.dichotomy (sub_ne_zero.mpr P.hc1.symm),
    P.dichotomy (sub_ne_zero.mpr P.hd1.symm), P.dichotomy (sub_ne_zero.mpr P.hdc)⟩

def labels : Fin 4 → F := ![0, 1, P.c, P.d]

theorem edge_eq (i j : Fin 4) :
    P.signs.edge i j = P.χ (P.labels j - P.labels i) := by
  fin_cases i <;> fin_cases j <;>
    simp [Signs.edge, signs, labels, P.neg, P.reverse P.c 1, P.reverse P.d 1, P.reverse P.c P.d]

private theorem quotient (a : F) {b : F} (hb : b ≠ 0) :
    P.χ (a/b) = P.χ a * P.χ b := by
  calc
    _ = P.χ (a/b) * (P.χ b * P.χ b) := by rw [P.square hb, mul_one]
    _ = _ := by rw [← mul_assoc, ← map_mul, div_mul_cancel₀ _ hb]

variable [Fintype F]

/-- The Legendre point count in character-sum form, including infinity. -/
def delta (u : F) : ℤ :=
  (Fintype.card F : ℤ) + 1 + ∑ z, P.χ z * P.χ (z-1) * P.χ (z-u)

def curves : Fin 4 → ℤ :=
  ![P.delta ((1-P.d)/(1-P.c)), P.delta (P.c/P.d), P.delta P.d, P.delta P.c]

def curve₅ : ℤ := P.delta (P.c*(1-P.d)/(P.d*(1-P.c)))

private theorem sum_char : ∑ x, P.χ x = 0 := by
  have h := Equiv.sum_comp (Equiv.neg F) P.χ
  simp only [Equiv.neg_apply, P.neg, sum_neg_distrib] at h
  omega

/-- Substitute `x = a + (b-a)z` in the cubic character sum. -/
private theorem cubic (a b c : F) (h : b ≠ a) :
    (∑ x, P.χ (x-a) * P.χ (x-b) * P.χ (x-c)) =
      P.χ (b-a) * (P.delta ((c-a)/(b-a)) - (Fintype.card F + 1 : ℤ)) := by
  have hd := sub_ne_zero.mpr h
  let e := (Equiv.mulLeft₀ (b-a) hd).trans (Equiv.addLeft a)
  rw [← Equiv.sum_comp e, delta, add_sub_cancel_left, mul_sum]
  refine sum_congr rfl fun z _ => ?_
  change P.χ (a+(b-a)*z-a) * P.χ (a+(b-a)*z-b) * P.χ (a+(b-a)*z-c) = _
  rw [add_sub_cancel_left, show a+(b-a)*z-b = (b-a)*(z-1) by ring,
    show a+(b-a)*z-c = (b-a)*(z-(c-a)/(b-a)) by rw [mul_sub, mul_div_cancel₀ _ hd]; ring]
  simp only [map_mul]
  conv_rhs => rw [← one_mul (_ * _), ← P.square hd]
  ring

/-- Inversion sends the quartic to a cubic, with a missing term of one at zero. -/
private theorem quartic :
    (∑ x, P.χ x * P.χ (x-1) * P.χ (x-P.c) * P.χ (x-P.d)) =
      P.signs.twist₅ * (P.curve₅ - (Fintype.card F + 1 : ℤ)) - 1 := by
  classical
  have e (z : F) : P.χ z⁻¹ * P.χ (z⁻¹-1) * P.χ (z⁻¹-P.c) * P.χ (z⁻¹-P.d) =
      P.χ (-P.c*P.d) * (P.χ (z-1) * P.χ (z-P.c⁻¹) * P.χ (z-P.d⁻¹)) -
        (if z = 0 then 1 else 0) := by
    simp only [← map_mul]
    rw [show -P.c*P.d*((z-1)*(z-P.c⁻¹)*(z-P.d⁻¹)) =
        (1-z)*(1-P.c*z)*(1-P.d*z) by field_simp [P.hc, P.hd]; ring]
    by_cases hz : z = 0
    · simp [hz]
    simp only [hz, ↓reduceIte, sub_zero]
    rw [show z⁻¹*(z⁻¹-1)*(z⁻¹-P.c)*(z⁻¹-P.d) =
        (z⁻¹*z⁻¹)*(z⁻¹*z⁻¹)*((1-z)*(1-P.c*z)*(1-P.d*z)) by field_simp,
      map_mul, map_mul, P.square (mul_ne_zero (inv_ne_zero hz) (inv_ne_zero hz)),
      one_mul]
  have h : P.c⁻¹ ≠ 1 := inv_ne_one.mpr P.hc1
  have par : (P.d⁻¹-1)/(P.c⁻¹-1) = P.c*(1-P.d)/(P.d*(1-P.c)) := by
    field_simp [P.hc, P.hd, sub_ne_zero.mpr h, sub_ne_zero.mpr P.hc1.symm]
  have twist : P.χ (-P.c*P.d) * P.χ (P.c⁻¹-1) = P.signs.twist₅ := by
    rw [← map_mul, show -P.c*P.d*(P.c⁻¹-1) = -P.d*(1-P.c) by field_simp [P.hc],
      map_mul, P.neg]
    rfl
  rw [← Equiv.sum_comp (Equiv.inv F)]
  simp only [Equiv.inv_apply, e, sum_sub_distrib, ← mul_sum, sum_ite_eq', mem_univ, ite_true]
  rw [P.cubic _ _ _ h, par, ← mul_assoc, twist]
  rfl

variable [DecidableEq F]

/-- A nonzero square has at most two roots and character one. Thus each
fiber has size at most `χ(a)+1`. Summing over the field forces equality. -/
private theorem roots (a : F) :
    (∑ y, if y^2 = a then (1 : ℤ) else 0) = P.χ a + 1 := by
  have bound (b : F) : (∑ y, if y^2 = b then (1 : ℤ) else 0) ≤ P.χ b + 1 := by
    by_cases hb : b = 0
    · simp [hb]
    by_cases hr : ∃ z, z^2 = b
    · obtain ⟨z, rfl⟩ := hr
      have hz : z ≠ 0 := by intro hz; simp [hz] at hb
      rw [show P.χ (z^2) = 1 by rw [pow_two, map_mul, P.square hz]]
      calc
        _ ≤ ∑ y, ((if y = z then 1 else 0) + (if y = -z then 1 else 0) : ℤ) := by
          refine sum_le_sum fun y _ => ?_
          simp only [sq_eq_sq_iff_eq_or_eq_neg]
          by_cases h : y = z <;> by_cases h' : y = -z <;> simp [h, h'] <;> split <;> decide
        _ = _ := by simp [sum_add_distrib]
    · have h (y) : y^2 ≠ b := fun e => hr ⟨y, e⟩
      rcases P.dichotomy hb with e | e <;> simp [h, e]
  have total : (∑ b : F, ∑ y, if y^2 = b then (1 : ℤ) else 0) = ∑ b, (P.χ b + 1) := by
    rw [sum_comm, sum_add_distrib, P.sum_char]
    simp
  exact (sum_eq_sum_iff_of_le (fun x _ => bound x)).mp total a (mem_univ _)

/-- Actual point count of the Legendre curve, with its point at infinity. -/
def points (u : F) : ℤ := 1 + ∑ x, ∑ y, if y^2 = x*(x-1)*(x-u) then 1 else 0

theorem delta_points (u : F) : P.delta u = points u := by
  simp only [points, P.roots, map_mul, sum_add_distrib, sum_const, card_univ, nsmul_eq_mul, delta]
  ring

def signed (u : F) : ℤ := Signs.beta (P.χ u) (P.χ (1-u)) * points u

/-- Signed count in the original order of the five parameters. -/
def weighted : ℤ :=
  P.signed P.c - P.signed P.d - P.signed (P.c/P.d) - P.signed ((1-P.d)/(1-P.c)) +
    P.signed (P.c*(1-P.d)/(P.d*(1-P.c)))

/-- The point-count hypothesis in the corrected form for `q+1 = 4g`. -/
def five_curve (g : ℤ) : Prop := P.weighted ≡ 16*g*P.signs.epsilon [ZMOD 32]

/-- Translate the characters of the five parameters to the tournament sign table. -/
private theorem table : P.signs.value P.curves P.curve₅ = P.weighted := by
  have hu := sub_ne_zero.mpr P.hc1.symm
  have hd := mul_ne_zero P.hd hu
  have h₃ : 1-P.c/P.d = (P.d-P.c)/P.d := by field_simp [P.hd]
  have h₄ : 1-(1-P.d)/(1-P.c) = (P.d-P.c)/(1-P.c) := by field_simp; ring
  have h₅ : 1-P.c*(1-P.d)/(P.d*(1-P.c)) = (P.d-P.c)/(P.d*(1-P.c)) := by
    field_simp [P.hd]
    ring
  simp [weighted, Signs.value, Signs.weight, Signs.weight₅, signs, curves, curve₅,
    Fin.sum_univ_four, signed, P.delta_points, h₃, h₄, h₅,
    P.quotient _ P.hd, P.quotient _ hu, P.quotient _ hd,
    map_mul, mul_comm, mul_left_comm]
  ring

omit [DecidableEq F] in
/-- The fractional linear substitution takes the value one at `b` when
we extend inversion by `0⁻¹ = 0`. The summand there vanishes instead. -/
private theorem pair_char {a b : F} (hab : a ≠ b) :
    (∑ x, P.χ (x-a) * P.χ (x-b)) = -1 := by
  classical
  let e := ((Equiv.subRight b).trans (Equiv.inv F)).trans
    ((Equiv.mulLeft₀ (b-a) (sub_ne_zero.mpr hab.symm)).trans (Equiv.addLeft 1))
  have eq (x : F) : P.χ (x-a) * P.χ (x-b) = P.χ (e x) - (if x = b then 1 else 0) := by
    change _ = P.χ (1 + (b-a)*(x-b)⁻¹) - _
    by_cases hx : x = b
    · simp [hx]
    have h := sub_ne_zero.mpr hx
    simp only [hx, ↓reduceIte, sub_zero]
    rw [show x-a = (1 + (b-a)*(x-b)⁻¹)*(x-b) by
      rw [add_mul, mul_assoc, inv_mul_cancel₀ h]; ring, map_mul, mul_assoc, P.square h, mul_one]
  simp only [eq, sum_sub_distrib, Equiv.sum_comp e, P.sum_char, sum_ite_eq', mem_univ, ite_true]
  decide

/-- The diagonal is negative and the column at infinity is positive. -/
def row (a : F) : Option F → ℤ
  | none => 1
  | some x => P.χ (x-a) - if a = x then 1 else 0

private theorem single (a : F) : ∑ x, P.row a x = 0 := by
  have h : (∑ x, P.χ (x-a)) = 0 := (Equiv.sum_comp (Equiv.subRight a) P.χ).trans P.sum_char
  simp only [Fintype.sum_option, row, sum_sub_distrib, h, sum_ite_eq, mem_univ, ite_true]
  decide

private theorem pair {a b : F} (hab : a ≠ b) : (∑ x, P.row a x * P.row b x) = 0 := by
  have e (x : F) : P.row a (some x) * P.row b (some x) =
      P.χ (x-a) * P.χ (x-b) - (if a = x then P.χ (a-b) else 0) -
        (if b = x then P.χ (b-a) else 0) := by
    by_cases ha : a = x
    · subst x; simp [row, hab.symm]
    by_cases hb : b = x
    · subst x; simp [row, hab]
    simp [row, ha, hb]
  simp only [Fintype.sum_option, e, sum_sub_distrib, P.pair_char hab, sum_ite_eq,
    mem_univ, ite_true]
  rw [P.reverse a b]
  change 1*1 + _ = _
  ring

private def W (a b c : F) : ℤ := ∑ x, P.row a x * P.row b x * P.row c x

private def W₅ : ℤ := ∑ x, P.row 0 x * P.row 1 x * P.row P.c x * P.row P.d x

/-- Expand at the three roots before changing variables. -/
private theorem root_three {a b c : F} (hab : b ≠ a) (hac : c ≠ a) (hbc : c ≠ b) :
    P.W a b c = 1 - P.χ (a-b) * P.χ (a-c) - P.χ (b-a) * P.χ (b-c) -
      P.χ (c-a) * P.χ (c-b) +
      P.χ (b-a) * (P.delta ((c-a)/(b-a)) - (Fintype.card F + 1 : ℤ)) := by
  have e (x : F) : P.row a (some x) * P.row b (some x) * P.row c (some x) =
      P.χ (x-a) * P.χ (x-b) * P.χ (x-c) -
      (if a = x then P.χ (a-b) * P.χ (a-c) else 0) -
      (if b = x then P.χ (b-a) * P.χ (b-c) else 0) -
      (if c = x then P.χ (c-a) * P.χ (c-b) else 0) := by
    by_cases ha : a = x
    · subst x; simp [row, hab, hac]
    by_cases hb : b = x
    · subst x; simp [row, hab.symm, hbc]
    by_cases hc : c = x
    · subst x; simp [row, hac.symm, hbc.symm]
    simp [row, ha, hb, hc]
  simp only [W, Fintype.sum_option, e, sum_sub_distrib, sum_ite_eq, mem_univ, ite_true]
  rw [P.cubic _ _ _ hab]
  change 1*1*1 + _ = _
  ring

private theorem root_four :
    P.W₅ = P.signs.root₅ + P.signs.twist₅ * (P.curve₅ - (Fintype.card F + 1 : ℤ)) := by
  have e (x : F) : P.row 0 (some x) * P.row 1 (some x) *
      P.row P.c (some x) * P.row P.d (some x) =
      P.χ x * P.χ (x-1) * P.χ (x-P.c) * P.χ (x-P.d) +
      (if 0 = x then P.χ P.c * P.χ P.d else 0) -
      (if 1 = x then P.χ (1-P.c) * P.χ (1-P.d) else 0) -
      (if P.c = x then P.χ P.c * P.χ (1-P.c) * P.χ (P.d-P.c) else 0) +
      (if P.d = x then P.χ P.d * P.χ (1-P.d) * P.χ (P.d-P.c) else 0) := by
    by_cases h0 : 0 = x
    · subst x; simp [row, P.hc, P.hd, P.neg_one, P.neg]
    by_cases h1 : 1 = x
    · subst x; simp [row, P.hc1, P.hd1]
    by_cases hc : P.c = x
    · subst x
      simp [row, P.hc.symm, P.hc1.symm, P.hdc, P.reverse P.c 1, P.reverse P.c P.d]
    by_cases hd : P.d = x
    · subst x
      simp [row, P.hd.symm, P.hd1.symm, P.hdc.symm, P.reverse P.d 1]
    simp [row, h0, h1, hc, hd]
  simp only [W₅, Fintype.sum_option, e, sum_sub_distrib, sum_add_distrib, sum_ite_eq,
    mem_univ, ite_true]
  rw [P.quartic]
  change 1*1*1*1 + _ = _
  simp only [signs, Signs.root₅]
  ring

/-! ## Restored intersections and pattern counts -/

/-- Indicator for a restored positive entry. -/
def positive (a : F) (x : Option F) : ℤ := if P.row a x = 1 then 1 else 0

def triple (a b c : F) : ℤ := ∑ x, P.positive a x * P.positive b x * P.positive c x

def triples : Fin 4 → ℤ :=
  ![P.triple 1 P.c P.d, P.triple 0 P.d P.c, P.triple 0 1 P.d, P.triple 0 1 P.c]

theorem triples_eq (i : Fin 4) :
    P.triples i = ∑ x, ∏ j, if j = i then 1 else P.positive (P.labels j) x := by
  fin_cases i <;> simp [triples, triple, Fin.prod_univ_four, labels, -Fintype.sum_option]
  exact sum_congr rfl fun x _ => by ring

def allPlus : ℤ := ∑ x, P.positive 0 x * P.positive 1 x * P.positive P.c x * P.positive P.d x

omit [Fintype F] in
private theorem twice (a : F) (x : Option F) : 2*P.positive a x = 1 + P.row a x := by
  cases x with
  | none => simp [positive, row]
  | some x =>
    by_cases h : a = x
    · subst x; simp [positive, row]
    rcases P.dichotomy (sub_ne_zero.mpr (Ne.symm h)) with h' | h' <;> simp [positive, row, h, h']

/-- Orthogonality removes the single and pair terms in both expansions. -/
private theorem walsh_three {a b c : F} (hab : b ≠ a) (hac : c ≠ a) (hbc : c ≠ b) :
    8*P.triple a b c - (Fintype.card F + 1 : ℤ) = P.W a b c := by
  have e (x) : 8*(P.positive a x * P.positive b x * P.positive c x) =
      1 + P.row a x + P.row b x + P.row c x +
      P.row a x * P.row b x + P.row a x * P.row c x + P.row b x * P.row c x +
      P.row a x * P.row b x * P.row c x := by
    calc
      _ = (2*P.positive a x)*(2*P.positive b x)*(2*P.positive c x) := by ring
      _ = _ := by rw [P.twice, P.twice, P.twice]; ring
  simp only [triple, W, mul_sum, e, sum_add_distrib, sum_const, card_univ, nsmul_eq_mul,
    Fintype.card_option, Nat.cast_add, Nat.cast_one, P.single, P.pair hab.symm,
    P.pair hac.symm, P.pair hbc.symm]
  ring

private def cubicWalsh : Fin 4 → ℤ :=
  ![P.W 1 P.c P.d, P.W 0 P.d P.c, P.W 0 1 P.d, P.W 0 1 P.c]

private theorem triple_walsh (i : Fin 4) :
    8*P.triples i - (Fintype.card F + 1 : ℤ) = P.cubicWalsh i := by
  fin_cases i
  · exact P.walsh_three P.hc1 P.hd1 P.hdc
  · exact P.walsh_three P.hd P.hc P.hdc.symm
  · exact P.walsh_three one_ne_zero P.hd P.hd1
  · exact P.walsh_three one_ne_zero P.hc P.hc1

/-- `true` selects the positive sign, `false` its complement. -/
def hit (b : Bool) (p : ℤ) : ℤ := if b then p else 1-p

def cell (a b c d : Bool) : ℤ :=
  ∑ x, hit a (P.positive 0 x) * hit b (P.positive 1 x) *
    hit c (P.positive P.c x) * hit d (P.positive P.d x)

private def sign (b : Bool) : ℤ := if b then 1 else -1

omit [Fintype F] in
private theorem twice_hit (b : Bool) (a : F) (x : Option F) :
    2 * hit b (P.positive a x) = 1 + sign b * P.row a x := by
  cases b
  · change 2*(1-P.positive a x) = 1 + -1 * P.row a x
    rw [mul_sub, P.twice]
    ring
  · simpa [sign, hit] using P.twice a x

private theorem walsh_cell (a b c d : Bool) :
    16*P.cell a b c d = (Fintype.card F + 1 : ℤ) +
      sign b*sign c*sign d*P.cubicWalsh 0 + sign a*sign c*sign d*P.cubicWalsh 1 +
      sign a*sign b*sign d*P.cubicWalsh 2 + sign a*sign b*sign c*P.cubicWalsh 3 +
      sign a*sign b*sign c*sign d*P.W₅ := by
  have e (x) :
      16*(hit a (P.positive 0 x) * hit b (P.positive 1 x) *
          hit c (P.positive P.c x) * hit d (P.positive P.d x)) =
      1 + sign a*P.row 0 x + sign b*P.row 1 x + sign c*P.row P.c x + sign d*P.row P.d x +
      sign a*sign b*(P.row 0 x * P.row 1 x) + sign a*sign c*(P.row 0 x * P.row P.c x) +
      sign a*sign d*(P.row 0 x * P.row P.d x) + sign b*sign c*(P.row 1 x * P.row P.c x) +
      sign b*sign d*(P.row 1 x * P.row P.d x) + sign c*sign d*(P.row P.c x * P.row P.d x) +
      sign b*sign c*sign d*(P.row 1 x * P.row P.c x * P.row P.d x) +
      sign a*sign c*sign d*(P.row 0 x * P.row P.d x * P.row P.c x) +
      sign a*sign b*sign d*(P.row 0 x * P.row 1 x * P.row P.d x) +
      sign a*sign b*sign c*(P.row 0 x * P.row 1 x * P.row P.c x) +
      sign a*sign b*sign c*sign d*(P.row 0 x * P.row 1 x * P.row P.c x * P.row P.d x) := by
    calc
      _ = (2*hit a (P.positive 0 x))*(2*hit b (P.positive 1 x))*
          (2*hit c (P.positive P.c x))*(2*hit d (P.positive P.d x)) := by ring
      _ = _ := by rw [P.twice_hit, P.twice_hit, P.twice_hit, P.twice_hit]; ring
  rw [cell, mul_sum]
  simp [cubicWalsh, -Fintype.sum_option]
  simp only [W₅, W, e, sum_add_distrib, ← mul_sum, sum_const, card_univ,
    nsmul_eq_mul, Fintype.card_option, Nat.cast_add, Nat.cast_one, P.single,
    P.pair zero_ne_one, P.pair P.hc.symm, P.pair P.hd.symm,
    P.pair P.hc1.symm, P.pair P.hd1.symm, P.pair P.hdc.symm]
  ring

private theorem walsh_four :
    16*P.allPlus - (Fintype.card F + 1 : ℤ) -
      (∑ i, (8*P.triples i - (Fintype.card F + 1 : ℤ))) = P.W₅ := by
  simp only [P.triple_walsh, Fin.sum_univ_four]
  have h := P.walsh_cell true true true true
  simp only [sign, cell, hit, ↓reduceIte, one_mul] at h
  unfold allPlus
  rw [h]
  ring

private theorem three_counts (i : Fin 4) :
    8*P.triples i - (Fintype.card F + 1 : ℤ) =
      P.signs.root i + P.signs.twist i * (P.curves i - (Fintype.card F + 1 : ℤ)) := by
  rw [P.triple_walsh]
  fin_cases i <;> simp [cubicWalsh, signs, Signs.root, Signs.twist, curves]
  · rw [P.root_three P.hc1 P.hd1 P.hdc,
      P.reverse P.c 1, P.reverse P.c P.d, P.reverse P.d 1,
      show (P.d-1)/(P.c-1) = (1-P.d)/(1-P.c) by rw [← neg_sub 1 P.d, ← neg_sub 1 P.c,
        neg_div_neg_eq]]
    ring
  · rw [P.root_three P.hd P.hc P.hdc.symm, P.reverse P.c P.d]
    simp only [zero_sub, sub_zero, P.neg]
    ring
  · rw [P.root_three one_ne_zero P.hd P.hd1, P.reverse P.d 1]
    simp only [zero_sub, sub_zero, P.neg, map_one, div_one]
    ring
  · rw [P.root_three one_ne_zero P.hc P.hc1, P.reverse P.c 1]
    simp only [zero_sub, sub_zero, P.neg, map_one, div_one]
    ring

/-- Four-row parity for a normalized Paley panel, conditional on the signed
five-curve congruence. This includes the source correction when `g` is odd. -/
theorem four_row_parity (g : ℤ) (order : (Fintype.card F : ℤ) + 1 = 4*g)
    (five : P.five_curve g) :
    P.allPlus ≡ (∑ i, (P.signs.degree i + P.signs.triangles i)*P.triples i) +
      g*P.signs.source [ZMOD 2] := by
  refine P.signs.parity (δ := P.curves) (δ₅ := P.curve₅) P.signs_valid ?_ ?_ ?_
  · rw [← order]
    exact P.three_counts
  · rw [← order, P.walsh_four, P.root_four]
  · rw [P.table]
    exact five

/-- At orders divisible by eight the original, uncorrected relation suffices. -/
theorem parity_of_eight (k : ℤ) (order : (Fintype.card F : ℤ) + 1 = 8*k)
    (five : 32 ∣ P.weighted) :
    P.allPlus ≡ ∑ i, (P.signs.degree i + P.signs.triangles i)*P.triples i [ZMOD 2] := by
  have h : P.five_curve (2*k) := by
    refine five.modEq_zero_int.trans ?_
    exact (show 32 ∣ 16*(2*k)*P.signs.epsilon from ⟨k*P.signs.epsilon, by ring⟩).zero_modEq_int
  have e : 2 ∣ 2*k*P.signs.source := ⟨k*P.signs.source, by ring⟩
  refine (P.four_row_parity (2*k) (by omega) h).trans ?_
  simpa using e.modEq_zero_int.add_left
    (∑ i, (P.signs.degree i + P.signs.triangles i)*P.triples i)

/-- If all four restored triple intersections are even, every pattern has even size. -/
theorem cells_even (k : ℤ) (order : (Fintype.card F : ℤ) + 1 = 8*k)
    (five : 32 ∣ P.weighted) (even : ∀ i, 2 ∣ P.triples i) (a b c d : Bool) :
    2 ∣ P.cell a b c d := by
  have hK : 2 ∣ P.allPlus := (P.parity_of_eight k order five).dvd_iff.mpr
    (dvd_sum fun i _ => dvd_mul_of_dvd_right (even i) _)
  have h := P.walsh_cell a b c d
  simp only [← P.walsh_four, ← P.triple_walsh, Fin.sum_univ_four] at h
  have h0 := even 0
  have h1 := even 1
  have h2 := even 2
  have h3 := even 3
  cases a <;> cases b <;> cases c <;> cases d <;>
    simp only [sign, ↓reduceIte, Bool.false_eq_true, mul_one, one_mul, neg_mul, mul_neg,
      neg_neg] at h <;> omega

private theorem sum_hit {A : Type*} [Fintype A] (f g : A → ℤ) :
    (∑ b, ∑ x, f x * hit b (g x)) = ∑ x, f x := by
  rw [sum_comm]
  refine sum_congr rfl fun x _ => ?_
  simp [hit, mul_sub]

private theorem total : (∑ a, ∑ b, ∑ c, ∑ d, P.cell a b c d) =
    (Fintype.card F : ℤ) + 1 := by
  unfold cell
  simp_rw [sum_hit]
  rw [sum_comm]
  simp [hit]

private theorem split (i : Fin 4) :
    P.triples i = P.allPlus + P.cell (i != 0) (i != 1) (i != 2) (i != 3) := by
  fin_cases i <;>
    simp [triples, triple, allPlus, cell, hit, -Fintype.sum_option, ← sum_add_distrib] <;>
    exact sum_congr rfl fun x _ => by ring

/-- Uniformity first forces `q+1 = 16m`, so the uncorrected five-curve
congruence applies. All the triples then have size `2m`. -/
theorem balanced (m : ℤ) (five : 32 ∣ P.weighted)
    (flat : ∀ a b c d, P.cell a b c d = m) : 32 ∣ Fintype.card F + 1 := by
  have n := P.total
  simp only [flat, Fintype.sum_bool] at n
  have hK : P.allPlus = m := flat true true true true
  have hN (i) : 2 ∣ P.triples i := ⟨m, by rw [P.split, hK, flat, two_mul]⟩
  have even := P.cells_even (2*m) (by omega) five hN true true true true
  rw [flat] at even
  omega

end Panel
end WalshSigns.PaleyParity
