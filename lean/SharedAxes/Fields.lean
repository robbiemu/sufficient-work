module

public import SharedAxes.Policy
public import GaugeFloors.IdentityModes
public import Mathlib.Basic.Sign.Basic
import GaugeFloors.MarginalDuality.FixedFactor
import Mathlib.Tactic.Ring

/-! The one-entry law and the fixed-width fields for a shared-weight policy with supplied axes. -/

@[expose] public section

namespace SharedAxes.Fields

open GaugeFloors.Stochastic SignType

section Scalar

variable {Ω I J : Type*} [Fintype Ω] {μ : Law Ω} {X : Matrix I J ℝ}

/-- Every nonzero output has the sign of its center. -/
theorem nonzero_eq_sign (U : Rounding μ X) (ω : Ω) (i : I) (j : J)
    (hn : U.code ω i j ≠ 0) : U.code ω i j = (sign (X i j) : ℤ) := by
  rcases U.adjacent ω i j with h | ⟨h, hp⟩ | ⟨h, hm⟩
  · exact (hn h).elim
  · simp [h, hp]
  · simp [h, hm]

private theorem nonzero_indicator {x : ℝ} {z : ℤ} (h : Adjacent x z) :
    (if z ≠ 0 then (1 : ℝ) else 0) = (sign x : ℝ) * (z : ℝ) := by
  rcases h with rfl | ⟨rfl, hp⟩ | ⟨rfl, hm⟩ <;> simp [*]

/-- With an in-range center, adjacency and the first moment determine both probabilities. -/
theorem scalar_probabilities (U : Rounding μ X) (hX : UnitEntries X) (i : I) (j : J) :
    μ.prob (fun ω ↦ U.code ω i j ≠ 0) = |X i j| ∧
    μ.prob (fun ω ↦ U.code ω i j = 0) = 1 - |X i j| := by
  have hn : μ.prob (fun ω ↦ U.code ω i j ≠ 0) = |X i j| := by
    unfold Law.prob
    simp_rw [nonzero_indicator (U.adjacent _ i j)]
    rw [μ.expect_smul, U.marginal, clip_eq_of_unit (hX i j), sign_mul_self]
  exact ⟨hn, by simpa [hn] using μ.prob_compl (fun ω ↦ U.code ω i j ≠ 0)⟩

/-- Zero is exact on every atom, including atoms with zero mass. -/
theorem code_at_zero (U : Rounding μ X) (i : I) (j : J) (hx : X i j = 0) (ω : Ω) :
    U.code ω i j = 0 := by
  simpa [Adjacent, hx] using U.adjacent ω i j

/-- At the three ternary centers the code equals its center on every positive-mass atom. -/
theorem exact_on_positive_mass (U : Rounding μ X) (i : I) (j : J)
    (hx : X i j = 0 ∨ |X i j| = 1) (ω : Ω) (hω : 0 < μ.mass ω) :
    (U.code ω i j : ℝ) = X i j := by
  rcases hx with hz | hunit
  · simp [code_at_zero U i j hz ω, hz]
  · have hc := U.abs_endpoint_one_of_positive_mass i j hω (by rw [clip_eq_of_unit hunit.le, hunit])
    have hn : U.code ω i j ≠ 0 := by intro hz; simp [hz] at hc
    rw [nonzero_eq_sign U ω i j hn, intCast_cast]
    simpa only [hunit, mul_one] using sign_mul_abs (X i j)

end Scalar

/-- The first array is the shared weight and the next two arrays are the inputs. -/
abbrev Arrays (m k a b : ℕ) (α : Type*) :=
  Matrix (Fin m) (Fin k) α × Matrix (Fin k) (Fin a) α × Matrix (Fin k) (Fin b) α

abbrev Packet (m k a b : ℕ) := Arrays m k a b (Bool × Bool)

/-- The two fields indicate +1 and -1, respectively. Zero clears both. -/
def encodeScalar (z : ℤ) : Bool × Bool := (decide (z = 1), decide (z = -1))

def decodeScalar (s : Bool × Bool) : ℤ :=
  (if s.1 then 1 else 0) - (if s.2 then 1 else 0)

theorem encode_zero : encodeScalar 0 = (false, false) := rfl

private theorem decode_rounding {Ω I J : Type*} [Fintype Ω] {μ : Law Ω} {X : Matrix I J ℝ}
    (U : Rounding μ X) (ω : Ω) :
    ((U.code ω).map encodeScalar).map decodeScalar = U.code ω := by
  ext i j
  rcases U.adjacent ω i j with h | ⟨h, _⟩ | ⟨h, _⟩ <;>
    simp [Matrix.map_apply, h, encodeScalar, decodeScalar]

variable {m k a b : ℕ} {A : Matrix (Fin m) (Fin k) ℝ} {B : Matrix (Fin k) (Fin a) ℝ}
    {D : Matrix (Fin k) (Fin b) ℝ}

def encode (π : Policy A B D) (ω : π.atoms) : Packet m k a b :=
  ((π.weight.code ω).map encodeScalar, (π.inputOne.code ω).map encodeScalar,
    (π.inputTwo.code ω).map encodeScalar)

def decode (p : Packet m k a b) : Arrays m k a b ℤ :=
  (p.1.map decodeScalar, p.2.1.map decodeScalar, p.2.2.map decodeScalar)

/-- Decoding preserves every field of the actual draw, including zeros and unused channels. -/
theorem decode_encode (π : Policy A B D) (ω : π.atoms) :
    decode (encode π ω) = (π.weight.code ω, π.inputOne.code ω, π.inputTwo.code ω) := by
  simp only [decode, encode, decode_rounding]

/-- Both products read the one decoded weight array. -/
def products (p : Packet m k a b) : Matrix (Fin m) (Fin a) ℤ × Matrix (Fin m) (Fin b) ℤ :=
  let (U, V, W) := decode p
  (U * V, U * W)

theorem products_encode (π : Policy A B D) (ω : π.atoms) :
    products (encode π ω) =
      (π.weight.code ω * π.inputOne.code ω, π.weight.code ω * π.inputTwo.code ω) := by
  rw [products, decode_encode]

/-- Fixed width with the real maps supplied as side information. -/
def packetBits (m k a b : ℕ) := 2 * k * (m + a + b)

/-- Cardinality of the full packet format, including unused bit patterns. -/
theorem packet_card (m k a b : ℕ) :
    Fintype.card (Packet m k a b) = 2 ^ packetBits m k a b := by
  change Fintype.card ((Fin m → Fin k → Bool × Bool) × (Fin k → Fin a → Bool × Bool) ×
    (Fin k → Fin b → Bool × Bool)) = _
  simp only [Fintype.card_prod, Fintype.card_fun, Fintype.card_bool, Fintype.card_fin, packetBits]
  rw [show (2 : ℕ) * 2 = 2 ^ 2 by decide]
  simp only [← pow_mul, ← pow_add]
  congr 1
  ring

/-- A Boolean selects one of the two supplied designs. -/
theorem mode_packet_card (m k a b : ℕ) :
    Fintype.card (Packet m k a b × Bool) = 2 ^ (packetBits m k a b + 1) := by
  rw [Fintype.card_prod, packet_card, Fintype.card_bool, pow_succ]

theorem opening_packet_cards :
    Fintype.card (Packet 2 2 1 1) = 2 ^ 16 ∧
    Fintype.card (Packet 2 2 1 1 × Bool) = 2 ^ 17 :=
  ⟨packet_card 2 2 1 1, mode_packet_card 2 2 1 1⟩

end SharedAxes.Fields
