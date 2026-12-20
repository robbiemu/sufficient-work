module

public import WalshSigns.Scan.Setup.Cap
public import WalshSigns.Scan.Setup.Double
public import WalshSigns.Scan.Blocks
public import WalshSigns.Scan.Padding.Index
import Mathlib.Data.Fintype.Prod
import Mathlib.Tactic.Linarith

/-! # Common parameters of every direction call

The dimensions and the collision estimate certify all levels of the
padded tree, including the tree with just one leaf. The same sieve, layout
and hash tables can be retained throughout the outer walk.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Setup

open Parameters Padding Outer
open CappedEnergy (Slots energy total)

def inputBits (m d : ℕ) := 256 * L m d

/-- This also covers the primes emitted by the one-pass prefix sieve. -/
def precision (m d : ℕ) := 2 * (inputBits m d + 4)

variable {m d : ℕ} (hm : 0 < m) (hd : 0 < d)

theorem height_bits (d : ℕ) : height d ≤ bits d :=
  Nat.clog_mono_right _ (by omega)

theorem bits_mono (m d : ℕ) : inputBits m d ≤ precision m d := by
  unfold precision
  omega

include hm hd

theorem height_le : height d ≤ 2 * L m d := (height_bits d).trans (bits_le hm hd)

theorem fits : 2*m + 2*d ≤ 2 ^ inputBits m d := by
  refine le_trans ?_ ((dimensions hm hd).trans
    (Nat.pow_le_pow_right (by decide) (by unfold inputBits; omega)))
  have hm' := Nat.le_mul_of_pos_right m hd
  have hd' := Nat.le_mul_of_pos_left d hm
  rw [mul_assoc]
  omega

theorem padded_le : 2 ^ height d ≤ 2 ^ precision m d :=
  (width_le hd).trans ((Nat.le_add_left _ (2*m)).trans
    ((fits hm hd).trans (Nat.pow_le_pow_right (by decide) (bits_mono m d))))

theorem denominator_le : (params m d).R d ≤ 2 ^ precision m d := by
  refine le_trans ?_ (Nat.pow_le_pow_right (by decide) (bits_mono m d))
  rw [Outer.Params.R, mul_assoc, mul_comm 2]
  exact R_le hm hd

theorem rows {i : ℕ} (hi : i < height d) :
    2 * (Fintype.card (Row m d) : ℝ) + Fintype.card (Slots i) ≤ Real.exp (L m d) := by
  have hw : ((2^i : ℕ) : ℝ) ≤ 2 * (d : ℝ) := by
    exact_mod_cast (Nat.pow_le_pow_right (by decide : 0 < 2) hi.le).trans (width_le hd)
  simp only [Row, Label, Fintype.card_prod, Fintype.card_fin, Fintype.card_bool,
    Blocks.slots_card, Nat.cast_mul, Nat.cast_ofNat]
  linarith only [rough_rows_le_exp_L hm hd, hw]

/-- The remaining premise is local to one evaluator. It concerns only
the queries actually made during the walk. -/
theorem direction (a : Row m d → Slots (height d) → ℝ) (w : Row m d → ℝ)
    (query : Blocks.Query (Row m d) (height d))
    (he : ∀ u ∈ (Blocks.run (L m d) (maps hm hd) query w).calls,
      query u = Blocks.direct (cap hm hd) a u)
    (ha : ∀ r, energy (a r) ≤ 1) :
    let out := Blocks.run (L m d) (maps hm hd) query w
    CappedEnergy.Guarantees w (params m d).D a out.signs ∧
      (∀ r, out.z r = total (a r) out.signs) ∧ (∀ r, out.v r = energy (a r)) := by
  refine Blocks.run_spec _ _ (cap hm hd) a w query he (L_pos hm hd) (eta_eq hm hd)
    (q_prime hm hd).one_lt (q_lt_exp hm hd) (fun _ hi => rows hm hd hi) ?_
    (covers hm hd) (depth hm hd (height_le hm hd)) (slack hm hd (height_le hm hd)) ha
  exact fun _ hi => sparse hm hd (hi.le.trans (height_bits d))

end WalshSigns.Scan.Setup
