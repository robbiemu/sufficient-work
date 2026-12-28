module

public import CalibrationInformation.Necessary.Recovery
public import Mathlib.Data.Fintype.Perm
public import Mathlib.Data.Fintype.Pi
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/-! The 216 low places and 272 high places in each tile use different ticks.
The gap between adjacent high ticks is bigger than the entire low word. The
tile-order signal is in turn bigger than either word. -/

@[expose] public section

namespace CalibrationInformation.Necessary

open Finset

set_option exponentiation.threshold 1200

abbrev Word := Fin (2 ^ 216) × Fin (2 ^ 272)

def η : ℚ := 65504 / 2 ^ 15
def K : ℚ := 48 * 7 * η * 2 ^ 167
def span : ℚ := η * 2 ^ 175
def highStep : ℕ := 2047 * 2 ^ 206

/-- The gain, expressed first in units of the smallest (2⁻³¹³) change. -/
def H (w : Word) : ℚ := ((w.1.val + highStep * w.2.val : ℕ) : ℚ) / 2 ^ 313

theorem H_parts (w : Word) : H w = w.1.val / 2 ^ 313 + η * w.2.val / 2 ^ 97 := by
  unfold H η highStep
  push_cast
  ring

private theorem low_lt_step (w : Word) : w.1.val < highStep :=
  w.1.isLt.trans_le (by decide)

theorem H_injective : Function.Injective H := by
  intro x y heq
  have hq := (div_left_inj₀ (by norm_num : (2 : ℚ) ^ 313 ≠ 0)).mp heq
  have hn : x.1.val + highStep * x.2.val = y.1.val + highStep * y.2.val := by exact_mod_cast hq
  have hx := low_lt_step x
  have hy := low_lt_step y
  norm_num [highStep] at hn hx hy
  exact Prod.ext (Fin.ext (by omega)) (Fin.ext (by omega))

theorem H_nonneg (w : Word) : 0 ≤ H w := by unfold H; positivity

theorem H_lt (w : Word) : H w < span := by
  have hx := low_lt_step w
  have hy := w.2.isLt
  have h : w.1.val + highStep * w.2.val < highStep * 2 ^ 272 := by
    calc
      _ < highStep + highStep * w.2.val := by omega
      _ = highStep * (w.2.val + 1) := by ring
      _ ≤ _ := Nat.mul_le_mul_left _ hy
  have hq : ((w.1.val + highStep * w.2.val : ℕ) : ℚ) <
      ((highStep * 2 ^ 272 : ℕ) : ℚ) := by exact_mod_cast h
  calc
    _ < ((highStep * 2 ^ 272 : ℕ) : ℚ) / 2 ^ 313 := div_lt_div_of_pos_right hq (by positivity)
    _ = span := by norm_num [highStep, span, η]

theorem span_lt_K : span < K := by norm_num [span, K, η]
theorem total_span_lt : 128 * span < 98 * K := by norm_num [span, K, η]
theorem K_pos : 0 < K := by norm_num [K, η]

/-- Each task has its own words, and the task-two order is shared by all budgets. -/
abbrev Core (g : ℕ) := Equiv.Perm (Fin g) × (Fin g → Word) × (Fin g → Word)
abbrev Offset := Fin (2 ^ 1038)
abbrev Source (g : ℕ) := Core g × Offset × Offset

def gain {g : ℕ} (R : ℚ) (c : Core g) (i : Fin g) := 128 * K + R + H (c.2.1 i)
def price {g : ℕ} (R : ℚ) (c : Core g) (i : Fin g) :=
  (128 + (c.1 i).val) * K - R - H (c.2.2 i)

/-- The part of a baseline contributed by the spare row. -/
def offsetLoss (v : Offset) : ℚ := v.val / 2 ^ 532

def channelTable {g : ℕ} (R : ℚ) (f b : Core g → ℚ) (x : Source g) : Table (Fin g) :=
  Table.ofGainPrice (f x.1 + offsetLoss x.2.1) (b x.1 + offsetLoss x.2.2)
    (gain R x.1) (price R x.1)

private theorem price_pos {g : ℕ} {R : ℚ} (hr : |R| < 5 * K) (c : Core g) (i : Fin g) :
    0 < price R c i := by
  have hh := (H_lt (c.2.2 i)).trans span_lt_K
  have hn : 0 ≤ ((c.1 i).val : ℚ) * K := mul_nonneg (by positivity) K_pos.le
  unfold price
  linarith [(abs_lt.mp hr).2, K_pos]

private theorem gain_separates {g : ℕ} (hg : g ≤ 128) {R : ℚ} (hr : |R| < 5 * K)
    (c : Core g) (s t : Finset (Fin g)) (h : s.card < t.card) :
    ∑ i ∈ s, gain R c i < ∑ i ∈ t, gain R c i := by
  have hn : s.card ≤ 128 := (by simpa using s.card_le_univ : s.card ≤ g).trans hg
  have hnq : (s.card : ℚ) ≤ 128 := by exact_mod_cast hn
  have hj : (s.card : ℚ) + 1 ≤ t.card := by exact_mod_cast h
  have hfloor : 123 * K < 128 * K + R := by linarith [(abs_lt.mp hr).1]
  have hbase : 0 ≤ 128 * K + R := by linarith [K_pos]
  have hs := sum_le_card_nsmul s (fun i ↦ H (c.2.1 i)) span (fun i _ ↦ (H_lt _).le)
  have ht : 0 ≤ ∑ i ∈ t, H (c.2.1 i) := sum_nonneg (fun i _ ↦ H_nonneg _)
  simp only [nsmul_eq_mul] at hs
  have hspan := mul_le_mul_of_nonneg_right hnq (le_trans (H_nonneg (0,0)) (H_lt _).le)
  have hstep := mul_le_mul_of_nonneg_right hj hbase
  simp only [gain, sum_add_distrib, sum_const, nsmul_eq_mul]
  linarith [total_span_lt, K_pos]

theorem channel_tradeoff {g : ℕ} (hg : g ≤ 128) {R : ℚ} (hr : |R| < 5 * K)
    (f b : Core g → ℚ) (x : Source g) : Tradeoff (channelTable R f b x) := by
  constructor
  · intro s t h
    have hn : (t \ s).Nonempty := sdiff_nonempty.mpr (not_le_of_gt h)
    have hp : 0 < ∑ i ∈ t \ s, price R x.1 i := sum_pos (fun i _ ↦ price_pos hr _ i) hn
    simp only [channelTable, Table.second, Table.ofGainPrice_losses, ofLex_toLex]
    rw [← sum_sdiff h.le]
    linarith
  · intro s t h
    simp only [channelTable, Table.first, Table.ofGainPrice_losses, ofLex_toLex]
    linarith [gain_separates hg hr x.1 s t h]

private theorem index_word_identifies {r s : ℕ} {x y : Word} {R : ℚ}
    (heq : (128 + (r : ℚ)) * K - R - H x = (128 + (s : ℚ)) * K - R - H y) :
    r = s ∧ x = y := by
  have excludes {i j : ℕ} {u v : Word} (hij : i < j)
      (h : (128 + (i : ℚ)) * K - R - H u = (128 + (j : ℚ)) * K - R - H v) : False := by
    have hs : (i : ℚ) + 1 ≤ j := by exact_mod_cast hij
    have hm := mul_le_mul_of_nonneg_right hs K_pos.le
    linarith [(H_lt v).trans span_lt_K, H_nonneg u]
  have hrs : r = s := le_antisymm (le_of_not_gt fun h ↦ excludes h heq.symm)
    (le_of_not_gt fun h ↦ excludes h heq)
  subst s
  exact ⟨rfl, H_injective (by linarith)⟩

/-- Reading the labelled changes recovers both books and the permutation;
subtracting their baseline contributions then recovers both independent offsets. -/
theorem channel_injective {g : ℕ} (R : ℚ) (f b : Core g → ℚ) :
    Function.Injective (channelTable R f b) := by
  intro x y h
  have hp (i : Fin g) : price R x.1 i = price R y.1 i :=
    congrArg (fun d : Table (Fin g) ↦ (ofLex (d.change i)).1) h
  have ha (i : Fin g) : -(gain R x.1 i) = -(gain R y.1 i) :=
    congrArg (fun d : Table (Fin g) ↦ (ofLex (d.change i)).2) h
  have order : x.1.1 = y.1.1 := Equiv.ext fun i ↦ Fin.ext (index_word_identifies (hp i)).1
  have w₁ : x.1.2.1 = y.1.2.1 := by
    funext i
    apply H_injective
    simpa only [gain, neg_inj, add_right_inj] using ha i
  have w₂ : x.1.2.2 = y.1.2.2 := funext fun i ↦ (index_word_identifies (hp i)).2
  have hc : x.1 = y.1 := Prod.ext order (Prod.ext w₁ w₂)
  have hb : b x.1 + offsetLoss x.2.2 = b y.1 + offsetLoss y.2.2 :=
    congrArg (fun d : Table (Fin g) ↦ (ofLex d.base).1) h
  have hf : f x.1 + offsetLoss x.2.1 = f y.1 + offsetLoss y.2.1 :=
    congrArg (fun d : Table (Fin g) ↦ (ofLex d.base).2) h
  have inj : Function.Injective offsetLoss := by
    intro v w heq
    apply Fin.ext
    exact_mod_cast (div_left_inj₀ (by positivity : (2 : ℚ) ^ 532 ≠ 0)).mp heq
  rw [hc, add_right_inj] at hf hb
  exact Prod.ext hc (Prod.ext (inj hf) (inj hb))

end CalibrationInformation.Necessary
