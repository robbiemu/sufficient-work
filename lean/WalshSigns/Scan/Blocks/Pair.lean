module

public import WalshSigns.Scan.Blocks.Merge
public import WalshSigns.Scan.Rough.Batch
import Mathlib.Algebra.BigOperators.Field

/-! Two block requests give a whole vector of subset sums. Another two choose
the single orientation shared by every row, keeping the first on ties. -/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Blocks

open CappedEnergy (Cap Slots IsSign combine merge weighted)

variable {X : Type} {n i : ℕ}
  (query : Query X n) (b : Layout n (i + 1))

def capPair (I : Finset (Slots i)) : Request n × Request n :=
  ((b.join 1).mask I .cap, (b.join (-1)).mask I .cap)

/-- On a request from the walk, evaluate the mask directly from the
live and bin arrays. There is no search through a list of slots. -/
theorem mask_request {q : ℕ} (t y : Slots i → ℝ) (g : Slots i → Fin q)
    (k : Fin q) (j : Slots n) :
    ((b.join t).mask (Rough.request g y k) .cap).sign j =
      let h := b.dest j
      if Grid.live (y h.2) ∧ k = g h.2 then Layout.multiplier t h * b.sign j else 0 := by
  simp [Layout.mask, Layout.join, Rough.request]

def coefficients : Rough.Query X (Slots i) := fun I =>
  let pair := capPair b I
  let plus := query pair.1
  let minus := query pair.2
  fun x => (plus x - minus x) / 2

theorem coefficients_eq (p : Cap) (a : X → Slots n → ℝ) :
    coefficients (direct p a) b = Rough.direct (fun x => p.column (b.rows a x)) := by
  have hp (k : Slots i) : IsSign ((1 : Slots i → ℝ) k) := Or.inl rfl
  have hm (k : Slots i) : IsSign ((-1 : Slots i → ℝ) k) := Or.inr rfl
  funext I x
  simp only [coefficients, capPair, Layout.direct_mask, b.join_rows a hp, b.join_rows a hm,
    Op.eval, combine, merge, Pi.one_apply, Pi.neg_apply, one_mul, neg_one_mul,
    ← sub_eq_add_neg, Rough.direct, Cap.column, Cap.coeff, ← Finset.sum_div,
    Finset.sum_sub_distrib]

def squarePair (t : Slots i → ℝ) : Request n × Request n :=
  ((b.join t).full .square, (b.join (-t)).full .square)

variable [Fintype X] (w : X → ℝ)

def reversal (t : Slots i → ℝ) : Slots i → ℝ :=
  let pair := squarePair b t
  let pos := query pair.1
  let neg := query pair.2
  if (∑ x, w x * pos x) ≤ ∑ x, w x * neg x then t else -t

theorem reversal_eq (p : Cap) (a : X → Slots n → ℝ)
    {t : Slots i → ℝ} (ht : ∀ k, IsSign (t k)) :
    reversal (direct p a) b w t = CappedEnergy.orient w (b.rows a) t := by
  have hm (k : Slots i) : IsSign ((-t) k) := (ht k).neg
  simp only [reversal, squarePair, Layout.direct_square, b.join_rows a ht, b.join_rows a hm,
    CappedEnergy.orient, weighted]
  rfl

theorem reversal_sign (t : Slots i → ℝ) (ht : ∀ k, IsSign (t k)) :
    ∀ k, IsSign (reversal query b w t k) := by
  intro k
  simp only [reversal]
  split
  · exact ht k
  · exact (ht k).neg

end WalshSigns.Scan.Blocks
