module

public import CalibrationInformation.Normal.Bank.Weights

/-! Restore the 896 native addresses and all 64 row positions in each tile.
Each common or local coordinate goes to its original numbered position;
the final eight coordinates occur in the source but have zero weight. -/

@[expose] public section

namespace CalibrationInformation.Normal

open Finset

abbrev Position := Fin 64
abbrev Sites := Common ⊕ ((Tile × Field) ⊕ Fin 8)

def address : Sites ≃ Addr :=
  (Equiv.sumCongr (Equiv.refl Common)
    ((Equiv.sumCongr finProdFinEquiv (Equiv.refl (Fin 8))).trans finSumFinEquiv)).trans
    finSumFinEquiv

@[simp] theorem address_common (p : Common) : address (.inl p) = commonAddr p := rfl

@[simp] theorem address_field (i : Tile) (f : Field) :
    address (.inr (.inl (i,f))) = fieldAddr i f := by
  apply Fin.ext
  change 584+(f.val+4*i.val) = 584+4*i.val+f.val
  omega

theorem address_pad (p : Fin 8) : (address (.inr (.inr p))).val = 888+p.val := by
  change 584+(304+p.val) = 888+p.val
  omega

/-- Extend a common vector and four local fields by zero away from their tile. -/
def extend (i : Tile) (u : Common → ℤ) (v : Field → ℤ) (p : Addr) : ℤ :=
  match address.symm p with
  | .inl j => u j
  | .inr (.inl (k,f)) => if k = i then v f else 0
  | .inr (.inr _) => 0

@[simp] theorem extend_common (i : Tile) (u : Common → ℤ) (v : Field → ℤ) (p : Common) :
    extend i u v (commonAddr p) = u p := by
  rw [← address_common]
  simp only [extend, Equiv.symm_apply_apply]

@[simp] theorem extend_field (i : Tile) (u : Common → ℤ) (v : Field → ℤ) (k : Tile) (f : Field) :
    extend i u v (fieldAddr k f) = if k = i then v f else 0 := by
  rw [← address_field]
  simp only [extend, Equiv.symm_apply_apply]

@[simp] theorem extend_pad (i : Tile) (u : Common → ℤ) (v : Field → ℤ) (p : Fin 8) :
    extend i u v (address (.inr (.inr p))) = 0 := by simp [extend]

theorem dot_extend (i : Tile) (u : Common → ℤ) (v : Field → ℤ) (x : Addr → ℤ) :
    (∑ p, extend i u v p * x p) =
      (∑ j, u j * x (commonAddr j)) + ∑ f, v f * x (fieldAddr i f) := by
  rw [← address.sum_comp (fun p ↦ extend i u v p * x p)]
  simp [Fintype.sum_sum_type, Fintype.sum_prod_type, ite_mul, sum_ite_irrel]

def prototype (i : Tile) (r : Row) : Addr → ℤ := extend i (wCommon r) (wPrivate r)

def wLetters (seven : Bool) (i : Tile) (r : Row) : Addr → ℤ :=
  extend i (wCodeCommon seven r) (wCodePrivate seven r)

theorem prototype_format (i : Tile) (r : Row) (p : Addr) : WeightOK (prototype i r p) := by
  obtain ⟨s,rfl⟩ := address.surjective p
  rcases s with j | (⟨k,f⟩ | p)
  · simpa [prototype] using wCommon_format r j
  · by_cases h : k = i
    · simpa [prototype,h] using wPrivate_format r f
    · simp only [prototype, address_field, extend_field, h, ↓reduceIte]
      decide +kernel
  · simpa [prototype] using (show WeightOK 0 by decide +kernel)

private theorem prototype_bound (i : Tile) (r : Row) (p : Addr) : |prototype i r p| ≤ wPeak r := by
  obtain ⟨s,rfl⟩ := address.surjective p
  rcases s with j | (⟨k,f⟩ | p)
  · simpa [prototype] using wCommon_bounded r j
  · by_cases h : k = i
    · simpa [prototype,h] using wPrivate_bounded r f
    · simpa [prototype,h] using (wPeak_pos r).le
  · simpa [prototype] using (wPeak_pos r).le

theorem prototype_peak (i : Tile) (r : Row) :
    Necessary.peak (fun p ↦ scalar (prototype i r p)) = scalar (wPeak r) := by
  apply Necessary.peak_eq _ _ _ (commonAddr 0)
  · rw [abs_scalar, prototype, extend_common, Int.natCast_natAbs, wCommon_peak]
  · intro p
    rw [abs_scalar, scalar_le, Int.natCast_natAbs]
    exact prototype_bound i r p

theorem codeUnits_zero (cap : ℕ) {s : ℤ} (hs : 0 < s) : codeUnits cap s 0 = 0 := by
  rw [← rational_code _ hs, scalar_zero, Necessary.code_zero]

theorem prototype_codes (seven : Bool) (i : Tile) (r : Row) (p : Addr) :
    codeUnits 7 (wScale seven r) (prototype i r p) = wLetters seven i r p := by
  obtain ⟨s,rfl⟩ := address.surjective p
  rcases s with j | (⟨k,f⟩ | p)
  · simp [prototype,wLetters,wCodeCommon]
  · by_cases h : k = i <;> simp [prototype,wLetters,wCodePrivate,h,codeUnits_zero _ (wScale_pos _ _)]
  · simp [prototype,wLetters,codeUnits_zero _ (wScale_pos _ _)]

theorem prototype_encoded (seven : Bool) (i : Tile) (r : Row) :
    Necessary.encode (divisor seven) 7 (fun p ↦ scalar (prototype i r p)) =
      ⟨wWord seven r, wLetters seven i r⟩ := by
  apply Necessary.Encoded.ext
  · simp [Necessary.encode, prototype_peak, wWord]
  · funext p
    simp only [Necessary.encode, Necessary.vectorPeak_nonempty, prototype_peak]
    change Necessary.code 7 (Necessary.halfValue (wWord seven r)) _ = _
    rw [wHalfValue, rational_code _ (wScale_pos _ _), prototype_codes]

/-- The eleven fine/coarse patterns occur once each, followed by the 48
and four repeated high rows, then the spare row. -/
def rowKind (p : Position) : Row :=
  ⟨if p.val < 11 then p.val else if p.val < 59 then 11 else if p.val < 63 then 12 else 13,
   by split_ifs <;> omega⟩

theorem rowKind_card : ∀ r, (univ.filter (fun p : Position ↦ rowKind p = r)).card = copies r :=
  by decide +kernel

theorem sum_rowKinds (f : Row → ℚ) : ∑ k, f (rowKind k) = ∑ r, (copies r : ℚ)*f r := by
  rw [← sum_fiberwise univ rowKind]
  apply sum_congr rfl
  intro r _
  calc
    _ = ∑ _p ∈ univ.filter (fun p : Position ↦ rowKind p = r), f r := by
      apply sum_congr rfl
      intro p hp
      rw [(mem_filter.mp hp).2]
    _ = _ := by simp [rowKind_card]

theorem active_rows : (∑ r, rowCopies 0 r) = 64 ∧ ∀ i, i ≠ 0 → (∑ r, rowCopies i r) = 63 :=
  by decide +kernel

def inactive (i : Tile) (r : Row) : Prop := r.val = 13 ∧ i ≠ 0

instance (i : Tile) (r : Row) : Decidable (inactive i r) := by unfold inactive; infer_instance

def weight (i : Tile) (a : Position) (p : Addr) : ℚ :=
  if inactive i (rowKind a) then 0 else scalar (prototype i (rowKind a) p)

theorem weight_bf16 (i : Tile) (a : Position) (p : Addr) : Necessary.BF16 (weight i a p) ∧
    (weight i a p = 0 ∨ 1/2^12 ≤ |weight i a p| ∧ |weight i a p| < 2) := by
  unfold weight
  split_ifs
  · exact ⟨Necessary.bf16_zero, Or.inl rfl⟩
  · obtain ⟨h, hz | hb⟩ := weight_format (prototype_format i (rowKind a) p)
    · exact ⟨h, Or.inl (by rw [hz,scalar_zero])⟩
    · exact ⟨h, Or.inr hb⟩

/-- Global output coordinate for the native matrix of shape 4864 × 896. -/
def globalRow : Tile × Position ≃ Fin 4864 := finProdFinEquiv

def weightMatrix (a : Fin 4864) (p : Addr) : ℚ :=
  weight (globalRow.symm a).1 (globalRow.symm a).2 p

end CalibrationInformation.Normal
