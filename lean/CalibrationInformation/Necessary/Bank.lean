module

public import CalibrationInformation.Necessary.Layout

/-! Exact matrix multiplication on represented BF16 numbers. The row type
indexes the 64 positions within one tile. The two-dimensional row address keeps consecutive W4 switch groups intact under any reindexing
inside a group. -/

@[expose] public section

namespace CalibrationInformation.Necessary

open Finset

noncomputable def vectorPeak {I : Type*} [Fintype I] (x : I → ℚ) : ℚ := by
  classical
  exact if h : Nonempty I then @peak I _ h x else 0

@[simp] theorem vectorPeak_nonempty {I : Type*} [Fintype I] [Nonempty I] (x : I → ℚ) :
    vectorPeak x = peak x := by
  classical
  simp [vectorPeak, show Nonempty I from inferInstance]

@[ext] structure Encoded (I : Type*) where
  scale : HalfWord
  letters : I → ℤ

noncomputable def encode {I : Type*} [Fintype I] (d limit : ℕ) (x : I → ℚ) : Encoded I :=
  let s := scaleWord d (vectorPeak x)
  ⟨s, fun i ↦ code limit (halfValue s) (x i)⟩

def atCode {I : Type*} (fields : Encoded I) (i : I) : ℚ :=
  halfValue fields.scale * fields.letters i

structure Bank (g : ℕ) (R C I : Type) where
  weight : Fin g → R → I → ℚ
  input : Source g → Bool → C → I → ℚ

namespace Bank

variable {g : ℕ} {R C I : Type} (b : Bank g R C I)

def finiteOperands : Prop :=
  (∀ i r p, BF16 (b.weight i r p)) ∧ (∀ x t j p, BF16 (b.input x t j p))

variable [Fintype I]

def fixedActivations : Prop :=
  ∀ x y t j, encode 127 127 (b.input x t j) = encode 127 127 (b.input y t j)

def target (x : Source g) (t : Bool) (i : Fin g) (r : R) (j : C) : ℚ :=
  ∑ p, b.weight i r p * b.input x t j p

noncomputable def estimate (x : Source g) (on t : Bool) (i : Fin g) (r : R) (j : C) : ℚ :=
  ∑ p, atCode (encode (if on then 7 else 8) 7 (b.weight i r)) p *
    atCode (encode 127 127 (b.input x t j)) p

variable [Fintype R] [Fintype C]

noncomputable def tileCost (x : Source g) (on t : Bool) (i : Fin g) : ℚ :=
  ∑ r, ∑ j, (b.target x t i r j - b.estimate x on t i r j)^2

noncomputable def loss (x : Source g) (t : Bool) (s : Finset (Fin g)) : ℚ :=
  ∑ i, if i ∈ s then b.tileCost x true t i else b.tileCost x false t i

/-- The table is derived from all physical squared errors, including all 32
columns and every output row. Bool false denotes the first task. -/
noncomputable def table (x : Source g) : Table (Fin g) :=
  Table.ofGainPrice (∑ i, b.tileCost x false false i) (∑ i, b.tileCost x false true i)
    (fun i ↦ b.tileCost x false false i - b.tileCost x true false i)
    (fun i ↦ b.tileCost x true true i - b.tileCost x false true i)

theorem table_losses (x : Source g) (s : Finset (Fin g)) :
    (b.table x).losses s = toLex (b.loss x true s, b.loss x false s) := by
  rw [table, Table.ofGainPrice_losses]
  simp only [loss, tile_sum_eq_baseline_add]
  congr 2
  rw [sub_eq_add_neg, ← sum_neg_distrib]
  simp

theorem input_injective_of_table (h : Function.Injective b.table) : Function.Injective b.input := by
  intro x y heq
  apply h
  simp only [table, tileCost, target, estimate, heq]

variable {R' C' I' : Type}

def reindex (er : R' ≃ R) (ec : C' ≃ C) (ei : I' ≃ I) : Bank g R' C' I' where
  weight i r p := b.weight i (er r) (ei p)
  input x t j p := b.input x t (ec j) (ei p)

omit [Fintype R] [Fintype C] [Fintype I] in
theorem reindex_finite (er : R' ≃ R) (ec : C' ≃ C) (ei : I' ≃ I) (h : b.finiteOperands) :
    (b.reindex er ec ei).finiteOperands :=
  ⟨fun i r p ↦ h.1 i (er r) (ei p), fun x t j p ↦ h.2 x t (ec j) (ei p)⟩

variable [Fintype I'] [Nonempty I] [Nonempty I']

private theorem peak_reindex (ei : I' ≃ I) (x : I → ℚ) :
    peak (fun i ↦ x (ei i)) = peak x := by
  apply le_antisymm (sup'_le _ _ (fun j _ ↦ abs_le_peak x (ei j)))
  apply sup'_le
  intro j _
  change |x j| ≤ peak (fun i ↦ x (ei i))
  simpa only [Equiv.apply_symm_apply] using abs_le_peak (fun i ↦ x (ei i)) (ei.symm j)

private theorem decoded_reindex (ei : I' ≃ I) (d limit : ℕ) (x : I → ℚ) (i : I') :
    atCode (encode d limit (fun p ↦ x (ei p))) i = atCode (encode d limit x) (ei i) := by
  simp only [atCode, encode, vectorPeak_nonempty, peak_reindex]

omit [Fintype R] [Fintype C] in
theorem reindex_fixed (er : R' ≃ R) (ec : C' ≃ C) (ei : I' ≃ I) (h : b.fixedActivations) :
    (b.reindex er ec ei).fixedActivations := by
  intro x y t j
  have hf := h x y t (ec j)
  apply Encoded.ext
  · simpa only [reindex, encode, vectorPeak_nonempty, peak_reindex] using congrArg Encoded.scale hf
  · funext p
    simpa only [reindex, encode, vectorPeak_nonempty, peak_reindex] using
      congrArg (fun a : Encoded I ↦ a.letters (ei p)) hf

variable [Fintype R'] [Fintype C']

theorem reindex_tileCost (er : R' ≃ R) (ec : C' ≃ C) (ei : I' ≃ I)
    (x : Source g) (on t : Bool) (i : Fin g) :
    (b.reindex er ec ei).tileCost x on t i = b.tileCost x on t i := by
  have ht (r : R') (j : C') : (b.reindex er ec ei).target x t i r j =
      b.target x t i (er r) (ec j) :=
    ei.sum_comp (fun p ↦ b.weight i (er r) p * b.input x t (ec j) p)
  have he (r : R') (j : C') : (b.reindex er ec ei).estimate x on t i r j =
      b.estimate x on t i (er r) (ec j) := by
    simp only [reindex, estimate, decoded_reindex ei]
    exact ei.sum_comp (fun p ↦ atCode (encode (if on then 7 else 8) 7 (b.weight i (er r))) p *
      atCode (encode 127 127 (b.input x t (ec j))) p)
  unfold tileCost
  simp only [ht, he]
  refine (sum_congr rfl fun r _ ↦ ec.sum_comp (fun j ↦
    (b.target x t i (er r) j - b.estimate x on t i (er r) j)^2)).trans ?_
  exact er.sum_comp (fun r ↦ ∑ j, (b.target x t i r j - b.estimate x on t i r j)^2)

theorem reindex_table (er : R' ≃ R) (ec : C' ≃ C) (ei : I' ≃ I) :
    (b.reindex er ec ei).table = b.table := by
  funext x
  simp only [table, reindex_tileCost]

end Bank

end CalibrationInformation.Necessary
