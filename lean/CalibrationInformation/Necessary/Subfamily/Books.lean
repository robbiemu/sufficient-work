module

public import CalibrationInformation.Necessary

/-! The physical slice of Theorem 3 with every first-task word zero. The
permutation reindexes a fixed sum in the first baseline, so a public quote
depending only on mask size prices every mask on the zero-offset slice. -/

@[expose] public section

namespace CalibrationInformation.Necessary.Subfamily

open Finset

set_option exponentiation.threshold 1200

variable {g k : ℕ}

/-- Cost ranks, labelled second-task words, and the second baseline offset. -/
abbrev Book (g : ℕ) := Equiv.Perm (Fin g) × (Fin g → Word) × Offset
abbrev Point (g : ℕ) := Book g × Offset

def core (x : Book g) : Core g := (x.1, fun _ ↦ 0, x.2.1)

def member (x : Book g) (v : Offset) : Source g := (core x, v, x.2.2)

def unpack (x : Source g) : Point g := ((x.1.1, x.1.2.2, x.2.2), x.2.1)

@[simp] theorem unpack_member (x : Book g) (v : Offset) : unpack (member x v) = (x,v) := rfl

noncomputable def table (hk : 6*g+88 ≤ k) (x : Book g) (v : Offset) : Table (Fin g) :=
  (paperBank hk).table (member x v)

noncomputable def raw (hk : 6*g+88 ≤ k) (x : Book g) (v : Offset) : Batches k :=
  (paperBank hk).input (member x v)

noncomputable def recover (hk : 6*g+88 ≤ k) (a : Batches k) : Point g :=
  unpack (Function.invFun (paperBank hk).input a)

theorem recover_raw (hg₀ : 0 < g) (hg : g ≤ 128) (hk : 6*g+88 ≤ k) (x : Book g) (v : Offset) :
    recover hk (raw hk x v) = (x,v) := by
  rw [recover, raw, Function.leftInverse_invFun (necessary_information hg₀ hg hk).distinct]
  rfl

private theorem physical (hg₀ : 0 < g) (hk : 6*g+88 ≤ k) (x : Book g) (v : Offset) :
    table hk x v = channelTable remainder (Sparse.coreBase false) (Sparse.coreBase true) (member x v) :=
  congrFun (Sparse.full_channel offsetRow hg₀ hk) _

def unitGain : ℚ := 128 * K + remainder + H 0

theorem unitGain_pos : 0 < unitGain := by
  unfold unitGain
  linarith [(abs_lt.mp remainder_bound).1, K_pos, H_nonneg 0]

def firstBase (g : ℕ) : ℚ := ∑ i : Fin g, tileActiveLoss false false i.val 0

private theorem firstBase_eq (x : Book g) : Sparse.coreBase false (core x) = firstBase g :=
  Equiv.sum_comp x.1 (fun i : Fin g ↦ tileActiveLoss false false i.val 0)

def quote (s : Finset (Fin g)) : ℚ := firstBase g - s.card * unitGain

theorem first_eq (hg₀ : 0 < g) (hk : 6*g+88 ≤ k) (x : Book g) (v : Offset) (s : Finset (Fin g)) :
    (table hk x v).first s = quote s + offsetLoss v := by
  rw [physical hg₀, channelTable, Table.first, Table.ofGainPrice_losses]
  change Sparse.coreBase false (core x) + offsetLoss v - ∑ _i ∈ s, unitGain = _
  rw [firstBase_eq, sum_const, nsmul_eq_mul, quote]
  abel

theorem second_eq (hg₀ : 0 < g) (hk : 6*g+88 ≤ k) (x : Book g) (v : Offset) (s : Finset (Fin g)) :
    (table hk x v).second s =
      Sparse.coreBase true (core x) + offsetLoss x.2.2 + ∑ i ∈ s, price remainder (core x) i := by
  rw [physical hg₀, channelTable, Table.second, Table.ofGainPrice_losses]
  rfl

theorem second_zero (hg₀ : 0 < g) (hk : 6*g+88 ≤ k) (x : Book g) (v : Offset) (s : Finset (Fin g)) :
    (table hk x v).second s = (table hk x 0).second s :=
  (second_eq hg₀ hk x v s).trans (second_eq hg₀ hk x 0 s).symm

theorem first_le_iff (hg₀ : 0 < g) (hk : 6*g+88 ≤ k) (x : Book g) (v : Offset)
    (s t : Finset (Fin g)) : (table hk x v).first s ≤ (table hk x v).first t ↔ t.card ≤ s.card := by
  rw [first_eq hg₀, first_eq hg₀, add_le_add_iff_right, quote, quote, sub_le_sub_iff_left,
    mul_le_mul_iff_left₀ unitGain_pos, Nat.cast_le]

theorem tradeoff (hg₀ : 0 < g) (hg : g ≤ 128) (hk : 6*g+88 ≤ k) (x : Book g) (v : Offset) :
    Tradeoff (table hk x v) := by
  rw [physical hg₀]
  exact channel_tradeoff hg remainder_bound _ _ _

/-- An unpriced reply may return any attaining mask at the inclusive ceiling. -/
def MaskAdmissible (d : Table (Fin g)) (B : ℚ) : Option (Finset (Fin g)) → Prop
  | none => ∀ t, B < d.second t
  | some s => Optimal d B s (d.first s)

def reprice (a : Option (Finset (Fin g))) := a.map fun s ↦ (s, quote s)

/-- The same deterministic quotation works for every source and first offset. -/
theorem reprice_iff (hg₀ : 0 < g) (hk : 6*g+88 ≤ k) (x : Book g) (v : Offset)
    (B : ℚ) (a : Option (Finset (Fin g))) :
    MaskAdmissible (table hk x v) B a ↔ Admissible (table hk x 0) B (reprice a) := by
  cases a with
  | none => simp only [MaskAdmissible, reprice, Option.map_none, Admissible, second_zero hg₀ hk x v]
  | some s =>
    have hz (t : Finset (Fin g)) : (table hk x 0).first t = quote t := by
      rw [first_eq hg₀]
      simp [offsetLoss]
    change Optimal (table hk x v) B s ((table hk x v).first s) ↔ Optimal (table hk x 0) B s (quote s)
    have cost := second_zero hg₀ hk x v
    have order := first_le_iff hg₀ hk x
    constructor
    · intro h
      refine ⟨(cost s).ge.trans h.feasible, hz s, fun t ht ↦ ?_⟩
      exact (hz s).ge.trans ((order 0 s t).mpr ((order v s t).mp (h.best t ((cost t).le.trans ht))))
    · intro h
      refine ⟨(cost s).le.trans h.feasible, rfl, fun t ht ↦ ?_⟩
      exact (order v s t).mpr ((order 0 s t).mp ((hz s).le.trans (h.best t ((cost t).ge.trans ht))))

/-- A finite set of budgets distinguishes all different second books by masks,
even when the two first offsets are chosen independently. -/
theorem mask_finite_queries (hg₀ : 0 < g) (hg : g ≤ 128) (hk : 6*g+88 ≤ k) :
    ∃ q : Finset ℚ, ∀ x y : Book g, x ≠ y → ∃ B ∈ q, ∀ v w a,
      ¬(MaskAdmissible (table hk x v) B a ∧ MaskAdmissible (table hk y w) B a) := by
  obtain ⟨q,hq⟩ := (necessary_information hg₀ hg hk).separating
  refine ⟨q, fun x y hxy ↦ ?_⟩
  have h : member x 0 ≠ member y 0 := fun eq ↦ hxy (congrArg (fun p ↦ (unpack p).1) eq)
  obtain ⟨B,hB,sep⟩ := hq _ _ h
  exact ⟨B,hB,fun v w a ⟨hx,hy⟩ ↦ sep (reprice a)
    ⟨(reprice_iff hg₀ hk x v B a).mp hx, (reprice_iff hg₀ hk y w B a).mp hy⟩⟩

end CalibrationInformation.Necessary.Subfamily
