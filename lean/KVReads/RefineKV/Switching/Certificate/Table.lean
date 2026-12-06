module

public import KVReads.RefineKV.State
public import KVReads.RefineKV.Switching.Coefficients
public import KVReads.RefineKV.Switching.Layout
import Mathlib.Tactic

/-! The six heads' page tables and the aggregate states used in the proof. -/

@[expose] public section

namespace KVReads.RefineKV.Switching

/-- A head sees A, one B block, and C. -/
def blockValue (j : Fin 4) (x y z : ℝ) : PageId → ℝ
  | .inl _ => x
  | .inr (.inl (k, _)) => if k = j then y else 0
  | .inr (.inr _) => z

noncomputable def table (w : Fin 4) (h : Fin 6) : PageTable PageId where
  suffixMass := 1
  approxMass := fun _ => 32
  exactMass := fun p => 32 + blockValue (blockOf h) (if blockOf h = w then m / 16 else m) n c p
  margin := blockValue (blockOf h) m n c
  distortion := blockValue (blockOf h) a b f

/-- The normalized aggregate Eq. 4 certificate must pass on every head. -/
def passes (w : Fin 4) (S : Finset PageId) : Prop :=
  ∀ h, ((table w h).totals S).bound ≤ 1 / 20

@[simp] theorem table_gain (w : Fin 4) (h : Fin 6) (p : PageId) :
    (table w h).gain p = blockValue (blockOf h) (if blockOf h = w then m / 16 else m) n c p := by
  simp [PageTable.gain, table]

@[simp] theorem table_initialMass (w : Fin 4) (h : Fin 6) :
    (table w h).initialMass = 16385 := by
  norm_num [PageTable.initialMass, table, PageId, Fintype.card_sum, Fintype.card_prod]

theorem table_valid (w : Fin 4) (h : Fin 6) : (table w h).Valid := by
  obtain ⟨hm, _, ha, _⟩ := common_bounds
  obtain ⟨hn, _, hb, _⟩ := target_bounds
  obtain ⟨hc, _, hf, _⟩ := decoy_bounds
  refine ⟨by simp, ?_, ?_, ?_⟩
  · intro p
    rw [table_gain]
    rcases p with i | ⟨k, i⟩ | i <;> dsimp [blockValue]
    · split <;> linarith only [hm]
    · split <;> linarith only [hn]
    · linarith only [hc]
  · intro p
    rw [table_gain]
    rcases p with i | ⟨k, i⟩ | i <;> dsimp [table, blockValue]
    · split <;> linarith only [hm]
    · exact le_rfl
    · exact le_rfl
  · rintro (i | ⟨k, i⟩ | i) <;> dsimp [table, blockValue]
    · linarith only [ha]
    · split <;> linarith only [hb]
    · linarith only [hf]

theorem blockValue_eq (j : Fin 4) (x y z : ℝ) (p : PageId) :
    blockValue j x y z p = (if p ∈ common then x else 0) +
      (if p ∈ target j then y else 0) + (if p ∈ decoys then z else 0) := by
  rcases p with i | ⟨k, i⟩ | i <;> simp [blockValue]

private theorem sum_blockValue (j : Fin 4) (x y z : ℝ) (S : Finset PageId) :
    ∑ p ∈ S, blockValue j x y z p =
      (S ∩ common).card * x + (S ∩ target j).card * y + (S ∩ decoys).card * z := by
  simp_rw [blockValue_eq]
  simp [Finset.sum_add_distrib, Finset.sum_ite_mem]

/-- The initial aggregate is the same for every world and head. -/
theorem totals_initial (w : Fin 4) (h : Fin 6) :
    (table w h).totals ∅ = ⟨16385, 160 * m + 64 * n + 96 * c, 160 * a + 64 * b + 96 * f⟩ := by
  unfold PageTable.totals
  rw [table_initialMass]
  simp only [table, Finset.sum_empty, add_zero, Finset.sdiff_empty, sum_blockValue,
    Finset.univ_inter, card_common, card_target, card_decoys, Nat.cast_ofNat]

/-- Mixed masses after opening A on a light and a heavy head. -/
noncomputable def L : ℝ := 16385 + 10 * m
noncomputable def U : ℝ := 16385 + 160 * m

/-- All remaining gains equal their margins. The open counts of matching B and C
are the only further information needed for the aggregate. -/
noncomputable def afterCommon (z k l : ℝ) : Totals ℝ :=
  ⟨z + k * n + l * c, (64 - k) * n + (96 - l) * c, (64 - k) * b + (96 - l) * f⟩

theorem totals_of_common_subset (w : Fin 4) (h : Fin 6)
    {S : Finset PageId} (hS : common ⊆ S) :
    (table w h).totals S = afterCommon (if blockOf h = w then L else U)
      (S ∩ target (blockOf h)).card (S ∩ decoys).card := by
  unfold PageTable.totals
  simp only [table_initialMass, table_gain, Finset.sum_sdiff_eq_sub (Finset.subset_univ S)]
  simp only [table, sum_blockValue, Finset.inter_eq_right.mpr hS, Finset.univ_inter,
    card_common, card_target, card_decoys, Nat.cast_ofNat, afterCommon]
  congr 1
  · split <;> simp only [L, U] <;> ring
  · ring
  · ring

theorem totals_common (w : Fin 4) (h : Fin 6) :
    (table w h).totals common = ⟨if blockOf h = w then L else U, 64 * n + 96 * c,
      64 * b + 96 * f⟩ := by
  rw [totals_of_common_subset w h Finset.Subset.rfl,
    Finset.disjoint_iff_inter_eq_empty.mp (disjoint_common_target _),
    Finset.disjoint_iff_inter_eq_empty.mp disjoint_common_decoys]
  simp [afterCommon]

/-- The light dense mass excludes both a missing common page and six missing target pages. -/
theorem light_dense_upper : L + 64 * n + 96 * c < 39 * m ∧
    L + 64 * n + 96 * c < 240 * n := by
  obtain ⟨hm, hm', _⟩ := common_bounds
  obtain ⟨hn, hn', _⟩ := target_bounds
  have hc := decoy_bounds.2.1
  unfold L
  constructor <;> linarith only [hm, hm', hn, hn', hc]

end KVReads.RefineKV.Switching
