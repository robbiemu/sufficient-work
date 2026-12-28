module

public import CalibrationInformation.Necessary.Channel
public import Mathlib.Data.Nat.Log
public import Mathlib.Data.Fintype.EquivFin
import Mathlib.Tactic.Positivity

/-! Exact charged width for the separating family. A fixed-length packet is an
integer in `Fin (2^bits)`. The matching upper bound ranks the entire source and
then solves its recovered loss table, with one common public reader. -/

@[expose] public section

namespace CalibrationInformation.Necessary

open Finset

set_option exponentiation.threshold 1200

def informationBits (g : ℕ) := 2 * (1038 + 488 * g)
def necessaryBits (g : ℕ) := informationBits g + Nat.clog 2 g.factorial

theorem word_card : Fintype.card Word = 2 ^ 488 := by
  change Fintype.card (Fin (2 ^ 216) × Fin (2 ^ 272)) = _
  rw [Fintype.card_prod, Fintype.card_fin, Fintype.card_fin, ← pow_add]

theorem source_card (g : ℕ) : Fintype.card (Source g) = 2 ^ informationBits g * g.factorial := by
  simp only [Source, Core, Fintype.card_prod, Fintype.card_perm, Fintype.card_fin,
    Fintype.card_fun, Offset]
  rw [show (2 : ℕ) ^ 216 * 2 ^ 272 = 2 ^ 488 by rw [← pow_add]]
  simp only [← pow_mul]
  unfold informationBits
  rw [Nat.mul_add, Nat.mul_comm 2 1038, Nat.mul_comm 2 (488 * g)]
  rw [show 1038 * 2 = 1038 + 1038 by omega, show 488 * g * 2 = 488 * g + 488 * g by omega]
  simp only [pow_add]
  ac_rfl

theorem card_fits_iff (g bits : ℕ) :
    Fintype.card (Source g) ≤ 2 ^ bits ↔ necessaryBits g ≤ bits := by
  rw [source_card]
  unfold necessaryBits
  by_cases h : informationBits g ≤ bits
  · obtain ⟨n, rfl⟩ := Nat.exists_eq_add_of_le h
    rw [pow_add, (mul_le_mul_iff_right₀ (by positivity : (0 : ℕ) < 2 ^ informationBits g)),
      Nat.add_le_add_iff_left, Nat.clog_le_iff_le_pow (by decide : 1 < 2)]
  · have hp : 2 ^ bits < 2 ^ informationBits g := Nat.pow_lt_pow_right (by decide) (by omega)
    have hf : 2 ^ informationBits g ≤ 2 ^ informationBits g * g.factorial :=
      Nat.le_mul_of_pos_right _ (Nat.factorial_pos _)
    exact iff_of_false (not_le.mpr (hp.trans_le hf)) (by omega)

def FixedReader {Source Tile : Type*} (table : Source → Table Tile) (bits : ℕ) : Prop :=
  ∃ (put : Source → Fin (2 ^ bits)) (read : Fin (2 ^ bits) → Reader Tile),
    ∀ x, Serves (table x) (read (put x))

/-- A finite family fitting in a fixed-length field has an exact reader by ranking
the source, recovering it on reachable packets and solving its finite table. -/
theorem reader_of_card_bound {Source Tile : Type*} [Fintype Source] [Nonempty Source]
    [Fintype Tile] [DecidableEq Tile] (table : Source → Table Tile) {bits : ℕ}
    (h : Fintype.card Source ≤ 2 ^ bits) : FixedReader table bits := by
  classical
  let put (x : Source) : Fin (2 ^ bits) := ((Fintype.equivFin _ x).castLE h)
  have inj : Function.Injective put := fun _ _ heq ↦ (Fintype.equivFin _).injective
    (Fin.ext (congrArg (fun z : Fin (2 ^ bits) ↦ z.val) heq))
  choose reader hr using fun x ↦ exists_priced_reader (table x)
  refine ⟨put, fun p ↦ reader (Function.invFun put p), fun x ↦ ?_⟩
  simpa only [Function.leftInverse_invFun inj x] using hr x

private theorem channel_packet_injective {g : ℕ} (hg : g ≤ 128) {R : ℚ} (hr : |R| < 5 * K)
    (f b : Core g → ℚ) {Packet : Type*} (put : Source g → Packet) (read : Packet → Reader (Fin g))
    (correct : ∀ x, Serves (channelTable R f b x) (read (put x))) : Function.Injective put := by
  intro x y heq
  apply channel_injective R f b
  exact priced_identifies (channel_tradeoff hg hr _ _ _) (channel_tradeoff hg hr _ _ _)
    (correct x) (heq ▸ correct y)

theorem channel_fixed_iff {g : ℕ} (hg : g ≤ 128) {R : ℚ} (hr : |R| < 5 * K)
    (f b : Core g → ℚ) (bits : ℕ) :
    FixedReader (channelTable R f b) bits ↔ necessaryBits g ≤ bits := by
  refine ⟨?_, fun h ↦ reader_of_card_bound _ ((card_fits_iff g bits).mpr h)⟩
  rintro ⟨put, read, correct⟩
  apply (card_fits_iff g bits).mp
  simpa only [Fintype.card_fin] using Fintype.card_le_of_injective put
    (channel_packet_injective hg hr f b put read correct)

theorem channel_prefix_bound {g : ℕ} (hg : g ≤ 128) {R : ℚ} (hr : |R| < 5 * K)
    (f b : Core g → ℚ) (bits : ℕ) (put : Source g → List Bool) (read : List Bool → Reader (Fin g))
    (correct : ∀ x, Serves (channelTable R f b x) (read (put x)))
    (cap : ∀ x, (put x).length ≤ bits)
    (free : InformationTheory.IsPrefixFree (Set.range put)) : necessaryBits g ≤ bits :=
  (card_fits_iff g bits).mp (card_le_of_prefixFree_cap bits put
    (channel_packet_injective hg hr f b put read correct) cap free)

/-- A finite set of budget queries suffices for the counting argument. -/
theorem channel_finite_queries {g : ℕ} (hg : g ≤ 128) {R : ℚ} (hr : |R| < 5 * K)
    (f b : Core g → ℚ) :
    ∃ queries : Finset ℚ, ∀ x y : Source g, x ≠ y → ∃ B ∈ queries, ∀ answer,
      ¬(Admissible (channelTable R f b x) B answer ∧ Admissible (channelTable R f b y) B answer) := by
  classical
  have pair (x y : Source g) (hxy : x ≠ y) : ∃ B, ∀ answer,
      ¬(Admissible (channelTable R f b x) B answer ∧ Admissible (channelTable R f b y) B answer) := by
    by_contra! hall
    choose read hread using hall
    exact hxy (channel_injective _ _ _ (priced_identifies (channel_tradeoff hg hr _ _ _)
      (channel_tradeoff hg hr _ _ _) (fun B ↦ (hread B).1) (fun B ↦ (hread B).2)))
  let query (p : Source g × Source g) : ℚ := if h : p.1 ≠ p.2 then (pair _ _ h).choose else 0
  refine ⟨univ.image query, fun x y h ↦ ⟨query (x,y), mem_image.mpr ⟨(x,y), mem_univ _, rfl⟩, ?_⟩⟩
  intro a
  have heq : query (x,y) = (pair x y h).choose := dite_eq_left h
  rw [heq]
  exact (pair x y h).choose_spec a

theorem necessaryBits_76 : necessaryBits 76 = 76622 := by decide +kernel

end CalibrationInformation.Necessary
