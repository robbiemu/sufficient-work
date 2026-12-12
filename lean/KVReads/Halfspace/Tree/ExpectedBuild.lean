module

public import KVReads.Halfspace.Tree.Install
public import KVReads.Halfspace.Tree.Expectation
public import KVReads.Halfspace.Tree.Schedule

/-!
# From the capped sampler to the cost of all appends

A fixed level exposes independent bit tapes for every possible node.
Only the actual node's tape appears in its charge. Projection of the
uniform product law gives the one-node sampler law. The recursive
writer conditions on one level at a time. The binary-carry argument
then charges all the resulting static builds.
-/

@[expose] public section

namespace KVReads.Halfspace.Tree

open Finset
open scoped BigOperators Sampling

scoped instance levelFintype (n : ℕ) : Fintype (LevelTape n) := inferInstance

scoped instance levelNonempty (n : ℕ) : Nonempty (LevelTape n) := inferInstance

variable {n d a p B : ℕ}

theorem expect_localTape (rows : Finset (Fin n)) (hm : 0 < rows.card)
    (f : Sampling.Tape rows.card Sampling.sampleSize → ℝ) :
    (𝔼 s : LevelTape n, f (localTape s rows hm)) = 𝔼 t, f t := by
  let G := fun p : Fin (n + 1) => Sampling.Tape p.val Sampling.sampleSize
  calc
    _ = 𝔼 u : (∀ p, G p), f (u (nodeSize rows)) :=
      expect_apply (B := fun _ : Fin n => ∀ p, G p)
        (representative rows hm) (fun u => f (u (nodeSize rows)))
    _ = _ := expect_apply (B := G) (nodeSize rows) f

theorem expect_intervalTapes (a p : ℕ) (room : a + p ≤ n)
    (f : (Fin (Nat.clog 2 p) → LevelTape n) → ℝ) :
    (𝔼 s : Tapes n, f (intervalTapes s a p room)) = 𝔼 t, f t := by
  let G := fun q : Fin (n + 1) => Fin (Nat.clog 2 q.val) → LevelTape n
  let size : Fin (n + 1) := ⟨p, by omega⟩
  calc
    _ = 𝔼 u : (∀ q, G q), f (u size) :=
      expect_apply (B := fun _ : Fin (n + 1) => ∀ q, G q)
        ⟨a, by omega⟩ (fun u => f (u size))
    _ = _ := expect_apply (B := G) size f

/-- The deterministic small tests can only reduce the additional sample
bill. The fallback contribution is already included in `writerRate`. -/
theorem priced_supply (K : Fin n → Fin d → ℤ) (hd : d ≤ 128) (N geoRate : ℕ) :
    AveragePrice (pageSupply K hd (Sampling.samplerRate N + geoRate))
      (Sampling.writerRate N geoRate) N := by
  intro rows hm hN
  let mask := Geometry.Mask.build K rows (card_pos.mp hm)
  let keys := fun i => mask.project (K i)
  have width : mask.width ≤ 128 :=
    (Geometry.Mask.build_valid K rows _).width_le.trans hd
  let rate := Sampling.samplerRate N + geoRate
  let price := rows.card * rate
  let bill := Sampling.drawBill keys rows hm price price
  calc
    _ ≤ 𝔼 s : LevelTape n, (bill (localTape s rows hm) : ℝ) := by
      apply expect_le_expect
      intro s _
      exact Nat.cast_le.mpr (selectSample_price rate keys rows hm width (localTape s rows hm))
    _ = 𝔼 t, (bill t : ℝ) := expect_localTape rows hm (fun t => (bill t : ℝ))
    _ ≤ _ := Sampling.expected_priced_draw_of_bound keys rows hm width geoRate hN

theorem interval_expected (K : Fin n → Fin d → ℤ) (hd : d ≤ 128) (rates : Rates)
    (a p : ℕ) (positive : 0 < p) (room : a + p ≤ n) :
    let w := liveWidth K (intervalRows n a p) (a + p)
    (𝔼 tapes : Fin (Nat.clog 2 p) → LevelTape n,
      ((intervalPlan K hd rates a p positive room tapes).price : ℝ)) ≤
        (((Nat.clog 2 p + 1) * (rates.base w +
          Sampling.writerRate (a + p) (rates.geometric w)) * p : ℕ) : ℝ) := by
  let rows := intervalRows n a p
  let w := liveWidth K rows (a + p)
  have size : rows.card = p := card_intervalRows room
  have hm : 0 < rows.card := size.symm ▸ positive
  have lim : rows.card ≤ a + p := by omega
  have height : rows.card ≤ 2 ^ Nat.clog 2 p :=
    size.le.trans (Nat.le_pow_clog (by decide) p)
  have h := expected_prepare (rates.base w) (priced_supply K hd (a + p) (rates.geometric w))
    _ rows hm height lim
  rw [size] at h
  exact h

namespace Rates

def Monotone (r : Rates) : Prop :=
  _root_.Monotone r.base ∧ _root_.Monotone r.geometric

/-- A per-rebuilt-row expectation bound, including all possible
branching levels within that static tree. -/
def factor (r : Rates) (B : ℕ) : ℕ :=
  (B + 1) * (r.base B + Sampling.samplerConstant * (B + 1)^Sampling.samplerExponent *
    (r.geometric B + 1))

theorem factor_bound {r : Rates} (mono : r.Monotone) {w : ℕ}
    (hw : w ≤ B) (hsize : a + p ≤ 2 ^ B) :
    (Nat.clog 2 p + 1) * (r.base w + Sampling.writerRate (a + p) (r.geometric w)) ≤
      r.factor B := by
  have depth : Nat.clog 2 p ≤ B :=
    Nat.clog_le_of_le_pow ((Nat.le_add_left ..).trans hsize)
  exact Nat.mul_le_mul (Nat.add_le_add_right depth _)
    (Nat.add_le_add (mono.1 hw)
      ((Sampling.writerRate_le _ hsize).trans
        (Nat.mul_le_mul_left _ (Nat.add_le_add_right (mono.2 hw) _))))

end Rates

theorem average_builder (K V : Fin n → Fin d → ℤ) (hd : d ≤ 128) {rates : Rates}
    (monotone : rates.Monotone) (fees : Fees d (Page d) Tag) (hn : n ≤ 2 ^ B)
    (hk : ∀ i j, (K i j).natAbs ≤ 2 ^ B) :
    Forest.AverageBuild (builder K V hd rates fees) (rates.factor B) := by
  intro a p hp room
  simp only [builder_eq]
  let plan := intervalPlan K hd rates a p hp room
  calc
    _ = 𝔼 t, ((plan t).price : ℝ) :=
      expect_intervalTapes a p room (fun t => ((plan t).price : ℝ))
    _ ≤ _ := interval_expected K hd rates a p hp room
    _ ≤ _ := Nat.cast_le.mpr (Nat.mul_le_mul_right _
      (Rates.factor_bound monotone (liveWidth_le (room.trans hn) (fun i _ => hk i)) (room.trans hn)))

end KVReads.Halfspace.Tree
