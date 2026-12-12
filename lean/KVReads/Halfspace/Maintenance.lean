module

public import KVReads.Halfspace.Layout
public import KVReads.Halfspace.Growth
public import KVReads.Halfspace.Tree

/-!
# Writer and directory, including the width field

Storage is a worst-case statement about every published state. Work
averages over fresh bits for a fixed input history. Dividing the total by
the length is amortization only. An individual append can rebuild the
entire prefix.
-/

@[expose] public section

namespace KVReads.Halfspace

open Finset Filter Asymptotics
open scoped BigOperators Sampling KVReads.Halfspace.Tree

variable {n d B : ℕ} {K V : Fin n → Fin d → ℤ}

noncomputable section

def History.writerWork (x : History K V n) : ℕ :=
  x.blocks.writerWork + x.headerWork

/-- All append, rebuild, random bit, fallback and publication costs. -/
def expectedWork (K V : Fin n → Fin d → ℤ) (hd : d ≤ 128) :=
  𝔼 s : Tree.Tapes n, ((construct K V hd s).writerWork : ℝ)

def buildConstant := writerConstant + Wire.fixedConstant

def appendLimit (n B : ℕ) : ℝ :=
  buildConstant * ((B + n.size + 1 : ℕ):ℝ)^8

private theorem header_le (K V : Fin n → Fin d → ℤ) (hd : d ≤ 128) (hk : keyWidth K ≤ B) :
    (𝔼 s : Tree.Tapes n, ((construct K V hd s).headerWork : ℝ)) ≤
      ((n * Wire.fixedConstant * (B+n.size+1)^8 : ℕ):ℝ) := by
  apply expect_le univ_nonempty
  intro s _
  apply Nat.cast_le.mpr
  have hb : keyWidth K ≤ B+n.size := by omega
  have hw : n.size ≤ B+n.size := by omega
  rw [Nat.mul_assoc]
  exact (History.header_bound (Tree.builder K V hd Tree.rates (geometryFees d) s)
    n le_rfl hw hb).trans (Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _
      (Nat.pow_le_pow_right (Nat.succ_pos _) (by decide))))

theorem expected_le (K V : Fin n → Fin d → ℤ) (hd : d ≤ 128)
    (hk : keyWidth K ≤ B) (hv : ∀ i j, (V i j).natAbs ≤ 255 * 2^253) :
    expectedWork K V hd ≤ n * appendLimit n B := by
  obtain ⟨hw, hm⟩ := prefix_fits hk
  simp only [expectedWork, History.writerWork, construct_blocks, Nat.cast_add, expect_add_distrib]
  refine (add_le_add (Tree.writer_bound K V hd hw hm hv) (header_le K V hd hk)).trans_eq ?_
  unfold appendLimit buildConstant writerExponent
  rw [← Nat.cast_add, ← Nat.add_mul, ← Nat.mul_add]
  rw [Nat.cast_mul, Nat.cast_mul, Nat.cast_pow, mul_assoc]

/-- The witness in each field is the same append-only program. -/
structure Maintained (K V : Fin n → Fin d → ℤ) (hd : d ≤ 128) (B : ℕ) : Prop where
  published : ∀ s, (construct K V hd s).publish.forest.Published
  coverage : ∀ s,
    let x := construct K V hd s
    (Tree.measuredBuild K V hd s).state = x.publish.forest ∧
    (Tree.measuredBuild K V hd s).writerWork + x.headerWork ≤ x.writerWork
  pages : ∀ s, (construct K V hd s).publish.forest.pages ≤ 2*n
  storage : ∀ s, (construct K V hd s).publish.storage ≤ n * indexConstant * (B+n.size+1)
  offsets : ∀ s, let db := (construct K V hd s).publish
    ∀ i ≤ db.storage, i < 2^(Wire.wordBits db.forest.backingWidth - 2)
  total : expectedWork K V hd ≤ n * appendLimit n B
  amortized : expectedWork K V hd / n ≤ appendLimit n B

theorem maintained (K V : Fin n → Fin d → ℤ) (hd : d ≤ 128) (hn : 0 < n)
    (hk : keyWidth K ≤ B) (hv : ∀ i j, (V i j).natAbs ≤ 255 * 2^253) :
    Maintained K V hd B := by
  have ht := expected_le K V hd hk hv
  refine ⟨construct_published K V hd, fun s => ?_,
    fun s => (construct K V hd s).publish.forest.storage.1,
    fun s => space_le _ (construct_published K V hd s) hn hd hk hv, ?_, ht, ?_⟩
  · obtain ⟨hs, hw⟩ := Tree.measured_build_spec K V hd s
    simp only [History.publish, History.writerWork, construct_blocks]
    exact ⟨hs, Nat.add_le_add hw le_rfl⟩
  · exact fun s i hi => Directory.address_lt _ (construct_published K V hd s) hn hd hv hi
  · exact (div_le_iff₀ (by positivity : (0:ℝ) < n)).mpr (by rw [mul_comm]; exact ht)

theorem append_polylog {schedule : ℕ → ℕ} (hb : Polylog schedule) :
    ∃ a : ℝ, (fun n => appendLimit n (schedule n)) =O[atTop]
      fun n => (Real.log (n:ℝ))^a := by
  obtain ⟨a, h⟩ := hb.power 8
  exact ⟨a, h.const_mul_left (buildConstant:ℝ)⟩

end
end KVReads.Halfspace
