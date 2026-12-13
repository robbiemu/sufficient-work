module

public import KVReads.Li.Cost.Oracle.Box
public import KVReads.Li.Cost.Oracle.Compare
public import KVReads.Li.Cost.Oracle.Layout
public import KVReads.Li.Cost.Oracle.Score

/-!
# One test on one proposed row

Reserve eight fixed packets for the block slot, source key, query, shift,
level, cap, local prefix and comparison result. A source fetch is paid
afresh on every test. The cap is the record materialized by the prepass.
The sampler separately pays to acquire the shared prefix bits.
-/

@[expose] public section

namespace KVReads.Li.Cost.Oracle

open Halfspace (precision)
open Halfspace.Wire (fixedCost margin)
open SharedMarks.ChargedRefinement (readPrefix)

variable {B m H b : ℕ}

/-- Meter the very same directed evaluation that supplies both endpoints.
The two threshold divisions and two cap divisions are packet operations. -/
def metered (δ : ℚ) (a : Level) (c : ℚ) (p l w : ℕ) : (ℚ × ℚ) × ℕ :=
  let d := Grid.digits p l a
  let z := Weight.run δ d
  let scale := (2:ℚ)^d
  let t := a.threshold p
  ((z.1 / scale / t / c, (z.1 + 2) / scale / t / c), 8 * fixedCost w + z.2)

theorem metered_eq (δ : ℚ) (a : Level) (c : ℚ) (p l w : ℕ) :
    metered δ a c p l w = (Grid.box δ a c p l, evaluate w (Grid.digits p l a) δ) := rfl

def fee (s : Scores B m H) (v : Summary B H) (g : Grid H) (t r : ℕ)
    (j : Fin B) (i : Fin m) (h : Fin H) :=
  evaluate (Marks.width m H t r) (Grid.digits (precision (B*m)) (Marks.precision m r) (g h))
    (v.shift h - s h (j,i))

structure Test (K : Keys B m) (Q : Queries H) (v : Summary B H) (g : Grid H)
    (b t r : ℕ) (j : Fin B) (i : Fin m) (h : Fin H) : Prop where
  original : Score b (Q h) (K (j,i)) (v.shift h)
  operands :
    let p := precision (B*m)
    BoxWork (v.shift h - scores K Q h (j,i)) (g h) (Grid.cap v g p j) p
      (Marks.precision m r) (Marks.width m H t r)
  program :
    let p := precision (B*m)
    let l := Marks.precision m r
    let c := Grid.cap v g p j
    metered (v.shift h - scores K Q h (j,i)) (g h) c p l (Marks.width m H t r) =
      (Grid.boxesAt (scores K Q) v g j c l i h, fee (scores K Q) v g t r j i h)
  decisions : ∀ x : ℕ → Bool,
    let l := Marks.precision m r
    let box := Grid.boxes (scores K Q) v g j
    Comparison x l (Marks.width m H t r) (box l i h)
      (Marks.compareAt box l i (readPrefix x l) h)
  transfers : 1024 * (8 * (Marks.width m H t r + margin)) ≤ fee (scores K Q) v g t r j i h
  bill : fee (scores K Q) v g t r j i h ≤ Marks.width m H t r ^ degree

theorem test [NeZero B] [NeZero m] [NeZero H]
    {K : Keys B m} {Q : Queries H} {v : Summary B H} {f : Policy H}
    (hk : ∀ a, Index.Fits b (K a)) (hq : ∀ h, Index.Fits b (Q h))
    (hv : Sound (scores K Q) v) (hf : f.Valid)
    (r : ℕ) (j : Fin B) (i : Fin m) (h : Fin H) :
    Test K Q v (freeze m v f) b (tariffBits B m H b f.bits) r j i h := by
  let p := precision (B*m)
  let g := freeze m v f
  let w := allowance B m H b f.bits r
  have hg := freeze_valid hv hf
  have hc : Small p (Grid.cap v g p j) := dyadic (Grid.capNum_le v g p j) le_rfl
  have hs := score hk hq hv h (j,i)
  obtain ⟨h₁,h₂⟩ := grid_bounds hv f b h
  have hw := box_work hs.nonneg hs.reduced.1 hs.reduced.2 (hg h) h₁ h₂ hc
    (Grid.cap_pos hg hv.positive p j) (by unfold operandBits; omega)
    (by unfold p precision operandBits; omega) (room B m H b f.bits r)
  refine ⟨hs, hw, metered_eq .., ?_, (packet_transfers w).trans (Nat.le_add_right ..), ?_⟩
  · intro x
    exact compare _ x i h hw.scales.2.1 hw.ends
  · exact packet_fee (layout B m H b f.bits r).minimum
      (hw.frame.trans (Nat.mul_le_mul_right _ (by decide)))

end KVReads.Li.Cost.Oracle
