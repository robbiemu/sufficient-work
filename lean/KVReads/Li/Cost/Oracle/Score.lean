module

public import KVReads.Li.Grid
public import KVReads.Li.Index

/-!
# Original-row arithmetic

The shift is already stored. Its attaining row is used here only to prove
a width bound. The same estimates apply to a block maximizer during the
prepass, a proposed address on any retry and a value read at emission.
-/

@[expose] public section

namespace KVReads.Li.Cost

variable {B m H b : ℕ} [NeZero B] [NeZero m]
  {K : Keys B m} {Q : Queries H} {v : Summary B H}

theorem shift_bounds (hk : ∀ a, Index.Fits b (K a)) (hq : ∀ h, Index.Fits b (Q h))
    (hv : Sound (scores K Q) v) (h : Fin H) :
    (v.shift h).num.natAbs ≤ 2^(258*b+7) ∧ (v.shift h).den ≤ 2^(256*b) := by
  obtain ⟨a, ha⟩ := max_witness (scores K Q) h
  rw [hv.exact, ha]
  exact Index.dot_bounds (hq h) (hk a)

theorem deficit_bounds (hk : ∀ a, Index.Fits b (K a)) (hq : ∀ h, Index.Fits b (Q h))
    (hv : Sound (scores K Q) v) (h : Fin H) (a : Address B m) :
    (v.shift h - scores K Q h a).num.natAbs ≤ 2^(514*b+8) ∧
      (v.shift h - scores K Q h a).den ≤ 2^(512*b) := by
  obtain ⟨i, hi⟩ := max_witness (scores K Q) h
  rw [hv.exact, hi]
  exact Index.sub_dot_bounds (hq h) (hk i) (hq h) (hk a)

namespace Oracle

/-- The two cross products, signed subtraction and denominator before
reducing the rational deficit. -/
structure Difference (b : ℕ) (t x : ℚ) : Prop where
  left : (t.num * x.den).natAbs ≤ 2^(514*b+7)
  right : (x.num * t.den).natAbs ≤ 2^(514*b+7)
  top : (t.num * x.den - x.num * t.den).natAbs ≤ 2^(514*b+8)
  bottom : t.den * x.den ≤ 2^(512*b)

theorem difference {t x : ℚ}
    (ht : t.num.natAbs ≤ 2^(258*b+7) ∧ t.den ≤ 2^(256*b))
    (hx : x.num.natAbs ≤ 2^(258*b+7) ∧ x.den ≤ 2^(256*b)) :
    Difference b t x := by
  have prod (u : ℤ) (d : ℕ) (hn : u.natAbs ≤ 2^(258*b+7)) (hd : d ≤ 2^(256*b)) :
      (u*d).natAbs ≤ 2^(514*b+7) := by
    rw [Int.natAbs_mul, Int.natAbs_natCast]
    exact (Nat.mul_le_mul hn hd).trans_eq (by rw [← pow_add, show 258*b+7+256*b = 514*b+7 by omega])
  have hl := prod _ _ ht.1 hx.2
  have hr := prod _ _ hx.1 ht.2
  refine ⟨hl, hr, ?_, ?_⟩
  · rw [sub_eq_add_neg]
    apply (Int.natAbs_add_le _ _).trans
    rw [Int.natAbs_neg]
    exact (Nat.add_le_add hl hr).trans_eq (by rw [← Nat.mul_two, ← pow_succ])
  · exact (Nat.mul_le_mul ht.2 hx.2).trans_eq (by rw [← pow_add, show 256*b+256*b = 512*b by omega])

/-- Inputs, all possible partial sums, the shift and the directed evaluator's
rational argument. The partial sum fields also cover different fold orders. -/
structure Score (b : ℕ) (q k : Coordinates) (t : ℚ) : Prop where
  input : Index.Fits b q ∧ Index.Fits b k
  product : ∀ i, ((q i).num * (k i).num).natAbs ≤ 2^(2*b) ∧ (q i).den * (k i).den ≤ 2^(2*b)
  partialSum : ∀ s : Finset (Fin 128),
    let x := ∑ i ∈ s, q i * k i
    x.num.natAbs ≤ 2^(258*b+7) ∧ x.den ≤ 2^(256*b)
  merge : ∀ s u : Finset (Fin 128),
    let x := ∑ i ∈ s, q i * k i
    let y := ∑ i ∈ u, q i * k i
    (x.num*y.den + y.num*x.den).natAbs ≤ 2^(514*b+8) ∧ x.den*y.den ≤ 2^(512*b)
  shift : t.num.natAbs ≤ 2^(258*b+7) ∧ t.den ≤ 2^(256*b)
  subtract : Difference b t (Index.dot q k)
  nonneg : 0 ≤ t - Index.dot q k
  reduced : (t - Index.dot q k).num.natAbs ≤ 2^(514*b+8) ∧
    (t - Index.dot q k).den ≤ 2^(512*b)

/-- Neither product is allowed to hide behind cancellation in a merge. -/
theorem Score.merge_products {q k : Coordinates} {t : ℚ} (ok : Score b q k t)
    (s u : Finset (Fin 128)) :
    let x := ∑ i ∈ s, q i * k i
    let y := ∑ i ∈ u, q i * k i
    (x.num*y.den).natAbs ≤ 2^(514*b+7) ∧ (y.num*x.den).natAbs ≤ 2^(514*b+7) := by
  have h := difference (ok.partialSum s) (ok.partialSum u)
  exact ⟨h.left, h.right⟩

theorem score (hk : ∀ a, Index.Fits b (K a)) (hq : ∀ h, Index.Fits b (Q h))
    (hv : Sound (scores K Q) v) (h : Fin H) (a : Address B m) :
    Score b (Q h) (K a) (v.shift h) := by
  have ht := shift_bounds hk hq hv h
  refine ⟨⟨hq h, hk a⟩, ?_, Index.partial_bounds (hq h) (hk a), Index.raw_add (hq h) (hk a),
    ht, difference ht (Index.dot_bounds (hq h) (hk a)), ?_, deficit_bounds hk hq hv h a⟩
  · intro i
    obtain ⟨hu,hd,_⟩ := Index.raw_inputs (hq h) (hk a) i
    exact ⟨hu,hd⟩
  · rw [hv.exact]
    exact deficit_nonneg (scores K Q) h a

end Oracle
end KVReads.Li.Cost
