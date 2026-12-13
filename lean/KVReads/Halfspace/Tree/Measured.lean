module

public import KVReads.Halfspace.Tree.LocalWork

/-!
# Instrumentation of plan preparation

Follow the writer's constant-key test, masked sample and partition down
the same children. The meter is an analytical function. Its result is
dominated pathwise by the price returned with the generated plan. At
every recursive call the original live prefix covers the source IDs,
including draws which will fail their geometric test.
-/

@[expose] public section

namespace KVReads.Halfspace.Tree

variable {n d a p B N : ℕ} {K : Fin n → Fin d → ℤ}

noncomputable section

def measuredPrepare (K : Fin n → Fin d → ℤ) (hd : d ≤ 128) (N B : ℕ) :
    (e : ℕ) → (Fin e → LevelTape n) → (rows : Finset (Fin n)) →
      0 < rows.card → rows.card ≤ 2^e → ℕ
  | 0, _, rows, _, _ => terminalWork B rows.card
  | e+1, tapes, rows, hm, height =>
    if constant : same K rows hm then terminalWork B rows.card
    else
      let large := varying_large constant
      let a := supplyAt K hd N B (tapes 0) rows hm
      branchWork K hd N B (tapes 0) rows hm +
        ∑ c, measuredPrepare K hd N B e (Fin.tail tapes) (Grouping.groups a.entries c)
          (Finset.card_pos.mpr ((a.split large).occupied c))
          ((a.split large).child_bound height c)

theorem measured_prepare_le (hd : d ≤ 128) (e : ℕ) (tapes : Fin e → LevelTape n)
    (rows : Finset (Fin n)) (hm : 0 < rows.card) (height : rows.card ≤ 2^e)
    (live : Live K N B rows) :
    measuredPrepare K hd N B e tapes rows hm height ≤
      (prepare (rates.base B) (supplyAt K hd N B) e tapes rows hm height).price := by
  induction e generalizing rows with
  | zero =>
    simp only [measuredPrepare, prepare, terminal]
    exact terminalWork_le ..
  | succ e ih =>
    by_cases constant : same K rows hm
    · simp only [measuredPrepare, prepare, dite_eq_left constant, terminal]
      exact terminalWork_le ..
    · have large := varying_large constant
      let node := supplyAt K hd N B (tapes 0) rows hm
      simp only [measuredPrepare, prepare, dite_eq_right constant, assemble_price]
      refine Nat.add_le_add (branchWork_le live hd (tapes 0) hm large) (Finset.sum_le_sum ?_)
      intro c _
      exact ih _ _ _ _ (live.restrict ((node.split large).subset c))

def measuredInterval (K : Fin n → Fin d → ℤ) (hd : d ≤ 128)
    (a p : ℕ) (positive : 0 < p) (room : a + p ≤ n)
    (tapes : Fin (Nat.clog 2 p) → LevelTape n) : ℕ :=
  let rows := intervalRows n a p
  let width := liveWidth K rows (a+p)
  measuredPrepare K hd (a+p) width _ tapes rows
    (by rw [card_intervalRows room]; exact positive)
    (by rw [card_intervalRows room]; exact Nat.le_pow_clog (by decide) _)

/-- An interval needs only its own original source and live endpoint.
The preparation price of this plan suffices on every tape. -/
theorem interval_measured_le (K : Fin n → Fin d → ℤ) (hd : d ≤ 128)
    (a p : ℕ) (positive : 0 < p) (room : a + p ≤ n)
    (tapes : Fin (Nat.clog 2 p) → LevelTape n) :
    measuredInterval K hd a p positive room tapes ≤
      (intervalPlan K hd rates a p positive room tapes).price :=
  measured_prepare_le hd _ tapes _
    (by rw [card_intervalRows room]; exact positive)
    (by rw [card_intervalRows room]; exact Nat.le_pow_clog (by decide) _)
    (Live.interval K room)

end

end KVReads.Halfspace.Tree
