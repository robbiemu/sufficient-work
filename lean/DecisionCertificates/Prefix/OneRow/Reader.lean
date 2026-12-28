module

public import DecisionCertificates.Prefix.OneRow.Discarded

/-! The raw weight grid and the streaming reader. Update the three
statistics at each accepted code and stop on the first rejected test. -/

@[expose] public section

namespace DecisionCertificates.Prefix.OneRow

open Coefficients

variable {d j m : Nat}

theorem dot_split (h : d = j + m) (x y : Vec d) :
    dot x y = dot (fun i : Fin j => x ⟨i.val, by omega⟩) (fun i => y ⟨i.val, by omega⟩) +
      dot (fun i : Fin m => x ⟨j + i.val, by omega⟩) (fun i => y ⟨j + i.val, by omega⟩) := by
  induction j generalizing d with
  | zero =>
    have he : d = m := by omega
    cases he
    rw [dot.eq_1, Rat.zero_add]
    simp
  | succ j ih =>
    cases d with
    | zero => omega
    | succ d =>
      have h' : d = j + m := by omega
      rw [dot, ih h', dot.eq_2, Rat.add_assoc]
      simp only [Fin.succ_mk, Nat.succ_add]
      rfl

/-! ## Running state and examined coordinates -/

def state (S : Summary d) (row : Row) (p : Codes) (hp : p.length < d) : State :=
  ⟨normSq (back S.y hp), dot (front S.y hp) (row.residuals p), normSq (row.residuals p)⟩

private theorem back_drop {k : Nat} (y : Vec d) (hj : j < d) (hk : k < d) (h : k = j + 1) :
    normSq (back y hk) = normSq (back y hj) - y ⟨j, hj⟩ ^ 2 := by
  have he : d - (j + 1) + 1 = 1 + (d - (k + 1) + 1) := by omega
  have ht : (fun i : Fin (d - (k + 1) + 1) => back y hj ⟨1 + i.val, by omega⟩) =
      back y hk := by
    funext i
    unfold back
    congr 1
    apply Fin.ext
    simp only
    omega
  unfold normSq
  rw [dot_split he (back y hj) (back y hj), ht]
  change _ = y ⟨j, hj⟩ * y ⟨j, hj⟩ + 0 + _ - _
  grind

private theorem dot_snoc {k : Nat} (x y : Vec k) (h : k = j + 1) :
    dot x y = dot (fun i : Fin j => x ⟨i.val, by omega⟩) (fun i => y ⟨i.val, by omega⟩) +
      x ⟨j, by omega⟩ * y ⟨j, by omega⟩ := by
  rw [dot_split h, dot.eq_2, dot.eq_1, Rat.add_zero]
  rfl

/-- Add one actual residual and remove precisely its retained square
from the suffix. This holds for any appended code. -/
theorem state_advance (S : Summary d) (row : Row) (p : Codes) (q : Int)
    (hp : p.length < d) (hq : (p ++ [q]).length < d) :
    state S row (p ++ [q]) hq = (state S row p hp).advance
      (S.y ⟨p.length, hp⟩) (row.b p.length) row.W q := by
  have h : (p ++ [q]).length = p.length + 1 := by simp
  have hpre : (fun i : Fin p.length => row.residuals (p ++ [q]) ⟨i.val, by omega⟩) =
      row.residuals p := by
    funext i
    simp [Row.residuals, List.get_eq_getElem, List.getElem_append_left i.isLt]
  have hlast : row.residuals (p ++ [q]) ⟨p.length, by omega⟩ =
      row.W * (q : Rat) - 3 * row.b p.length := by
    simp [Row.residuals, List.get_eq_getElem, List.getElem_append_right (Nat.le_refl _)]
  dsimp only [state, State.advance]
  rw [back_drop S.y hp hq h, dot_snoc _ _ h, hpre, hlast]
  unfold normSq
  rw [dot_snoc (row.residuals (p ++ [q])) _ h, hpre, hlast]
  congr 2
  grind

private theorem state_empty (S : Summary (d + 1)) (row : Row) :
    state S row [] (Nat.zero_lt_succ d) = ⟨normSq S.y, 0, 0⟩ := by
  have h : back S.y (Nat.zero_lt_succ d) = S.y := by
    funext i
    simp [back]
  dsimp only [state, List.length_nil]
  rw [h]
  rfl

private theorem scan_eq (S : Summary d) (row : Row) (hok : S.ok = true)
    (p : Codes) (a : State) (fuel : Nat) (hlen : p.length + fuel = d)
    (ha : ∀ hp : p.length < d, a = state S row p hp) :
    let r := scan S row a p.length p.reverse fuel
    r.codes = screenFrom (estimate S row) p fuel ∧
      r.examined = min d (r.codes.length + 1) := by
  induction fuel generalizing p a with
  | zero =>
    simp only [scan, List.reverse_reverse, screenFrom]
    exact ⟨trivial, by omega⟩
  | succ fuel ih =>
    have hp : p.length < d := by omega
    let y := S.y ⟨p.length, hp⟩
    let w := row.b p.length
    let b := interval w row.W y a.s a.v a.F
    have he : estimate S row p = Squared.band b.1 b.2 := by
      dsimp only [estimate, Squared.sketch, read, b]
      rw [hok, ite_eq_left rfl, dite_eq_left hp, ha hp]
      rfl
    dsimp only
    rw [scan, dite_eq_left hp, screenFrom, he]
    dsimp only
    by_cases hm : Squared.Passes b.1 b.2
    · rw [ite_eq_left hm, ite_eq_left (Squared.strictMargin_iff.mpr hm),
        Squared.band, ite_eq_left hm]
      let q := code b.1
      have hnext : ∀ hh : (p ++ [q]).length < d,
          a.advance y w row.W q = state S row (p ++ [q]) hh := by
        intro hh
        rw [state_advance S row p q hp hh, ha hp]
      have ht := ih (p ++ [q]) _ (by simp; omega) hnext
      simp only [List.length_append, List.length_cons, List.length_nil, List.reverse_append,
        List.reverse_cons, List.reverse_nil] at ht
      exact ht
    · rw [ite_eq_right hm, ite_eq_right (mt Squared.strictMargin_iff.mp hm),
        List.reverse_reverse]
      exact ⟨rfl, by dsimp only; omega⟩

private theorem stop (S : Summary d) (row : Row) (h : S.ok ≠ true)
    (p : Codes) (fuel : Nat) : screenFrom (estimate S row) p fuel = p := by
  cases fuel with
  | zero => rfl
  | succ fuel =>
    have ht : ¬ (estimate S row p).StrictMargin := by
      apply mt Squared.strictMargin_iff.mp
      simp only [read, ite_eq_right h]
      decide +kernel
    rw [screenFrom, ite_eq_right ht]

/-- The streaming reader returns the same prefix as the full-prefix
specification. On a successful matrix check it tests every returned
coordinate after the first, plus exactly one more if it stopped early. -/
theorem run_eq : ReaderChallenge := by
  intro d S row
  cases d with
  | zero => simp [run, screen]
  | succ d =>
    let q := code (3 * row.b 0 / row.W)
    dsimp only [run, screen]
    rw [dite_eq_left (Nat.zero_lt_succ d)]
    by_cases hok : S.ok = true
    · rw [ite_eq_left hok, ite_eq_left hok, sumSquares_eq]
      let a : State := ⟨normSq S.y, 0, 0⟩
      have hnext : ∀ hp : [q].length < d + 1,
          a.advance (S.y 0) (row.b 0) row.W q = state S row [q] hp := by
        intro hp
        have hi := state_advance S row [] q (Nat.zero_lt_succ d) hp
        rw [state_empty] at hi
        exact hi.symm
      exact scan_eq S row hok [q] _ d (by simp; omega) hnext
    · rw [ite_eq_right hok, ite_eq_right hok, stop S row hok]
      exact ⟨rfl, by dsimp only; omega⟩


/-! ## Fixed grid from the original row -/

private theorem peak_spec (x : Vec d) :
    (∀ k, (x k).abs ≤ peak x) ∧ (peak x = 0 ∨ ∃ k, peak x = (x k).abs) := by
  induction d with
  | zero => exact ⟨fun k => Fin.elim0 k, Or.inl rfl⟩
  | succ d ih =>
    let t := fun k : Fin d => x k.succ
    have hp : peak x = max (x 0).abs (peak t) := by
      simp only [peak, List.ofFn_succ, List.foldr_cons, t]
    rw [hp]
    constructor
    · intro k
      cases k using Fin.cases with
      | zero => grind
      | succ i =>
        have hi : (x i.succ).abs ≤ peak t := (ih t).1 i
        grind
    · rw [Rat.max_def]
      split
      · rcases (ih t).2 with h | ⟨k, h⟩
        · exact Or.inl h
        · exact Or.inr ⟨k.succ, h⟩
      · exact Or.inr ⟨0, rfl⟩

/-- The positive physical step is W/3 for a nonzero row. For a zero
row the reference uses W = 1, which gives zero at every position. -/
theorem raw_grid (x : Vec d) : Grid x (raw x) := by
  obtain ⟨hu, he⟩ := peak_spec x
  have hx : ∀ i : Fin d, (raw x).b i.val = x i := by
    intro i
    simp [raw]
  by_cases h : peak x = 0
  · have hall : ∀ i, x i = 0 := by
      intro i
      have hi := hu i
      have h0 : 0 ≤ (x i).abs := Rat.abs_nonneg
      exact Rat.abs_eq_zero_iff.mp (by grind)
    have hw : (raw x).W = 1 := by simp [raw, h]
    refine ⟨by rw [hw]; decide, ?_, Or.inl ⟨hall, hw⟩⟩
    exact fun i => ⟨hx i, by rw [hall i, Rat.abs_zero, hw]; decide⟩
  · obtain ⟨k, hk⟩ := he.resolve_left h
    have hw : (raw x).W = peak x := by simp [raw, h]
    have hne : x k ≠ 0 := by
      intro hz
      rw [hz, Rat.abs_zero] at hk
      exact h hk
    refine ⟨?_, fun i => ⟨hx i, by rw [hw]; exact hu i⟩, Or.inr ⟨k, hne, hw.trans hk⟩⟩
    rw [hw, hk]
    exact Rat.abs_pos_iff.mpr hne

theorem raw_units (x : Vec d) : InGridUnits x (raw x) := by
  obtain ⟨hw, hb, _⟩ := raw_grid x
  by_cases h : peak x = 0
  · have hs : gridUnit x = 1 := by simp [gridUnit, h]
    have hw1 : (raw x).W = 1 := by simp [raw, h]
    refine ⟨by rw [hs]; decide, ?_⟩
    intro i
    have hz : x i = 0 := by
      have hle := (peak_spec x).1 i
      have hnn : 0 ≤ (x i).abs := Rat.abs_nonneg
      exact Rat.abs_eq_zero_iff.mp (by grind)
    rw [(hb i).1, hz, hw1, hs, Rat.mul_zero]
  · have he : (raw x).W = peak x := by simp [raw, h]
    have hs : gridUnit x = peak x / 3 := by simp [gridUnit, h]
    have hp : 0 < peak x / 3 := by
      rw [Rat.lt_div_iff (by decide)]
      grind
    refine ⟨by rw [hs]; exact hp, ?_⟩
    intro i
    rw [(hb i).1, he, hs]
    have h1 := Rat.div_mul_cancel (a := peak x) (b := 3) (by decide)
    have h2 := Rat.div_mul_cancel (a := 3 * x i) h
    have h3 := Rat.div_mul_cancel (a := x i) (Rat.ne_of_gt hp)
    grind

end DecisionCertificates.Prefix.OneRow
