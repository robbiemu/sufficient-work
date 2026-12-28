module

public import ProbeLimits.Neighbors.Construction

/-! A concrete strict-score family. Low reserve, alternating insider and outsider
blocks, and high reserve are numbered consecutively from zero. Assigning each
marked block in increasing ID order fixes one of the manuscript's allowable
orders. The independent marked sets remain uniformly random. -/

@[expose] public section

namespace ProbeLimits.Neighbors

open Finset

noncomputable section

theorem marks_card {n r : ℕ} (a : Marks n r) : a.val.card = r :=
  (mem_powersetCard.mp a.property).2

/-- Index within the marked block, numbered by increasing public ID. -/
def ordinal {n r : ℕ} (a : Marks n r) (i : Fin n) : ℕ := (a.val.filter (· < i)).card

theorem ordinal_lt {n r : ℕ} (a : Marks n r) {i : Fin n} (hi : i ∈ a.val) : ordinal a i < r := by
  exact (card_lt_card ((filter_ssubset (p := fun x ↦ x < i)).mpr ⟨i, hi, lt_irrefl _⟩)).trans_eq (marks_card a)

private theorem ordinal_strict {n r : ℕ} (a : Marks n r) {i j : Fin n}
    (hi : i ∈ a.val) (hij : i < j) : ordinal a i < ordinal a j := by
  have hsub : a.val.filter (· < i) ⊆ a.val.filter (· < j) := by
    intro x hx
    obtain ⟨hm, hl⟩ := mem_filter.mp hx
    exact mem_filter.mpr ⟨hm, hl.trans hij⟩
  exact card_lt_card ((ssubset_iff_of_subset hsub).mpr ⟨i, mem_filter.mpr ⟨hi, hij⟩, by simp⟩)

theorem ordinal_injective {n r : ℕ} (a : Marks n r) {i j : Fin n}
    (hi : i ∈ a.val) (hj : j ∈ a.val) (heq : ordinal a i = ordinal a j) : i = j := by
  obtain h | h | h := lt_trichotomy i j
  · exact False.elim ((ordinal_strict a hi h).ne heq)
  · exact h
  · exact False.elim ((ordinal_strict a hj h).ne heq.symm)

def start (r cut : ℕ) : ℕ := 48 + cut * (2 * r)

theorem start_succ (r cut : ℕ) : start r (cut + 1) = start r cut + r + r := by
  simp only [start, Nat.add_mul, Nat.one_mul, two_mul]
  omega

def scores (L r : ℕ) : Cutoff ℕ L r where
  reserveI i := start r L + i.val
  reserveO o := o.val
  markI j a i := start r j.val + ordinal a i
  markO j a o := start r j.val + r + ordinal a o

/-- Every insider at the cutoff is in its high reserve or at a later insider block.
Distinct IDs always have distinct scores. -/
theorem insider_profile {L r : ℕ} (w : Schedule L r) {cut : ℕ} (hc : cut ≤ L) :
    (∀ i, start r cut ≤ (scores L r).insider w cut i ∧
      (scores L r).insider w cut i < start r L + 16) ∧
    Function.Injective ((scores L r).insider w cut) := by
  induction hc using Nat.decreasingInduction with
  | self =>
    have reserve (i : Fin 16) : (scores L r).insider w L i = start r L + i.val := by
      simp [Cutoff.insider, Cutoff.scan, scores]
    constructor
    · intro i
      rw [reserve]
      exact ⟨Nat.le_add_right _ _, Nat.add_lt_add_left i.isLt _⟩
    · intro i i' heq
      simp only [reserve, Nat.add_left_cancel_iff] at heq
      exact Fin.ext heq
  | of_succ cut hcut ih =>
    let j : Fin L := ⟨cut, hcut⟩
    have step (i : Fin 16) : (scores L r).insider w cut i =
        if i ∈ (w j).1.val then start r cut + ordinal (w j).1 i
        else (scores L r).insider w (cut + 1) i := (scores L r).insider_step w j i
    have gap (i) := (ih.1 i).1
    simp only [start_succ] at gap
    constructor
    · intro i
      rw [step]
      split
      next h =>
        have := ordinal_lt (w j).1 h
        have := gap i
        have := (ih.1 i).2
        omega
      next => exact ⟨by have := gap i; omega, (ih.1 i).2⟩
    · intro i i' heq
      simp only [step] at heq
      split at heq <;> split at heq
      next hi hi' => exact ordinal_injective _ hi hi' (Nat.add_left_cancel heq)
      next hi _ => have := ordinal_lt _ hi; have := gap i'; omega
      next _ hi' => have := ordinal_lt _ hi'; have := gap i; omega
      next => exact ih.2 heq

/-- Every outsider at the cutoff is in its low reserve or at an earlier outsider block. -/
theorem outsider_profile {L r : ℕ} (w : Schedule L r) {cut : ℕ} (hc : cut ≤ L) :
    (∀ o, (scores L r).outsider w cut o < start r cut) ∧
    Function.Injective ((scores L r).outsider w cut) := by
  induction cut with
  | zero =>
    constructor
    · intro o
      simp [Cutoff.outsider, Cutoff.scan, scores, start]
    · exact fun _ _ h ↦ Fin.ext h
  | succ cut ih =>
    let j : Fin L := ⟨cut, by omega⟩
    obtain ⟨gap, inj⟩ := ih (by omega)
    have step (o : Fin 48) : (scores L r).outsider w (cut + 1) o =
        if o ∈ (w j).2.val then start r cut + r + ordinal (w j).2 o
        else (scores L r).outsider w cut o := (scores L r).outsider_step w j o
    constructor
    · intro o
      rw [step, start_succ]
      split
      next h => have := ordinal_lt _ h; omega
      next => have := gap o; omega
    · intro o o' heq
      simp only [step] at heq
      split at heq <;> split at heq
      next ho ho' => exact ordinal_injective _ ho ho' (Nat.add_left_cancel heq)
      next => have := gap o'; omega
      next => have := gap o; omega
      next => exact inj heq

theorem perfect_separation {L r : ℕ} (w : Schedule L r) {cut : ℕ} (hc : cut ≤ L)
    (i : Fin 16) (o : Fin 48) :
    (scores L r).perfect w cut (.inr o) < (scores L r).perfect w cut (.inl i) :=
  ((outsider_profile w hc).1 o).trans_le ((insider_profile w hc).1 i).1

/-- The four bands of the bad panel, in increasing order, are ordinary outsiders,
marked insiders, marked outsiders, and ordinary insiders. -/
theorem bad_bands {L r : ℕ} (w : Schedule L r) (j : Fin L) :
    let B := (scores L r).bad w j
    let lo := start r j.val
    (∀ o ∉ (w j).2.val, B (.inr o) < lo) ∧
    (∀ i ∈ (w j).1.val, lo ≤ B (.inl i) ∧ B (.inl i) < lo + r) ∧
    (∀ o ∈ (w j).2.val, lo + r ≤ B (.inr o) ∧ B (.inr o) < lo + r + r) ∧
    (∀ i ∉ (w j).1.val, lo + r + r ≤ B (.inl i)) := by
  dsimp only
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro o ho
    simpa only [Cutoff.bad, Sum.elim_inr, Cutoff.outsider_step, ite_eq_right ho] using
      (outsider_profile w j.isLt.le).1 o
  · intro i hi
    have h := ordinal_lt _ hi
    simp only [Cutoff.bad, Sum.elim_inl, Cutoff.insider_step, ite_eq_left hi, scores]
    omega
  · intro o ho
    have h := ordinal_lt _ ho
    simp only [Cutoff.bad, Sum.elim_inr, Cutoff.outsider_step, ite_eq_left ho, scores]
    omega
  · intro i hi
    simpa only [Cutoff.bad, Sum.elim_inl, Cutoff.insider_step, ite_eq_right hi, start_succ] using
      ((insider_profile w j.isLt).1 i).1

/-- Exactly the unmarked insiders and the marked outsiders occupy the bad top 16. -/
def badWinners {L r : ℕ} (w : Schedule L r) (j : Fin L) : Finset Id :=
  ((w j).1.valᶜ).disjSum (w j).2.val

theorem bad_winners {L r : ℕ} (w : Schedule L r) (j : Fin L) :
    (badWinners w j).card = 16 ∧ (badWinners w j).toLeft.card = 16 - r ∧
    ∀ a ∈ badWinners w j, ∀ b ∉ badWinners w j, (scores L r).bad w j b < (scores L r).bad w j a := by
  obtain ⟨low, markedI, markedO, high⟩ := bad_bands w j
  have hr : r ≤ 16 := by
    rw [← marks_card (w j).1]
    simpa using (w j).1.val.card_le_univ
  constructor
  · simp [badWinners, card_compl, marks_card, hr]
  constructor
  · simp [badWinners, card_compl, marks_card]
  · rintro (i | o) ha (i' | o') hb <;> simp [badWinners] at ha hb
    · exact (markedI i' hb).2.trans_le (by have := high i ha; omega)
    · exact (low o' hb).trans_le (by have := high i ha; omega)
    · exact (markedI i' hb).2.trans_le (markedO o ha).1
    · exact (low o' hb).trans_le (by have := (markedO o ha).1; omega)


private theorem strict_panel (q : Oracle ℕ)
    (hi : Function.Injective (fun i ↦ q (.inl i))) (ho : Function.Injective (fun o ↦ q (.inr o)))
    (cross : ∀ i o, q (.inl i) ≠ q (.inr o)) : Function.Injective q := by
  rintro (i | o) (i' | o') h
  · exact congrArg Sum.inl (hi h)
  · exact False.elim (cross i o' h)
  · exact False.elim (cross i' o h.symm)
  · exact congrArg Sum.inr (ho h)

theorem perfect_distinct {L r : ℕ} (w : Schedule L r) {cut : ℕ} (hc : cut ≤ L) :
    Function.Injective ((scores L r).perfect w cut) :=
  strict_panel _ (insider_profile w hc).2 (outsider_profile w hc).2
    fun i o ↦ (perfect_separation w hc i o).ne'

theorem bad_distinct {L r : ℕ} (w : Schedule L r) (j : Fin L) :
    Function.Injective ((scores L r).bad w j) := by
  obtain ⟨low, markedI, markedO, high⟩ := bad_bands w j
  apply strict_panel _ (insider_profile w j.isLt.le).2 (outsider_profile w j.isLt).2
  intro i o
  by_cases hi : i ∈ (w j).1.val <;> by_cases ho : o ∈ (w j).2.val
  · exact ((markedI i hi).2.trans_le (markedO o ho).1).ne
  · exact ((low o ho).trans_le (markedI i hi).1).ne'
  · exact ((markedO o ho).2.trans_le (high i hi)).ne'
  · have := low o ho; have := high i hi; omega

/-- Every numerical reply in the bad family uses one of the allocated finite levels. -/
theorem bad_level_lt {L r : ℕ} (w : Schedule L r) (j : Fin L) (id : Id) :
    (scores L r).bad w j id < 64 + 2 * r * L := by
  have top : start r L + 16 = 64 + 2 * r * L := by simp [start, Nat.mul_comm L]; omega
  rw [← top]
  cases id with
  | inl i => exact ((insider_profile w j.isLt.le).1 i).2
  | inr o =>
    have h := (outsider_profile w j.isLt).1 o
    have hstart : start r (j.val + 1) ≤ start r L := Nat.add_le_add_left (Nat.mul_le_mul_right _ j.isLt) _
    exact h.trans_le (hstart.trans (Nat.le_add_right _ _))

end
end ProbeLimits.Neighbors
