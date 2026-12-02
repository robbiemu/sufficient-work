module

public import GradientSelection.Witness.Network.Jacobians
public import GradientSelection.Conditioned.Model
public import Mathlib.Order.Sum.Order

/-! The shared labeled panel has two groups of (k) candidates and two
validation points. Every input has a distinct private coordinate. -/

@[expose] public section

namespace GradientSelection.Witness.Network

abbrev Candidate (k : ℕ) := Fin k ⊕ₗ Fin k
abbrev Panel (k : ℕ) := Candidate k ⊕ Bool

variable {k : ℕ}

def candidateRow (i : Candidate k) : Panel k := .inl i

def groupCandidate (isH : Bool) (i : Fin k) : Candidate k :=
  if isH then Sum.inl i else Sum.inr i

def groupRow (isH : Bool) (i : Fin k) : Panel k := candidateRow (groupCandidate isH i)

def validationRow (second : Bool) : Panel k := .inr second

def panelKind : Panel k → RowKind
  | .inl (.inl _) => .H
  | .inl (.inr _) => .D
  | .inr false => .V₁
  | .inr true => .V₂

@[simp] theorem panelKind_groupRow (isH : Bool) (i : Fin k) :
    panelKind (groupRow isH i) = if isH then .H else .D := by cases isH <;> rfl

theorem groupCandidate_injective (isH : Bool) :
    Function.Injective (groupCandidate (k := k) isH) := by
  cases isH
  · exact Sum.inr_injective
  · exact Sum.inl_injective

def groupSet (k : ℕ) (isH : Bool) : Finset (Candidate k) :=
  Finset.univ.map ⟨groupCandidate isH, groupCandidate_injective isH⟩

@[simp] theorem groupSet_card (k : ℕ) (isH : Bool) : (groupSet k isH).card = k := by
  simp [groupSet]

@[simp] theorem mem_groupSet {isH : Bool} {j : Candidate k} :
    j ∈ groupSet k isH ↔ ∃ i : Fin k, groupCandidate isH i = j := by
  simp [groupSet]

theorem notMem_groupSet {isH : Bool} {j : Candidate k} :
    j ∉ groupSet k isH ↔ ∃ i : Fin k, groupCandidate (!isH) i = j := by
  rw [mem_groupSet]
  cases isH <;> cases j <;> simp [groupCandidate] <;> exact ⟨_, rfl⟩

theorem groupSet_disjoint (k : ℕ) : Disjoint (groupSet k true) (groupSet k false) := by
  exact Finset.disjoint_left.mpr (fun _ hi ↦ notMem_groupSet.mpr (mem_groupSet.mp hi))

theorem groupSet_compl (k : ℕ) : (groupSet k true)ᶜ = groupSet k false := by
  ext j
  exact Finset.mem_compl.trans (notMem_groupSet.trans mem_groupSet.symm)

theorem panel_card (k : ℕ) : Fintype.card (Panel k) = 2*k + 2 := by
  change Fintype.card ((Fin k ⊕ Fin k) ⊕ Bool) = _
  simp [two_mul]

theorem panel_kind_balance (k : ℕ) :
    (Finset.univ.filter (fun i : Panel k => panelKind i = .H)).card =
      (Finset.univ.filter (fun i : Panel k => panelKind i = .D)).card := by
  have h (b : Bool) :
      Finset.univ.filter (fun j : Panel k => panelKind j = (if b then .H else .D)) =
        Finset.univ.map ⟨groupRow b, Sum.inl_injective.comp (groupCandidate_injective b)⟩ := by
    ext j
    simp only [Finset.mem_filter, Finset.mem_map, Finset.mem_univ, true_and]
    change _ ↔ ∃ i : Fin k, groupRow b i = j
    rcases j with (h | d) | v
    · cases b <;> simp [panelKind, groupRow, candidateRow, groupCandidate]
      rintro i ⟨⟩
    · cases b <;> simp [panelKind, groupRow, candidateRow, groupCandidate]
      rintro i ⟨⟩
    · cases b <;> cases v <;> simp [panelKind, groupRow, candidateRow]
  have hc (b : Bool) :
      (Finset.univ.filter (fun j : Panel k => panelKind j = (if b then .H else .D))).card = k := by
    rw [h, Finset.card_map, Finset.card_univ, Fintype.card_fin]
  exact (hc true).trans (hc false).symm

end GradientSelection.Witness.Network
