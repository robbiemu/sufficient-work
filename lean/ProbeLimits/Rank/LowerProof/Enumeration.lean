module

public import ProbeLimits.Rank.LowerProof.Packing
import Mathlib.Algebra.BigOperators.Fin

/-! To check a histogram, multiply one factor for every unprobed row in
each bin and read its five digits. The recursion tries each possible probe
count up to the remaining budget. The last count is forced. -/

@[expose] public section

namespace ProbeLimits.Rank.LowerProof

def packedMass (p : ℕ) : ℕ :=
  let w (l : Fin 5) := (markClass l).weight * readDigit p l
  w 0 + w 1 + w 2 + w 3 + w 4

theorem packedMass_eq (n : Fin 8 → ℕ) (hn : ∀ j, n j ≤ 8) :
    packedMass (packed n) =
      ∑ l, (markClass l).weight * coefficient (histogramPolynomial n) (markClass l) := by
  rw [Fin.sum_univ_five]
  simp only [packedMass, readDigit_eq n hn]

def accepted (p : ℕ) : Bool := decide (231449819300 ≤ packedMass p)

def checkBins : List (Fin 8) → ℕ → ℕ → Bool
  | [], remaining, p => decide (remaining ≠ 0) || accepted p
  | [j], remaining, p => decide (8 < remaining) || accepted (p * factor j ^ (8 - remaining))
  | j :: k :: js, remaining, p =>
    (List.range (min 8 remaining + 1)).all fun m ↦
      checkBins (k :: js) (remaining - m) (p * factor j ^ (8 - m))

/-- Every feasible tail histogram supplies a branch of the recursion. -/
theorem checkBins_sound (bins : List (Fin 8)) (remaining p : ℕ)
    (n : Fin 8 → ℕ) (hn : ∀ j, n j ≤ 8) (hs : (bins.map n).sum = remaining)
    (h : checkBins bins remaining p = true) :
    accepted (p * (bins.map (fun j ↦ factor j ^ (8 - n j))).prod) = true := by
  induction bins generalizing remaining p with
  | nil =>
    simp only [List.map_nil, List.sum_nil] at hs
    subst remaining
    simpa only [checkBins, ne_eq, not_true_eq_false, decide_false, Bool.false_or,
      List.map_nil, List.prod_nil, Nat.mul_one] using h
  | cons j js ih =>
    cases js with
    | nil =>
      simp only [List.map_cons, List.map_nil, List.sum_cons, List.sum_nil, Nat.add_zero] at hs
      subst remaining
      simpa [checkBins, Nat.not_lt.mpr (hn j)] using h
    | cons k ks =>
      rw [checkBins, List.all_eq_true] at h
      have hsplit : n j + ((k :: ks).map n).sum = remaining := hs
      have hm : n j ∈ List.range (min 8 remaining + 1) := by
        rw [List.mem_range]
        have := hn j
        omega
      have htail := ih (remaining - n j) (p * factor j ^ (8 - n j)) (by omega) (h _ hm)
      simpa only [List.map_cons, List.prod_cons, Nat.mul_assoc] using htail

/-- Splitting on the first three bins lets the kernel release its temporary
big integers after checking each slice of the finite census. -/
def checkSlice (a b c : Fin 9) : Bool :=
  let used := a.val + b.val + c.val
  decide (13 < used) ||
    checkBins [3, 4, 5, 6, 7] (13 - used)
      (factor 0 ^ (8 - a.val) * factor 1 ^ (8 - b.val) * factor 2 ^ (8 - c.val))

theorem checkSlices_sound (h : ∀ a b c, checkSlice a b c = true)
    (n : Fin 8 → ℕ) (hn : ∀ j, n j ≤ 8) (hs : ∑ j, n j = 13) :
    231449819300 ≤ packedMass (packed n) := by
  rw [Fin.sum_univ_eight] at hs
  have hle : ¬ 13 < n 0 + n 1 + n 2 := by omega
  have hslice := h ⟨n 0, Nat.lt_succ_of_le (hn 0)⟩
    ⟨n 1, Nat.lt_succ_of_le (hn 1)⟩ ⟨n 2, Nat.lt_succ_of_le (hn 2)⟩
  simp only [checkSlice, hle, decide_false, Bool.false_or] at hslice
  have hrest : (([3, 4, 5, 6, 7] : List (Fin 8)).map n).sum = 13 - (n 0 + n 1 + n 2) := by
    simp only [List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]
    omega
  have hcheck := checkBins_sound _ _ _ n hn hrest hslice
  simpa only [accepted, decide_eq_true_eq, packed, Fin.prod_univ_eight, List.map_cons,
    List.map_nil, List.prod_cons, List.prod_nil, Nat.mul_one, Nat.mul_assoc] using hcheck

end ProbeLimits.Rank.LowerProof
