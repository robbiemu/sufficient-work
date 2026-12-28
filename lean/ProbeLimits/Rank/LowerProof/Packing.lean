module

public import ProbeLimits.Rank.Census
public import ProbeLimits.Rank.LowerProof.Digits

/-! Evaluating the bivariate product at powers of two turns the five
coefficients into digits of a single natural number. The score of a
`t`-element subset is at most `7 * t`. At each of the five requested table
entries this makes `68 * t + s` unique. -/

@[expose] public section

namespace ProbeLimits.Rank.LowerProof

open Finset

def radix : ℕ := 2 ^ 65

def place (t s : ℕ) : ℕ := 68 * t + s

def factor (j : Fin 8) : ℕ := 1 + (1 <<< (65 * (68 + j.val)))

def packed (n : Fin 8 → ℕ) : ℕ := ∏ j, factor j ^ (8 - n j)

def readDigit (p : ℕ) (l : Fin 5) : ℕ :=
  (p >>> (65 * place (markClass l).size (markClass l).score)) % radix

private theorem place_iff_eligible (marks : Finset Row) (l : Fin 5) :
    place marks.card (binSum marks) = place (markClass l).size (markClass l).score ↔
      Eligible marks (markClass l) := by
  have hscore : binSum marks ≤ 7 * marks.card := by
    calc
      binSum marks ≤ ∑ _i ∈ marks, 7 := sum_le_sum fun i _ ↦ Nat.le_of_lt_succ (bin i).isLt
      _ = _ := by simp [Nat.mul_comm]
  have hbounds : ∀ line : Fin 5, (markClass line).score < 68 ∧
      7 * ((markClass line).size - 1) < 68 + (markClass line).score := by decide +kernel
  obtain ⟨hs, ht⟩ := hbounds l
  unfold place Eligible
  constructor
  · intro h
    have hsize : marks.card = (markClass l).size := by omega
    exact ⟨hsize, by omega⟩
  · rintro ⟨h, k⟩
    rw [h, k]

private theorem packed_expansion (probes : Finset Row) :
    packed (histogram probes) =
      ∑ marks ∈ probesᶜ.powerset, radix ^ place marks.card (binSum marks) := by
  have hrows : packed (histogram probes) = ∏ i ∈ probesᶜ, factor (bin i) := by
    unfold packed
    rw [← prod_fiberwise' probesᶜ bin factor]
    apply prod_congr rfl
    intro j _
    rw [prod_const]
    exact congrArg (factor j ^ ·) (histogram_compl probes j).symm
  have hfactor (j : Fin 8) : factor j = 1 + radix ^ (68 + j.val) := by
    simp only [factor, Nat.one_shiftLeft, radix, pow_mul]
  rw [hrows]
  simp_rw [hfactor]
  rw [prod_one_add]
  apply sum_congr rfl
  intro marks _
  rw [prod_pow_eq_pow_sum]
  simp [place, binSum, sum_add_distrib, Nat.mul_comm]

private theorem readDigit_histogram (probes : Finset Row) (l : Fin 5) :
    readDigit (packed (histogram probes)) l =
      coefficient (histogramPolynomial (histogram probes)) (markClass l) := by
  have hsize : probesᶜ.card ≤ 64 := by simpa only [Fintype.card_fin] using probesᶜ.card_le_univ
  have hcard : probesᶜ.powerset.card < radix := by
    rw [card_powerset]
    exact (Nat.pow_le_pow_right (by decide : 0 < 2) hsize).trans_lt (by decide +kernel)
  have hplace : ∀ line : Fin 5, 0 < place (markClass line).size (markClass line).score := by
    decide +kernel
  rw [coefficient_eq_missed, packed_expansion, readDigit, Nat.shiftRight_eq_div_pow,
    pow_mul, ← radix, digit_sum_powers _ _ (by decide : 0 < radix) hcard (hplace l)]
  congr 1
  exact filter_congr (fun marks _ ↦ place_iff_eligible marks l)

/-- Choosing the requested number of rows in each disjoint bin realizes
every bounded count vector. -/
private theorem exists_histogram (n : Fin 8 → ℕ) (hn : ∀ j, n j ≤ 8) :
    ∃ probes, histogram probes = n := by
  have hex (j : Fin 8) : ∃ s ⊆ univ.filter (fun i : Row ↦ bin i = j), s.card = n j := by
    apply exists_subset_card_eq
    change n j ≤ histogram univ j
    simpa only [histogram_full] using hn j
  choose selected hsub hcard using hex
  refine ⟨univ.biUnion selected, funext fun j ↦ ?_⟩
  have hf : (univ.biUnion selected).filter (fun i ↦ bin i = j) = selected j := by
    ext i
    simp only [mem_filter, mem_biUnion, mem_univ, true_and]
    constructor
    · rintro ⟨⟨k, hk⟩, hj⟩
      have hbin := (mem_filter.mp (hsub k hk)).2
      rwa [← hbin, hj] at hk
    · intro hi
      exact ⟨⟨j, hi⟩, (mem_filter.mp (hsub j hi)).2⟩
  exact (congrArg Finset.card hf).trans (hcard j)

/-- The extracted digit is exactly the coefficient in the original census. -/
theorem readDigit_eq (n : Fin 8 → ℕ) (hn : ∀ j, n j ≤ 8) (l : Fin 5) :
    readDigit (packed n) l = coefficient (histogramPolynomial n) (markClass l) := by
  obtain ⟨probes, rfl⟩ := exists_histogram n hn
  exact readDigit_histogram probes l

/-- The five zero-probe counts in the original table. -/
theorem class_counts (l : Fin 5) :
    coefficient (histogramPolynomial (fun _ ↦ 0)) (markClass l) = (markClass l).count := by
  rw [← readDigit_eq _ (fun _ ↦ Nat.zero_le _)]
  have h : ∀ line : Fin 5, readDigit (packed (fun _ ↦ 0)) line = (markClass line).count := by
    decide +kernel
  exact h l

end ProbeLimits.Rank.LowerProof
