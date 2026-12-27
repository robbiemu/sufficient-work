module

public import CalibrationInformation.Normal.Lower.Early.Products
public import CalibrationInformation.Normal.Lower.Early.SeedDigits

/-! Opposite inputs on a high-drive pair cancel on every repeated row. Their
weights on the special row add, while the extra fields supply the fine digits.
This gives four independent exact squares in columns zero through three. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower.Early

open Finset

private abbrev pairIndex := finProdFinEquiv (m := 256) (n := 2)

private def pairDrive (k : Fin 256 → SmallLetter) (p : Fin 512) : ℤ :=
  let ib := pairIndex.symm p
  if ib.2 = 0 then smallValue (k ib.1) else -(smallValue (k ib.1) : ℤ)

private theorem pair_entry (k : Fin 256 → SmallLetter) (i : Fin 256) (b : Fin 2) :
    pairDrive k (pairIndex (i,b)) = if b = 0 then (smallValue (k i) : ℤ) else -(smallValue (k i) : ℤ) := by
  simp [pairDrive]

private theorem pair_sum (k : Fin 256 → SmallLetter) : (∑ p, pairDrive k p) = 0 := by
  rw [← pairIndex.sum_comp (pairDrive k), Fintype.sum_prod_type]
  apply sum_eq_zero
  intro i _
  rw [Fin.sum_univ_two, pair_entry k i 0, pair_entry k i 1]
  simp

private theorem pair_special (k : Fin 256 → SmallLetter) :
    (∑ p, specialWeight p * pairDrive k p) = 1052672*(∑ i, (smallValue (k i) : ℤ)) := by
  have weight : ∀ (i : Fin 256) (b : Fin 2), specialWeight (pairIndex (i,b)) =
      if b = 0 then 528384 else -524288 := by decide +kernel
  rw [← pairIndex.sum_comp (fun p ↦ specialWeight p * pairDrive k p), Fintype.sum_prod_type, mul_sum]
  apply sum_congr rfl
  intro i _
  rw [Fin.sum_univ_two, pair_entry k i 0, pair_entry k i 1, weight i 0, weight i 1]
  norm_num
  ring

/-- The first four entries have net weight 8 on the variable and −8 on
the base, in physical source units. Four more pairs carry the other digits. -/
private def fineLetters (d : Fin 5 → Fin 128) : Fin 16 → SmallLetter :=
  ![(d 0).succ, (d 0).succ, 1, 1, (d 1).succ, 1, (d 2).succ, 1,
    (d 3).succ, 1, (d 4).succ, 1, 0, 0, 0, 0]

private theorem fine_special (d : Fin 5 → Fin 128) :
    (∑ p : Fin 16, (offsetWeight p.val/8)*(smallValue (fineLetters d p) : ℤ)) = fineValue d := by
  have base : smallValue 1 = 128 := by decide
  norm_num [Fin.sum_univ_succ, fineLetters, offsetWeight, fineValue, base]
  ring

private def rootInputs (k : Fin 256 → SmallLetter) (d : Fin 5 → Fin 128) : Inputs where
  bias _ := 0
  drive := pairDrive k
  extra p := smallValue (fineLetters d p)

private theorem small_cells : ∀ (j : Fin 4) (d : SmallLetter),
    let s := scaleClass (earlyCol (j.castAdd 9))
    InCell s 0 (2*(smallValue d : ℤ)) ∧ InCell s 0 (2*(-(smallValue d : ℤ))) := by
  decide +kernel

private theorem root_valid (j : Fin 4) (k : Fin 256 → SmallLetter) (d : Fin 5 → Fin 128) :
    (rootInputs k d).Valid (j.castAdd 9) := by
  refine ⟨fun _ ↦ by simpa [rootInputs] using cell_zero (scaleClass (earlyCol (j.castAdd 9))),
    ?_, fun p ↦ (small_cells j (fineLetters d p)).1⟩
  intro p
  obtain ⟨⟨i,b⟩,rfl⟩ := pairIndex.surjective p
  simp only [rootInputs, pair_entry]
  split
  · exact (small_cells j (k i)).1
  · exact (small_cells j (k i)).2

theorem root_column (t : Bool) (d : LowDigits) (j : Fin 4) (v : Fin (2^36)) :
    ∃ x : Inputs, x.Valid (j.castAdd 9) ∧ ticks t d (j.castAdd 9) x = (v.val : ℤ)^2 := by
  obtain ⟨k, b, h⟩ := root_digits v
  have hr : 1052672*(∑ i, (smallValue (k i) : ℤ)) + fineValue b = v.val := by exact_mod_cast h
  refine ⟨rootInputs k b, root_valid j k b, ?_⟩
  simp [ticks, regularTarget, specialTarget, rootInputs, pair_sum, pair_special, fine_special, hr]

theorem four_square_seed (t : Bool) (d : LowDigits) (v : Fin (2^72)) :
    ∃ x : Fin 4 → Inputs, (∀ j, (x j).Valid (j.castAdd 9)) ∧
      (∑ j, ticks t d (j.castAdd 9) (x j)) = v.val := by
  obtain ⟨r, hs⟩ := seed_roots v
  choose x hx hc using fun j ↦ root_column t d j (r j)
  refine ⟨x, hx, ?_⟩
  simp only [hc]
  exact_mod_cast hs

end CalibrationInformation.Normal.Lower.Early
