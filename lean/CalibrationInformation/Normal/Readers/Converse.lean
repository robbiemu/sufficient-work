module

public import CalibrationInformation.Normal.Readers.Sources

/-! The converse intersects finitely many correctness events and then fixes
one tape. Only packets used by the finite subfamily have to be counted. -/

@[expose] public section

noncomputable section

namespace CalibrationInformation.Normal

open Finset

namespace Service

open Filter NormalBankCount

variable {Ω : Type*} {ι : Type} [Fintype ι] {k : ℕ} {s : Service}

private theorem tagged_cap (put : ι → List Bool) (tag : ι → s.Tag)
    (inj : Function.Injective fun i ↦ (put i,tag i)) (cap : ∀ i, (put i).length ≤ k)
    (free : InformationTheory.IsPrefixFree (Set.range put)) :
    Fintype.card ι ≤ 2^k * Fintype.card s.Tag := by
  classical
  let word (i : ι) : Set.range put := ⟨put i,i,rfl⟩
  have ht : Function.Injective fun i ↦ (word i,tag i) := by
    intro i j h
    exact inj (congrArg (fun p : Set.range put × s.Tag ↦ (p.1.val,p.2)) h)
  have hl (p : Set.range put) : p.val.length ≤ k := by
    obtain ⟨i,hi⟩ := p.property
    exact hi ▸ cap i
  have hp : InformationTheory.IsPrefixFree (Set.range (Subtype.val : Set.range put → List Bool)) :=
    by rwa [Subtype.range_val]
  have bound := card_le_of_prefixFree_cap k Subtype.val Subtype.val_injective hl hp
  have total := Fintype.card_le_of_injective _ ht
  rw [Fintype.card_prod] at total
  exact total.trans (Nat.mul_le_mul_right _ bound)

theorem zeroError_cap {good : Filter Ω} [good.NeBot] (h : s.ZeroError k good)
    (sep : Separated) (pick : ι → Input) (distinct : Function.Injective (record ∘ pick)) :
    Fintype.card ι ≤ 2^k * Fintype.card s.Tag := by
  obtain ⟨qs,split⟩ := s.finite_queries sep pick distinct
  obtain ⟨put,read,ok,cap,free⟩ := h
  have hc : ∀ᶠ ω in good, ∀ i, ∀ q ∈ qs,
      s.Allows (record (pick i)) q (read ω (put ω (pick i)) q) :=
    eventually_all.mpr fun i ↦ (eventually_all_finset qs).mpr fun q _ ↦ ok _ q
  have hl : ∀ᶠ ω in good, ∀ i, (put ω (pick i)).length ≤ k :=
    eventually_all.mpr fun _ ↦ cap _
  obtain ⟨ω,hw,hcap,hfree⟩ := (hc.and (hl.and free)).exists
  apply tagged_cap (s := s) (put ω ∘ pick) (fun i ↦ s.tag (record (pick i))) _ hcap
  · rintro _ ⟨x,rfl⟩ _ ⟨y,rfl⟩ hp
    exact hfree _ ⟨pick x,rfl⟩ _ ⟨pick y,rfl⟩ hp
  intro x y eq
  have he : put ω (pick x) = put ω (pick y) := congrArg Prod.fst eq
  by_contra ne
  obtain ⟨q,hq,fail⟩ := split x y ne (congrArg Prod.snd eq)
  have hy := hw y q hq
  rw [← he] at hy
  exact fail _ ⟨hw x q hq,hy⟩

private theorem length_bound {labels n : ℕ}
    (large : labels * 2^n < singleTaskCount^2) (cap : singleTaskCount^2 ≤ 2^k * labels) :
    n+1 ≤ k := by
  by_contra! short
  have h := Nat.pow_le_pow_right (n := 2) (i := k) (j := n) (by decide) (Nat.le_of_lt_succ short)
  rw [Nat.mul_comm (2^k) labels] at cap
  exact large.not_ge (cap.trans (Nat.mul_le_mul_left labels h))

theorem zeroError_lower {good : Filter Ω} [good.NeBot] (h : s.ZeroError k good)
    (sep : Separated) (many : ∀ t, Many t) : s.bits ≤ k := by
  obtain ⟨ι,inst,pick,big,distinct⟩ := large_family many
  have cap := big.trans (zeroError_cap h sep pick distinct)
  have labelled : 1 * 2^15927 < singleTaskCount^2 := by
    rw [one_mul]
    exact count_comparisons.1
  cases s with
  | losses | priced =>
    change singleTaskCount^2 ≤ 2^k * Fintype.card Unit at cap
    rw [Fintype.card_unit] at cap
    exact length_bound labelled cap
  | value =>
    change singleTaskCount^2 ≤ 2^k * Fintype.card (Equiv.Perm Tile) at cap
    rw [Fintype.card_perm,Fintype.card_fin] at cap
    exact length_bound count_comparisons.2.2.1 cap

end Service

end CalibrationInformation.Normal
