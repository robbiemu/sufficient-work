module

public import CalibrationInformation.Normal.Lower.CountPaths.Join
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Averaging is over the entire labelled word space. Each word may have its
own starting loss and its own number of sites. The switch to a /7 baseline
subtracts a known constant at a fixed gain vector. -/

@[expose] public section

noncomputable section

namespace CalibrationInformation.Normal.Lower

open Finset

namespace Paths

variable {t : Bool} (p : Paths t)

/-- Keep the averaging algebra independent of the very large word space. -/
private theorem count_average {ι : Type} [Fintype ι] (delta : ι → ℤ) (n : ι → ℕ)
    (mean : (Fintype.card ι : ℚ)*(7282*(52*76)*2^88) ≤ ∑ w, (delta w : ℚ))
    (cover : ∀ w, delta w + 256 * span ≤ 256 * (n w : ℤ)) :
    Fintype.card ι * NormalBankCount.meanSites ≤ ∑ w, n w := by
  have hmean : (Fintype.card ι : ℤ)*(7282*(52*76)*2^88) ≤ ∑ w, delta w := by
    rw [← Int.cast_sum] at mean
    exact_mod_cast mean
  have hs := sum_le_sum (s := univ) (fun w _ ↦ cover w)
  rw [sum_add_distrib, sum_const, card_univ, nsmul_eq_mul, ← mul_sum] at hs
  have wid : (7282:ℤ)*(52*76)*2^88 + 256 * span = 256 * NormalBankCount.meanSites :=
    by decide +kernel
  have hcount : (Fintype.card ι : ℤ) * NormalBankCount.meanSites ≤ ∑ w, (n w : ℤ) := by
    apply le_of_mul_le_mul_left _ (by norm_num : (0:ℤ) < 256)
    rw [mul_left_comm,← wid,mul_add]
    exact le_trans (add_le_add_left hmean _) hs
  exact_mod_cast hcount

private theorem count_family {a b c : ℕ} (delta : GainWords.Word a b c → ℤ)
    (n : GainWords.Word a b c → ℕ)
    (mean : (Fintype.card (GainWords.Word a b c) : ℚ) * (7282*(52*76)*2^88) ≤
      ∑ w, (delta w : ℚ))
    (cover : ∀ w, delta w + 256 * span ≤ 256 * (n w : ℤ)) :
    a * (c+1) * b^c * NormalBankCount.meanSites ≤ ∑ w, n w := by
  have h := count_average delta n mean cover
  rwa [GainWords.card_words] at h

theorem total : NormalBankCount.singleTaskCount ≤ ∑ w, p.count w := by
  have h (w : Word) : p.start w 512 - p.start w 0 + 256 * span ≤ 256 * (p.count w : ℤ) := by
    have le : p.travel w 512 + span ≤ ((p.travel w 512 + span).toNat : ℤ) := by omega
    rw [← p.travel_exact w 512,← mul_add]
    exact mul_le_mul_of_nonneg_left le (by norm_num)
  exact count_family (fun w ↦ p.start w 512 - p.start w 0) p.count p.mean h

abbrev Site := Σ w : Word, Fin (p.count w)

def state (x : p.Site) : Snapshot :=
  (p.start x.1 0 + 256*(x.2.val : ℤ) - ∑ i, labelledGain t x.1 i, labelledGain t x.1)

private theorem label_inj {α : Type} (n : α → ℕ) (s : α → ℤ)
    (g : α → Tile → ℤ) (hinj : Function.Injective g) :
    Function.Injective fun x : Σ i, Fin (n i) ↦
      (s x.1 + 256*(x.2.val : ℤ) - ∑ i, g x.1 i, g x.1) := by
  rintro ⟨w,i⟩ ⟨v,j⟩ eq
  have h : g w = g v := congrArg Prod.snd eq
  obtain rfl := hinj h
  have hb := congrArg Prod.fst eq
  simp only [sub_left_inj, add_right_inj] at hb
  have hi : i = j := Fin.ext (by omega)
  rw [hi]

theorem state_injective : Function.Injective p.state :=
  label_inj p.count (fun w ↦ p.start w 0) (labelledGain t) (labelledGain_injective t)

theorem realized (a : p.Site) :
    ∃ x, Consistent t x ∧ snapshot t x = p.state a := by
  obtain ⟨x,hc,hg,hb⟩ := p.attain a.1 a.2
  refine ⟨x,hc,Prod.ext ?_ hg⟩
  change (∑ i, tileLoss true t x i) =
    p.start a.1 0 + 256 * a.2.val - ∑ i, labelledGain t a.1 i
  rw [← hg,← hb]
  simp only [gain,baseline,sum_sub_distrib,sub_sub_cancel]

end Paths

private theorem realized_sites {α : Type} [Fintype α] (n : α → ℕ)
    (f : (Σ i, Fin (n i)) → Snapshot) (hf : Function.Injective f)
    (bound : NormalBankCount.singleTaskCount ≤ ∑ w, n w) (t : Bool)
    (realized : ∀ a, ∃ x, Consistent t x ∧ snapshot t x = f a) : Many t := by
  classical
  refine ⟨univ.image f,?_,?_⟩
  · rw [card_image_of_injective _ hf,card_univ,Fintype.card_sigma]
    simpa only [Fintype.card_fin] using bound
  · intro d hd
    obtain ⟨x,_,rfl⟩ := mem_image.mp hd
    exact realized x

theorem many_of_paths (t : Bool) (p : Paths t) : Many t :=
  realized_sites p.count p.state p.state_injective p.total t p.realized

end CalibrationInformation.Normal.Lower
