module

public import GaugeFloors.PositiveFactorCompactness.ChannelBank
import Mathlib.Topology.Order.Compact
import Mathlib.Topology.Algebra.Monoid
import Mathlib.Topology.Instances.Real.Lemmas
import Mathlib.Tactic.FunProp
import Mathlib.Tactic.Linarith

/-! A positive channel floor is attained by a compact bank of rank-one summands. -/

@[expose] public section

open scoped BigOperators

namespace GaugeFloors

variable {n : Type*} [Fintype n]

private def floorBankSet (K : Matrix n n ℝ) (anchor : n) (t₀ : ℝ) :
    Set (ℝ × ChannelBank n) :=
  {x | t₀ ≤ x.1 ∧ RealizesChannelBank K anchor x.1 x.2}

private theorem floorBank_closed (K : Matrix n n ℝ) (anchor : n) (t₀ : ℝ) :
    IsClosed (floorBankSet K anchor t₀) := by
  let val (l i j : n) (x : ℝ × ChannelBank n) := x.2 l i j
  have hv (l i j : n) : Continuous (val l i j) := by unfold val; fun_prop
  let floor : Set (ℝ × ChannelBank n) := {x | t₀ ≤ x.1}
  let bounds : Set (ℝ × ChannelBank n) := ⋂ l, ⋂ i, ⋂ j, {x | x.1 ≤ val l i j x}
  let sums : Set (ℝ × ChannelBank n) := ⋂ i, ⋂ j, {x | ∑ l, val l i j x = K i j}
  let minors : Set (ℝ × ChannelBank n) := ⋂ l, ⋂ i, ⋂ j,
    {x | val l i j x * val l anchor anchor x = val l i anchor x * val l anchor j x}
  have hfloor : IsClosed floor := isClosed_le continuous_const continuous_fst
  have hb : IsClosed bounds :=
    isClosed_iInter fun l ↦ isClosed_iInter fun i ↦ isClosed_iInter fun j ↦
      isClosed_le continuous_fst (hv l i j)
  have hs : IsClosed sums :=
    isClosed_iInter fun i ↦ isClosed_iInter fun j ↦
      isClosed_eq (show Continuous (fun x : ℝ × ChannelBank n ↦ ∑ l, x.2 l i j) by fun_prop)
        continuous_const
  have hm : IsClosed minors :=
    isClosed_iInter fun l ↦ isClosed_iInter fun i ↦ isClosed_iInter fun j ↦
      isClosed_eq ((hv l i j).mul (hv l anchor anchor)) ((hv l i anchor).mul (hv l anchor j))
  have he : floorBankSet K anchor t₀ = floor ∩ (bounds ∩ (sums ∩ minors)) := by
    ext x
    simp [floorBankSet, floor, bounds, sums, minors, val, RealizesChannelBank]
  rw [he]
  exact hfloor.inter (hb.inter (hs.inter hm))

private theorem floorBank_compact (K : Matrix n n ℝ) (anchor : n) {t₀ : ℝ} (ht₀ : 0 ≤ t₀) :
    IsCompact (floorBankSet K anchor t₀) := by
  let box := Set.Icc t₀ (K anchor anchor)
  let bankBox : Set (ChannelBank n) := Set.pi Set.univ fun _ : n ↦ Set.pi Set.univ fun i : n ↦
    Set.pi Set.univ fun j : n ↦ Set.Icc t₀ (K i j)
  have hbox : IsCompact (box ×ˢ bankBox) :=
    isCompact_Icc.prod (isCompact_univ_pi fun _ ↦ isCompact_univ_pi fun _ ↦
      isCompact_univ_pi fun _ ↦ isCompact_Icc)
  apply hbox.of_isClosed_subset (floorBank_closed K anchor t₀)
  intro x hx
  obtain ⟨ht, hlo, hs, _⟩ := hx
  have hl (l i j : n) : x.2 l i j ≤ K i j := by
    rw [← hs i j]
    exact Finset.single_le_sum (f := fun k ↦ x.2 k i j)
      (fun k _ ↦ ht₀.trans (ht.trans (hlo k i j))) (Finset.mem_univ l)
  refine ⟨⟨ht, (hlo anchor anchor anchor).trans (hl anchor anchor anchor)⟩, ?_⟩
  intro l _ i _ j _
  exact ⟨ht.trans (hlo l i j), hl l i j⟩

/-- Starting from one positive channel floor, the greatest feasible floor has
actual positive exact factors. -/
theorem greatest_positive_floor (K : Matrix n n ℝ) (anchor : n)
    {t₀ : ℝ} (ht₀ : 0 < t₀) (hfeasible : FeasiblePositiveFloor K t₀) :
    ∃ t : ℝ, 0 < t ∧ IsGreatest {x | FeasiblePositiveFloor K x} t := by
  obtain ⟨B, hB⟩ := (positive_floor_iff_channel_bank K anchor ht₀).mp hfeasible
  have hmem : (t₀, B) ∈ floorBankSet K anchor t₀ := ⟨le_rfl, hB⟩
  obtain ⟨z, hz, hmax⟩ :=
    (floorBank_compact K anchor ht₀.le).exists_isMaxOn ⟨_, hmem⟩ continuous_fst.continuousOn
  have htz : t₀ ≤ z.1 := hz.1
  have hpos : 0 < z.1 := ht₀.trans_le htz
  refine ⟨z.1, hpos, (positive_floor_iff_channel_bank K anchor hpos).mpr ⟨z.2, hz.2⟩, ?_⟩
  intro y hy
  by_cases hy' : y ≤ t₀
  · exact hy'.trans htz
  · have hyp : 0 < y := ht₀.trans (lt_of_not_ge hy')
    obtain ⟨C, hC⟩ := (positive_floor_iff_channel_bank K anchor hyp).mp hy
    exact hmax (show (y, C) ∈ floorBankSet K anchor t₀ from ⟨le_of_not_ge hy', hC⟩)

end GaugeFloors
