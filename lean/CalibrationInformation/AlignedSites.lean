module

public import CalibrationInformation.GainWords
public import CalibrationInformation.Table

/-! Distinct labelled gain vectors may support different numbers of aligned baseline
sites. Count their disjoint union before multiplying the two independent tasks. -/

@[expose] public section

namespace CalibrationInformation

open GainWords

structure AlignedSites (shifts ordinary other : ℕ) where
  count : Word shifts ordinary other → ℕ
  baseStart : Word shifts ordinary other → ℚ
  gainStart : ℚ
  baseStep : ℚ
  gainStep : ℚ
  baseStep_ne : baseStep ≠ 0
  gainStep_ne : gainStep ≠ 0

namespace AlignedSites

variable {shifts ordinary other : ℕ}

abbrev Input (f : AlignedSites shifts ordinary other) := (w : Word shifts ordinary other) × Fin (f.count w)

def data (f : AlignedSites shifts ordinary other) (x : f.Input) : ℚ × (Fin (other + 1) → ℚ) :=
  (f.baseStart x.1 + f.baseStep * x.2.val,
   fun i ↦ f.gainStart + f.gainStep * (vector x.1 i : ℚ))

theorem data_injective (f : AlignedSites shifts ordinary other) : Function.Injective f.data := by
  rintro ⟨x, u⟩ ⟨y, v⟩ h
  have hword : x = y := by
    apply vector_injective
    funext i
    have hgain := congrFun (congrArg Prod.snd h) i
    change f.gainStart + f.gainStep * (vector x i : ℚ) =
      f.gainStart + f.gainStep * (vector y i : ℚ) at hgain
    exact_mod_cast mul_left_cancel₀ f.gainStep_ne (add_left_cancel hgain)
  subst y
  have hbase := congrArg Prod.fst h
  change f.baseStart x + f.baseStep * u.val = f.baseStart x + f.baseStep * v.val at hbase
  have hsite : u = v := Fin.ext (by
    exact_mod_cast mul_left_cancel₀ f.baseStep_ne (add_left_cancel hbase))
  subst v
  rfl

theorem card_inputs (f : AlignedSites shifts ordinary other) :
    Fintype.card f.Input = ∑ w, f.count w := by simp [Input, Fintype.card_sigma]

/-- The first task supplies a first-loss baseline and gains, the independent second
task a second-loss baseline and prices. The labels have the same meaning on both tasks. -/
def paired (f g : AlignedSites shifts ordinary other) (x : f.Input × g.Input) :
    Table (Fin (other + 1)) :=
  Table.ofGainPrice (f.data x.1).1 (g.data x.2).1 (f.data x.1).2 (g.data x.2).2

theorem paired_injective (f g : AlignedSites shifts ordinary other) : Function.Injective (f.paired g) := by
  intro x y h
  have hb := congrArg (fun d : Table (Fin (other + 1)) ↦ ofLex d.base) h
  have hc (i : Fin (other + 1)) := congrArg (fun d : Table (Fin (other + 1)) ↦ ofLex (d.change i)) h
  apply Prod.ext
  · apply f.data_injective
    exact Prod.ext (congrArg (fun p : ℚ × ℚ ↦ p.2) hb)
      (funext fun i ↦ neg_inj.mp (congrArg (fun p : ℚ × ℚ ↦ p.2) (hc i)))
  · apply g.data_injective
    exact Prod.ext (congrArg (fun p : ℚ × ℚ ↦ p.1) hb)
      (funext fun i ↦ congrArg (fun p : ℚ × ℚ ↦ p.1) (hc i))

end AlignedSites

end CalibrationInformation
