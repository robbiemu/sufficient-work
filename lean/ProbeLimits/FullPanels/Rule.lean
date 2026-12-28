module

public import ProbeLimits.FullPanels.Orders
public import ProbeLimits.FullPanels.Padding

/-! The diagnostic game in arbitrary finite Euclidean coordinates, with the given
readout projection and public tie priority. IDs need not be in readout order. -/

@[expose] public section

noncomputable section

namespace ProbeLimits.FullPanels

open Finset Neighbors MeasureTheory

variable {ι κ : Type*} [Fintype ι] [Fintype κ]

def project (readout : κ ↪ ι) (x : EuclideanSpace ℝ ι) : EuclideanSpace ℝ κ :=
  WithLp.toLp 2 (fun j ↦ x (readout j))

structure Observations (ι κ : Type*) [Fintype ι] [Fintype κ] where
  q : EuclideanSpace ℝ ι
  heads : Id → EuclideanSpace ℝ κ
  lengths : Id → ℝ
  priority : Ranking 16 48

structure Panel (ι : Type*) [Fintype ι] where
  q : EuclideanSpace ℝ ι
  rows : Oracle (EuclideanSpace ℝ ι)
  priority : Ranking 16 48

def Panel.observations (p : Panel ι) (readout : κ ↪ ι) : Observations ι κ :=
  ⟨p.q, fun i ↦ project readout (p.rows i), fun i ↦ ‖p.rows i‖, p.priority⟩

def Panel.fullRank (p : Panel ι) : Ranking 16 48 :=
  orderBy p.priority (fun i ↦ cosine p.q (p.rows i))

def Observations.readoutRank (obs : Observations ι κ) (readout : κ ↪ ι) : Ranking 16 48 :=
  orderBy obs.priority (fun i ↦ cosine (project readout obs.q) (obs.heads i))

def Panel.winners (p : Panel ι) : Finset Id := fullTop p.fullRank

def Panel.selected (p : Panel ι) (readout : κ ↪ ι) : Finset Id :=
  fullTop ((p.observations readout).readoutRank readout)

/-- The nonzero cosine denominators throughout the ranking. -/
def Panel.Valid (p : Panel ι) (readout : κ ↪ ι) : Prop :=
  p.q ≠ 0 ∧ project readout p.q ≠ 0 ∧ ∀ i, p.rows i ≠ 0 ∧ project readout (p.rows i) ≠ 0

inductive Target | recall | exactSet | direction
  deriving DecidableEq

def Target.cap : Target → ℕ
  | .recall => 31
  | .exactSet | .direction => 62

/-- Both centered directions must exist for the direction comparison. -/
def Target.Domain (t : Target) (readout : κ ↪ ι) (p : Panel ι) : Prop :=
  p.Valid readout ∧ (t = .direction →
    center (p.selected readout) p.rows ≠ 0 ∧ center p.winners p.rows ≠ 0)

def Target.Passes (t : Target) (readout : κ ↪ ι) (p : Panel ι) : Prop := match t with
  | .recall => 12 ≤ (p.winners ∩ p.selected readout).card
  | .exactSet => p.winners = p.selected readout
  | .direction => 4/5 ≤ cosine (center (p.selected readout) p.rows) (center p.winners p.rows)

abbrev RuleOn (Ω ι κ : Type*) [Fintype ι] [Fintype κ] :=
  Ω → Observations ι κ → Policy (EuclideanSpace ℝ ι)

def approvals {Ω : Type*} (readout : κ ↪ ι) (rule : RuleOn Ω ι κ) (p : Panel ι) : Set Ω :=
  {seed | (view (rule seed (p.observations readout)) p.rows).approve = true}

structure ConditionsOn {Ω : Type*} [MeasurableSpace Ω] (readout : κ ↪ ι) (μ : Measure Ω)
    (rule : RuleOn Ω ι κ) (t : Target) (b : ℕ) : Prop where
  capped : ∀ p, t.Domain readout p → ∀ seed,
    (queried (rule seed (p.observations readout)) p.rows).card ≤ b
  measurable : ∀ p, t.Domain readout p → MeasurableSet (approvals readout rule p)
  perfect : ∀ p, t.Domain readout p → p.winners = p.selected readout → μ.real (approvals readout rule p) = 1

structure MeetsOn {Ω : Type*} [MeasurableSpace Ω] (readout : κ ↪ ι) (μ : Measure Ω)
    (rule : RuleOn Ω ι κ) (t : Target) (b : ℕ) : Prop extends ConditionsOn readout μ rule t b where
  safe : ∀ p, t.Domain readout p → ¬t.Passes readout p → μ.real (approvals readout rule p) ≤ 1/20

/-- The ambient coordinates and readout projection are public. Private randomization
may use any probability space. False-approval risk is tested on each fixed panel. -/
def AttainableOn (readout : κ ↪ ι) (t : Target) (b : ℕ) : Prop :=
  ∃ (Ω : Type) (m : MeasurableSpace Ω) (μ : @Measure Ω m),
    IsProbabilityMeasure μ ∧ ∃ rule : RuleOn Ω ι κ, MeetsOn readout μ rule t b

def Attainable (t : Target) (b : ℕ) : Prop :=
  ∀ (ι κ : Type) [Fintype ι] [Fintype κ] (readout : κ ↪ ι), AttainableOn readout t b

/-- Concrete projection and public observations in the classifier converse. -/
def classifierReadout : Fin 3 ↪ Coord := ⟨Sum.inl, Sum.inl_injective⟩

abbrev PublicData := Observations Coord (Fin 3)
abbrev GradientPanel := Panel Coord
abbrev Diagnostic (Ω : Type*) := RuleOn Ω Coord (Fin 3)

abbrev Panel.publicData (p : GradientPanel) : PublicData := p.observations classifierReadout
abbrev event {Ω : Type*} (D : Diagnostic Ω) := approvals classifierReadout D
abbrev Conditions {Ω : Type*} [MeasurableSpace Ω] (μ : Measure Ω) (D : Diagnostic Ω) :=
  ConditionsOn classifierReadout μ D
abbrev Meets {Ω : Type*} [MeasurableSpace Ω] (μ : Measure Ω) (D : Diagnostic Ω) :=
  MeetsOn classifierReadout μ D

end ProbeLimits.FullPanels
