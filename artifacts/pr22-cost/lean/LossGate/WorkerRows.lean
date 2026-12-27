module

public import LossGate.CellRadius
public import LossGate.PricedDecision

/-! Assemble bounded ordinary cells and supplied exact cells into the
tables consumed by the tilewise, global and priced decision rules. -/

@[expose] public section

namespace LossGate.Radius

inductive CellInput where
  | exact (loss : Nat)
  | ordinary (wMax xMax k : Nat) (trace : Reduction)

def CellInput.actual : CellInput → Nat
  | .exact v => v
  | .ordinary _ _ _ t => trueLoss t

/-- The public integer pair (center, radius), in units of 2^-532. -/
def CellInput.report : CellInput → Nat × Nat
  | .exact v => (v, 0)
  | .ordinary w x k t => (center t, lossRadius (center t) (dotRadius w x k))

def CellInput.Local : CellInput → Prop
  | .exact _ => True
  | .ordinary w x k t => k ≤ 18944 ∧ t.count ≤ 2048 ∧ Checked w x k t

theorem CellInput.within (v : CellInput) (localOK : v.Local) :
    v.actual ≤ v.report.1 + v.report.2 ∧ v.report.1 ≤ v.actual + v.report.2 := by
  cases v with
  | exact => simp [actual, report]
  | ordinary w x k t =>
    obtain ⟨width, size, checked⟩ := localOK
    have h := enclosure t checked width size
    simp only [actual, report]
    unfold gap at h
    omega

abbrev Sources := Nat → Bool → CellInput × CellInput

def trueTable (s : Sources) : Truth := fun i b => ⟨(s i b).1.actual, (s i b).2.actual⟩

def reported (s : Sources) : Global.Cells := fun i b =>
  let (p, c) := s i b
  let (pc, pr) := p.report
  let (cc, cr) := c.report
  ⟨⟨pc, cc⟩, ⟨pr, cr⟩⟩

def LocalRows (s : Sources) (n : Nat) : Prop :=
  ∀ i < n, ∀ b, (s i b).1.Local ∧ (s i b).2.Local

theorem validCells {s : Sources} {n : Nat} (h : LocalRows s n) :
    Global.ValidCells (reported s) (trueTable s) n := by
  intro i hi b
  obtain ⟨p, c⟩ := h i hi b
  obtain ⟨pl, ph⟩ := (s i b).1.within p
  obtain ⟨cl, ch⟩ := (s i b).2.within c
  exact ⟨pl, ph, cl, ch⟩

/-- Natural subtraction implements max(0, center − radius) in each coordinate. -/
def maskRows (cs : Global.Cells) : Rows := fun i b =>
  let c := cs i b
  ⟨⟨c.center.price - c.radius.price, c.center.cost - c.radius.cost⟩, c.center.add c.radius⟩

theorem maskRowsValid {s : Sources} {n : Nat} (h : LocalRows s n) :
    Valid false (maskRows (reported s)) (trueTable s) n := by
  intro i hi b
  have enclosed := validCells h i hi b
  simp only [Global.Within] at enclosed
  simp [maskRows, Contains, Loss.add]; omega

/-- The priced interface requires exact first losses. Supplying an exact
first cell gives zero radius by definition. -/
def ExactPrices (s : Sources) (n : Nat) : Prop := ∀ i < n, ∀ b, (s i b).1.report.2 = 0

theorem pricedRowsValid {s : Sources} {n : Nat} (h : LocalRows s n) (prices : ExactPrices s n) :
    Valid true (Priced.priceRows (reported s)) (trueTable s) n :=
  Priced.priceRowsValid (validCells h) prices

end LossGate.Radius
