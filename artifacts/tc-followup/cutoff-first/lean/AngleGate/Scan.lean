module

public import AngleGate.Coordinates

/-! A stage is delayed. No later summary or full comparison is needed on a stop. -/

@[expose] public section

namespace AngleGate

abbrev Request := Unit → Option Stage

def test (B T : Int) (request : Request) : Bool :=
  match request () with
  | none => false
  | some s => reject B T s

structure Response where
  accept : Bool
  paidFull : Bool
  visited : Nat
  deriving Repr

def scan (B T : Int) (finish : Unit → Bool) : List Request → Response
  | [] => ⟨finish (), true, 0⟩
  | r :: rs =>
    if test B T r then ⟨false, false, 1⟩ else
    let t := scan B T finish rs
    { t with visited := t.visited+1 }

/-- Transcript of all visits needed up to the first rejection or fallback. -/
def reaches (B T : Int) (requests : List Request) (result : Response) : Prop :=
  (result.paidFull = true ∧ result.visited = requests.length ∧
    ∀ r ∈ requests, test B T r = false) ∨
  (result.paidFull = false ∧ ∃ (before : List Request) (r : Request) (after : List Request), requests = before ++ r :: after ∧
    result.visited = before.length + 1 ∧
    (∀ p ∈ before, test B T p = false) ∧ test B T r = true)

/-- The producer supplies an actual orthogonal prefix, or no report. -/
def Origin (b : Block) (r : Request) : Prop :=
  ∀ s, r () = some s → ∃ x y : Block, b=x++y ∧ s=atPrefix x (energy b)

def ScanChallenge : Prop :=
  ∀ (B T : Int) (b : Block) (finish : Unit → Bool) (rs : List Request),
    (∀ r ∈ rs, Origin b r) →
    finish () = exact B T (pairing b) (lengthSq b) →
    (scan B T finish rs).accept = exact B T (pairing b) (lengthSq b) ∧
    reaches B T rs (scan B T finish rs)

private theorem stops {B T : Int} {r : Request} {b : Block}
    (source : Origin b r) (hit : test B T r = true) :
    exact B T (pairing b) (lengthSq b) = false := by
  cases h : r () with
  | none => simp [test, h] at hit
  | some s =>
    have ok : reject B T s = true := by simpa [test, h] using hit
    obtain ⟨x,y,eq,atX⟩ := source s h
    subst b s
    exact prefixRejects x y ok

/-- One can also discharge validity directly with measured Gram inequalities. -/
theorem scanStops (B T : Int) (finish : Unit → Bool) (truth : Bool)
    (rs : List Request) (valid : ∀ r ∈ rs, test B T r = true → truth = false)
    (fallback : finish () = truth) :
    (scan B T finish rs).accept = truth ∧ reaches B T rs (scan B T finish rs) := by
  induction rs with
  | nil =>
    exact ⟨fallback, .inl ⟨rfl,rfl,by simp⟩⟩
  | cons r rs ih =>
    cases h : test B T r with
    | true =>
      simp only [scan, h, ite_true]
      refine ⟨(valid r List.mem_cons_self h).symm, .inr ?_⟩
      exact ⟨rfl, [], r, rs, rfl, rfl, by simp, h⟩
    | false =>
      obtain ⟨answerEq, path⟩ := ih (fun p hp => valid p (List.mem_cons_of_mem _ hp))
      simp only [scan, h, Bool.false_eq_true, ite_false]
      refine ⟨answerEq, ?_⟩
      rcases path with ⟨paid, visited, no⟩ | ⟨free, before, last, after, eq, count, no, yes⟩
      · exact .inl ⟨paid, congrArg Nat.succ visited, by simpa [h] using no⟩
      · refine .inr ⟨free, r::before, last, after, congrArg (List.cons r) eq, ?_, ?_, yes⟩
        · simpa using congrArg Nat.succ count
        · simpa [h] using no

theorem scanCorrect : ScanChallenge := by
  intro B T b finish rs valid fallback
  exact scanStops B T finish _ rs (fun r hr => stops (valid r hr)) fallback

/-- Witness for a full dot and squared norm on the same integer scale. -/
def Measured (a d : Int) (r : Request) : Prop :=
  ∀ s, r () = some s → Compatible s ⟨1, a-s.dot, d-s.norm⟩

theorem scanMeasured (B T a d : Int) (rs : List Request) (finish : Unit → Bool)
    (valid : ∀ r ∈ rs, Measured a d r) (fallback : finish () = exact B T a d) :
    (scan B T finish rs).accept = exact B T a d ∧ reaches B T rs (scan B T finish rs) := by
  apply scanStops _ _ _ _ _ _ fallback
  intro r hr hit
  cases h : r () with
  | none => simp [test, h] at hit
  | some s =>
    have ok : reject B T s = true := by simpa [test, h] using hit
    have key := sound ok (valid r hr s h)
    have h₁ : 1*s.dot + (a-s.dot) = a := by omega
    have h₂ : 1*1*s.norm + (d-s.norm) = d := by omega
    simpa only [answer, h₁, h₂] using key

end AngleGate
