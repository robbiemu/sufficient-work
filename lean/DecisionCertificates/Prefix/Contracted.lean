module

public import DecisionCertificates.Prefix.ContractedChallenge

/-! Commutation of the prefix contraction with every elimination step.
The frozen vector f is fixed for the complete reverse pass. -/

@[expose] public section

namespace DecisionCertificates.Prefix.Contracted

open Coefficients

variable {p w : Nat}

theorem combine_dot (f x y : Vec p) (a b d : Rat) :
    dot f (columns a b d x y) = combine a b d (dot f x) (dot f y) := by
  have h : columns a b d x y = fun i => (a*d⁻¹)*x i + (-b*d⁻¹)*y i := by
    funext i
    rw [columns, combine, Rat.div_def]
    grind
  rw [h, dot_linear, combine, Rat.div_def]
  grind

theorem commute (f : Vec p) (t : Table w (Vec p)) (j : Fin w) :
    contract f (pivot columns t j) = pivot combine (contract f t) j := by
  simp only [contract, pivot]
  congr 1
  funext i
  split <;> simp only [combine_dot]

theorem fold (f : Vec p) (t : Table w (Vec p)) (steps : List (Fin w)) :
    contract f (steps.foldl (pivot columns) t) =
      steps.foldl (pivot combine) (contract f t) := by
  induction steps generalizing t with
  | nil => rfl
  | cons j steps ih => rw [List.foldl_cons, List.foldl_cons, ih, commute]

theorem solve : Challenge := by
  intro p w f t steps order B b
  rw [fold]

/-- X=(3,1), E=10, b=(169,180). The common cut after code 3 leaves
a scaled error of 33. Substituting code 2 gives error -147 and the
wrong final code. The integer cross entry is 300. -/
def pair : Table 1 (Vec 1) := ⟨1, fun _ _ => 110, fun _ _ => 300⟩

theorem tie :
    let run := fun (f : Rat) =>
      read (pivot combine (contract (fun _ => f) pair) 0) 180
        (fun _ => 180) [0] (fun _ => 0)
    run 33 = [(5/2, 2)] ∧ run (-147) = [(115/22, 3)] := by
  decide +kernel

/-- X=(1,2,-1,1), E=7, b=(1,4,-2,1), first code 1. This fixture
includes a nonunit predecessor determinant and two active eliminations. -/
def block : Table 3 (Vec 1) :=
  let x : Vec 3 := fun i => if i = 0 then 2 else if i = 1 then -1 else 1
  ⟨1, fun i j => 200*x i*x j + (if i = j then 7 else 0), fun i _ => 200*x i⟩

theorem two_pivots :
    let t := ([2, 1, 0] : List (Fin 3)).foldl (pivot combine) (contract (fun _ => 1) block)
    t.gram 0 0 = 59143 ∧ t.cross 0 = 19600 ∧
    read t 4 (fun i => if i = 0 then 4 else if i = 1 then -2 else 1) [0, 1, 2]
      (fun _ => 0) = [(3521/1207, 3), (-1121/814, -1), (821/828, 1)] := by
  decide +kernel

end DecisionCertificates.Prefix.Contracted
