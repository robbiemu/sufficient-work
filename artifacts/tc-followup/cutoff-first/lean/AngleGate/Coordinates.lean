module

public import AngleGate.Bound

/-! Products of equally scaled integer coordinates, query first. -/

@[expose] public section

namespace AngleGate

abbrev Block := List (Int × Int)

def energy : Block → Int
  | [] => 0
  | (p,_) :: tail => p*p + energy tail

def lengthSq : Block → Int
  | [] => 0
  | (_,h) :: tail => h*h + lengthSq tail

def pairing : Block → Int
  | [] => 0
  | (p,h) :: tail => p*h + pairing tail

theorem positiveEnergy (b : Block) : 0 ≤ energy b := by
  induction b with
  | nil => exact Int.le_refl 0
  | cons p _ ih => exact Int.add_nonneg (square p.1) ih

theorem positiveLengthSq (b : Block) : 0 ≤ lengthSq b := by
  induction b with
  | nil => exact Int.le_refl 0
  | cons p _ ih => exact Int.add_nonneg (square p.2) ih

theorem mixedSquare (x y : Int) (b : Block) :
    0 ≤ x*x*lengthSq b + y*y*energy b - 2*x*y*pairing b := by
  induction b with
  | nil => simp [lengthSq, energy, pairing]
  | cons p b ih =>
    obtain ⟨u,v⟩ := p
    simp only [lengthSq, energy, pairing]
    have := square (x*v-y*u)
    grind

theorem cauchy (b : Block) :
    pairing b * pairing b ≤ energy b * lengthSq b := by
  induction b with
  | nil => simp [lengthSq, energy, pairing]
  | cons p b ih =>
    obtain ⟨u,v⟩ := p
    simp only [lengthSq, energy, pairing]
    have := mixedSquare u v b
    grind

theorem blockAppend (x y : Block) :
    pairing (x++y) = pairing x + pairing y ∧
    lengthSq (x++y) = lengthSq x + lengthSq y ∧
    energy (x++y) = energy x + energy y := by
  induction x with
  | nil => simp [pairing, lengthSq, energy]
  | cons p x ih =>
    obtain ⟨u,v⟩ := p
    simp only [List.cons_append, pairing, lengthSq, energy]
    grind

/-- Computing the residual query energy uses only query and prefix. -/
def atPrefix (x : Block) (query : Int) : Stage :=
  ⟨pairing x, lengthSq x, query-energy x⟩

theorem prefixRejects {B T : Int} (x y : Block)
    (ok : reject B T (atPrefix x (energy (x++y))) = true) :
    exact B T (pairing (x++y)) (lengthSq (x++y)) = false := by
  obtain ⟨a,d,v⟩ := blockAppend x y
  have known : energy (x++y)-energy x = energy y := by omega
  have cs : Compatible (atPrefix x (energy (x++y))) ⟨1, pairing y, lengthSq y⟩ := by
    simp only [Compatible,atPrefix,known]
    exact ⟨by decide, positiveLengthSq y, cauchy y⟩
  simpa [answer,atPrefix,a,d] using sound ok cs

theorem quarterRejects (x y : Block)
    (ok : reject 16 (energy (x++y)) (atPrefix x (energy (x++y))) = true) :
    exact 16 (energy (x++y)) (pairing (x++y)) (lengthSq (x++y)) = false :=
  prefixRejects x y ok

end AngleGate
