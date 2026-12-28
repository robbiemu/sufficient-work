module

@[expose] public section

open Std Lean.Grind

namespace Positive

/-! Two coordinates, four equally likely states, and three one-bit messages. -/

structure Vec (R : Type) where
  x : R
  y : R

/-- A matrix is specified by its columns. -/
structure Mat (R : Type) where
  a : Vec R
  b : Vec R

inductive Draw where
  | l₁ | l₂ | h₁ | h₂

open Draw

structure Message where
  i : Bool
  j : Bool
  k : Bool

abbrev Encoding := Draw → Message

structure Books (R : Type) where
  u : Bool → Mat R
  v : Bool → Vec R
  w : Bool → Vec R

inductive Access where
  | joint | separate

variable {R : Type} [Field R]

def Mat.mul (P : Mat R) (v : Vec R) : Vec R :=
  ⟨P.a.x*v.x + P.b.x*v.y, P.a.y*v.x + P.b.y*v.y⟩

def Mat.det (P : Mat R) : R := P.a.x*P.b.y - P.a.y*P.b.x

/-- The positive source matrices Sᵢ E⁻¹, then the two private inputs. -/
def weight : Draw → Mat R
  | l₁ | l₂ => ⟨⟨380/399,360/399⟩,⟨380/399,780/399⟩⟩
  | h₁ | h₂ => ⟨⟨340/399,280/399⟩,⟨1180/399,2380/399⟩⟩

def input₁ : Draw → Vec R
  | l₁ => ⟨1,1/20⟩
  | l₂ => ⟨2,1/10⟩
  | h₁ => ⟨21/20,21/20⟩
  | h₂ => ⟨43/20,31/10⟩

def input₂ : Draw → Vec R
  | l₁ | l₂ => ⟨1/10,2⟩
  | h₁ | h₂ => ⟨1/20,1⟩

def first : Draw → Vec R
  | l₁ => ⟨1,1⟩
  | l₂ => ⟨2,2⟩
  | h₁ => ⟨4,7⟩
  | h₂ => ⟨11,20⟩

def low : Vec R := ⟨2,4⟩
def high : Vec R := ⟨3,6⟩

def second : Draw → Vec R
  | l₁ | l₂ => low
  | h₁ | h₂ => high

/-- Joint tables are arbitrary. A separate table must arise from three
    functions of the actual observed inputs. -/
def Allowed (R : Type) [Field R] (e : Encoding) : Access → Prop
  | .joint => True
  | .separate =>
    ∃ (i : Mat R → Bool) (j k : Vec R → Bool),
      ∀ d, e d = ⟨i (weight d), j (input₁ d), k (input₂ d)⟩

def distSq (a b : Vec R) : R := (a.x-b.x)^2 + (a.y-b.y)^2

def out₁ (b : Books R) (a : Message) : Vec R := (b.u a.i).mul (b.v a.j)
def out₂ (b : Books R) (a : Message) : Vec R := (b.u a.i).mul (b.w a.k)

def sumFour (f : Draw → R) : R := f l₁ + f l₂ + f h₁ + f h₂

def firstSum (b : Books R) (e : Encoding) : R :=
  sumFour fun d => distSq (out₁ b (e d)) (first d)

def secondSum (b : Books R) (e : Encoding) : R :=
  sumFour fun d => distSq (out₂ b (e d)) (second d)

abbrev Law (F α : Type) := List (F × α)
abbrev Table (F : Type) := Law F Encoding
abbrev Kernel (F : Type) := Draw → Law F Message

def mass {α : Type} : Law R α → R
  | [] => 0
  | (p,_)::t => p + mass t

def total {α : Type} (loss : α → R) : Law R α → R
  | [] => 0
  | (p,e)::t => p * loss e + total loss t

variable [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

def Valid {α : Type} (p : Law R α) : Prop :=
  (∀ a ∈ p, 0 ≤ a.1) ∧ mass p = 1

def Legal (m : Access) (t : Table R) : Prop :=
  ∀ a ∈ t, 0 ≤ a.1 ∧ Allowed R a.2 m

/-- An arbitrary finite law on legal tables, with one fixed set of books.
    Losses x and y include the draw probability 1/4. -/
def Attains (m : Access) (x y : R) : Prop :=
  ∃ (b : Books R) (t : Table R), Legal m t ∧ mass t = 1 ∧
    total (firstSum b) t = 4*x ∧ total (secondSum b) t = 4*y

def kernelSum (p : Kernel R) (out : Message → Vec R) (target : Draw → Vec R) : R :=
  sumFour fun d => total (fun a => distSq (out a) (target d)) (p d)

/-- Every per-draw kernel on the three transmitted bits has a
    joint table representation with the same two expected errors. -/
def CoversKernels (R : Type) [Field R] [LE R] [LT R] [LawfulOrderLT R]
    [IsLinearOrder R] [OrderedRing R] : Prop :=
  ∀ (b : Books R) (p : Kernel R), (∀ d, Valid (p d)) →
    ∃ t, Legal .joint t ∧ mass t = 1 ∧
      total (firstSum b) t = kernelSum p (out₁ b) first ∧
      total (secondSum b) t = kernelSum p (out₂ b) second

def Feasible (m : Access) (B x : R) : Prop :=
  ∃ y, Attains m x y ∧ y ≤ B

def Vec.between (a : Vec R) (l u : R) : Prop :=
  l ≤ a.x ∧ a.x ≤ u ∧ l ≤ a.y ∧ a.y ≤ u

def Vec.fits (a : Vec R) (A : R) : Prop :=
  0 < a.x ∧ a.x ≤ A ∧ 0 < a.y ∧ a.y ≤ A

def Books.fits (b : Books R) (A : R) : Prop :=
  ∀ i, (b.u i).a.fits A ∧ (b.u i).b.fits A ∧ 0 < (b.u i).det ∧
    (b.v i).fits A ∧ (b.w i).fits A

/-- Verify the source and the two labeled products on every draw. -/
def Source (R : Type) [Field R] [LE R] [LT R] [LawfulOrderLT R]
    [IsLinearOrder R] [OrderedRing R] : Prop :=
  ∀ d, let P : Mat R := weight d
       let v : Vec R := input₁ d
       let w : Vec R := input₂ d
       P.a.between (1/20) 7 ∧ P.b.between (1/20) 7 ∧
       v.between (1/20) 7 ∧ w.between (1/20) 7 ∧ 1 ≤ P.det ∧
       P.mul v = first d ∧ P.mul w = second d ∧
       1 ≤ (Mat.mk (P.mul v) (P.mul w)).det

/-- A positive deterministic local code at every cap A ≥ 16. -/
def PositiveFamily (R : Type) [Field R] [LE R] [LT R] [LawfulOrderLT R]
    [IsLinearOrder R] [OrderedRing R] : Prop :=
  ∀ A : R, 16 ≤ A → ∃ (b : Books R) (e : Encoding),
    b.fits A ∧ Allowed R e .separate ∧
    firstSum b e = 4*(1800/A^4) ∧ secondSum b e = 0

structure Answer (m : Access) (cut : R) : Prop where
  nonneg : ∀ {B x : R}, Feasible m B x → 0 ≤ B ∧ 0 ≤ x
  approach : ∀ {ε : R}, 0 < ε → ∃ x, Attains m x 0 ∧ x < ε
  threshold : ∀ B : R, Feasible m B 0 ↔ cut ≤ B

def Challenge (R : Type) [Field R] [LE R] [LT R] [LawfulOrderLT R]
    [IsLinearOrder R] [OrderedRing R] : Prop :=
  Source R ∧ PositiveFamily R ∧ CoversKernels R ∧
  Answer .separate (1 : R) ∧ Answer .joint ((1565 : R)/7252)

end Positive
