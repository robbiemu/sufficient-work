module

public import Positive.Rows

@[expose] public section

open Std Lean.Grind

namespace Positive

variable {R : Type} [Field R] [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

def Mat.compose (P V : Mat R) : Mat R := ⟨P.mul V.a, P.mul V.b⟩

def Mat.coordinates (V : Mat R) (w : Vec R) : Vec R :=
  ⟨(V.b.y*w.x - V.b.x*w.y)/V.det, (V.a.x*w.y - V.a.y*w.x)/V.det⟩

omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
theorem det_compose (P V : Mat R) : (P.compose V).det = P.det * V.det := by
  dsimp [Mat.det, Mat.compose, Mat.mul]
  grind

omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
theorem change_basis (P V : Mat R) (w : Vec R) (hv : V.det ≠ 0) :
    (P.compose V).mul (V.coordinates w) = P.mul w := by
  have inv : V.mul (V.coordinates w) = w := by
    suffices V.mul (V.coordinates w) = ⟨w.x,w.y⟩ from this
    simp only [Mat.mul, Mat.coordinates, Vec.mk.injEq]
    unfold Mat.det at *
    constructor <;> grind
  have comp (x : Vec R) : (P.compose V).mul x = P.mul (V.mul x) := by
    simp only [Mat.compose, Mat.mul, Vec.mk.injEq]
    constructor <;> grind
  rw [comp,inv]

/-- Lower bound on the unnormalized second loss. In first-private
    coordinates the first predictions themselves form the two matrices. -/
def Price (P Q : Mat R) (s t u v : Vec R) (k : R) : Prop :=
  ∀ (w : Bool → Vec R) (i j m n : Bool),
    k ≤ distSq (P.mul (w i)) s + distSq (P.mul (w j)) t +
        distSq (Q.mul (w m)) u + distSq (Q.mul (w n)) v

/-- At least one first-prediction row has independent columns, hence
    the private words are a basis. Both rows act on the same coordinates. -/
theorem transfer {B : Books R} {a b c d : Message} {x y z r s t u v : Vec R} {k : R}
    (layout : Layout a b c d)
    (ha : out₁ B a = x) (hb : out₁ B b = y) (hc : out₁ B c = z) (hd : out₁ B d = r)
    (rank : (Mat.mk x y).det ≠ 0 ∨ (Mat.mk z r).det ≠ 0)
    (bound : Price ⟨x,y⟩ ⟨z,r⟩ s t u v k) :
    k ≤ distSq (out₂ B a) s + distSq (out₂ B b) t +
        distSq (out₂ B c) u + distSq (out₂ B d) v := by
  obtain ⟨bi,ci,di,bj,cj,dj⟩ := layout
  let V : Mat R := ⟨B.v a.j, B.v (!a.j)⟩
  unfold out₁ at ha hb hc hd
  rw [bi,bj] at hb
  rw [ci,cj] at hc
  rw [di,dj] at hd
  have p : (B.u a.i).compose V = ⟨x,y⟩ := by
    rw [← ha, ← hb]
    rfl
  have q : (B.u (!a.i)).compose V = ⟨z,r⟩ := by
    rw [← hc, ← hd]
    rfl
  have hv : V.det ≠ 0 := by
    rw [← p, ← q, det_compose, det_compose] at rank
    grind
  have h := bound (fun l => V.coordinates (B.w l)) a.k b.k c.k d.k
  rw [← p, ← q, change_basis _ _ _ hv, change_basis _ _ _ hv,
      change_basis _ _ _ hv, change_basis _ _ _ hv] at h
  unfold out₂
  rw [bi,ci,di]
  exact h

end Positive
