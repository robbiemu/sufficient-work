module

public import Positive.Challenge

@[expose] public section

open Std Lean.Grind

namespace Positive

variable {R : Type} [Field R] [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

open Draw

variable {α β : Type}

def bindLaw (p : Law R α) (f : α → Law R β) : Law R β :=
  p.flatMap fun a => (f a.2).map fun b => (a.1*b.1,b.2)

section Algebra

omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

private theorem append_total (f : α → R) (p q : Law R α) :
    total f (p ++ q) = total f p + total f q := by
  induction p with
  | nil => simp only [List.nil_append, total]; grind
  | cons a p ih => rw [List.cons_append, total, total, ih]; grind

private theorem scale_total (f : α → R) (c : R) (p : Law R α) :
    total f (p.map fun b => (c*b.1,b.2)) = c*total f p := by
  induction p with
  | nil => simp only [List.map_nil, total]; grind
  | cons a p ih => rw [List.map_cons, total, total, ih]; grind

private theorem bind_total (p : Law R α) (f : α → Law R β) (g : β → R) :
    total g (bindLaw p f) = total (fun a => total g (f a)) p := by
  unfold bindLaw
  induction p with
  | nil => rfl
  | cons a p ih => rw [List.flatMap_cons, append_total, scale_total, ih, total]

private theorem total_const (p : Law R α) (c : R) :
    total (fun _ => c) p = c * mass p := by
  induction p with
  | nil => rw [total,mass]; grind
  | cons a p ih => rw [total,mass,ih]; grind

private theorem total_add (p : Law R α) (f g : α → R) :
    total (fun a => f a + g a) p = total f p + total g p := by
  induction p with
  | nil => rw [total,total,total]; grind
  | cons a p ih => rw [total,total,total,ih]; grind

end Algebra

private theorem bind_valid {p : Law R α} {f : α → Law R β}
    (hp : Valid p) (hf : ∀ a, Valid (f a)) : Valid (bindLaw p f) := by
  constructor
  · intro b hb
    obtain ⟨a,ha,hb⟩ := List.mem_flatMap.mp hb
    obtain ⟨e,he,rfl⟩ := List.mem_map.mp hb
    exact OrderedRing.mul_nonneg (hp.1 a ha) ((hf a.2).1 e he)
  · have k (a : α) : total (fun _ => (1 : R)) (f a) = 1 := by
      rw [total_const, (hf a).2]; grind
    have h := bind_total p f (fun _ => (1 : R))
    simp only [k] at h
    rw [total_const, total_const, hp.2] at h
    grind

def assignment (a b c d : Message) : Encoding
  | l₁ => a
  | l₂ => b
  | h₁ => c
  | h₂ => d

/-- Choose the entire table in advance, independently across draws.
    Within each draw the three transmitted bits can be arbitrarily coupled. -/
def productTable (p : Kernel R) : Table R :=
  bindLaw (p l₁) fun a => bindLaw (p l₂) fun b =>
    bindLaw (p h₁) fun c => bindLaw (p h₂) fun d => [(1,assignment a b c d)]

theorem product_valid {p : Kernel R} (h : ∀ d, Valid (p d)) :
    Valid (productTable p) := by
  refine bind_valid (h _) (fun a => bind_valid (h _) (fun b =>
    bind_valid (h _) (fun c => bind_valid (h _) (fun d => ?_))))
  simp [Valid, mass]
  grind

omit [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
theorem product_sum {p : Kernel R} (h : ∀ d, Valid (p d)) (cost : Draw → Message → R) :
    total (fun e => sumFour fun d => cost d (e d)) (productTable p) =
      sumFour (fun d => total (cost d) (p d)) := by
  have hm (d : Draw) := (h d).2
  have one (x : R) : 1*x + 0 = x := by grind
  have id (x : R) : x*1 = x := by grind
  simp only [productTable, bind_total, total, sumFour, assignment, one, total_add,
    total_const, hm, id]

theorem covers_kernels : CoversKernels R := by
  intro b p h
  obtain ⟨nonneg,norm⟩ := product_valid h
  refine ⟨productTable p,fun a ha => ⟨nonneg a ha,trivial⟩,norm,?_,?_⟩
  · exact product_sum h (fun d a => distSq (out₁ b a) (first d))
  · exact product_sum h (fun d a => distSq (out₂ b a) (second d))

end Positive
