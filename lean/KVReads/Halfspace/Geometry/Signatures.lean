module

public import KVReads.Halfspace.Geometry.Bound
public import KVReads.Halfspace.Geometry.Signs

/-!
# Fanout from the published vertex list

Each vertex determines one affine test on rational key space. Restricting
to integer keys and packing the positive and negative positions as two
subsets cannot increase the number of realizable words.
-/

@[expose] public section

namespace KVReads.Halfspace.Geometry

open Matrix Finset

variable {d : ℕ}

namespace Arrangement

def embed (k : Key d) : Space d := fun i => k i

def test (u : Point d) : Plane d := ⟨vecTail u, vecHead u⟩

theorem eval_test (u : Point d) (k : Key d) : eval (test u) (embed k) = form k u := by
  rw [eval, form, normal, cons_dotProduct, dotProduct_comm]
  simp only [test, neg_one_mul, sub_eq_add_neg, add_comm]
  rfl

def tests (h : Header d) : Tests d h.vertices.length := fun i => test (h.vertices.get i)

def decode (h : Header d) (t : Word h.vertices.length) : Label d where
  pos := (univ.filter fun i => t i = .gt).image h.vertices.get
  neg := (univ.filter fun i => t i = .lt).image h.vertices.get

theorem decode_word (h : Header d) (k : Key d) :
    decode h (word (tests h) (embed k)) = signature h k := by
  unfold decode signature
  congr 1
  · ext u
    simp only [mem_image, mem_filter, mem_univ, true_and, word, tests, eval_test,
      side_gt, List.mem_toFinset, List.mem_iff_get]
    exact ⟨by rintro ⟨i, hp, rfl⟩; exact ⟨⟨i, rfl⟩, hp⟩,
      by rintro ⟨⟨i, rfl⟩, hp⟩; exact ⟨i, hp, rfl⟩⟩
  · ext u
    simp only [mem_image, mem_filter, mem_univ, true_and, word, tests, eval_test,
      side_lt, List.mem_toFinset, List.mem_iff_get]
    exact ⟨by rintro ⟨i, hp, rfl⟩; exact ⟨⟨i, rfl⟩, hp⟩,
      by rintro ⟨⟨i, rfl⟩, hp⟩; exact ⟨i, hp, rfl⟩⟩

end Arrangement

open Arrangement

variable {R : Type} (K : R → Key d) (rows : Finset R) (h : Header d)

theorem signature_binomial :
    (rows.image fun i => signature h (K i)).card ≤
      ∑ j ∈ range (d+1), 2^j * h.vertices.length.choose j := by
  have hsub : (rows.image fun i => signature h (K i)) ⊆
      (patterns (tests h) 0 ⊤).image (decode h) := by
    intro l hl
    obtain ⟨i, _, rfl⟩ := mem_image.mp hl
    exact mem_image.mpr ⟨_, mem_patterns.mpr ⟨embed (K i), Submodule.mem_top, rfl⟩,
      decode_word h _⟩
  have hr : Module.finrank ℚ (⊤ : Direction d) ≤ d := by
    rw [finrank_top, Module.finrank_fin_fun]
  exact (card_le_card hsub).trans (card_image_le.trans (patterns_bound (tests h) 0 ⊤ hr))

theorem signature_count :
    (rows.image fun i => signature h (K i)).card ≤ (1 + 2 * h.vertices.length)^d :=
  (signature_binomial K rows h).trans (bound_pow _ _)

end KVReads.Halfspace.Geometry
