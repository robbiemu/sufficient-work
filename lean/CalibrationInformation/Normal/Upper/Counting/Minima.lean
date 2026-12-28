module

public import CalibrationInformation.Normal.Upper.Counting.Cube
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! On the new face, the sum of minima equals the smaller cube count. Each
positive downward shift corresponds to one inner word. The inverse raises the
entire word until it first reaches the top, preserving the order if required. -/

@[expose] public section

noncomputable section

namespace CalibrationInformation.Normal.Upper.Counting

open Finset

variable {n : ℕ} {s : Bool}

abbrev Choice (n : ℕ) := Σ _ : Word n, ℕ

def choices (s : Bool) (n : ℕ) : Finset (Choice n) :=
  (wordSet s true n).sigma fun w ↦ range (digitMin w)

theorem choices_mem {x : Choice n} : x ∈ choices s n ↔
    x.1 ∈ wordSet s true n ∧ ∀ i, x.2 < (x.1 i).val := by
  simp [choices,mem_sigma,digitMin,lt_inf'_iff]

def down (x : Choice n) : Word n :=
  fun i ↦ ⟨(x.1 i).val - (x.2+1), by have := (x.1 i).isLt; omega⟩

theorem down_mem (x : Choice n) (h : x ∈ choices s n) : down x ∈ inner s n := by
  obtain ⟨hw,hs⟩ := choices_mem.mp h
  refine inner_mem.mpr ⟨?_,?_⟩
  · intro sorted i j hij
    exact Nat.sub_le_sub_right ((face_mem.mp hw).1 sorted hij) _
  · intro i
    have := hs i
    dsimp only [down]
    omega

private theorem unique_drop {x y : Choice n} (hx : x ∈ choices s n) (hy : y ∈ choices s n)
    (h : down x = down y) : x.2 ≤ y.2 := by
  obtain ⟨hw,lb⟩ := choices_mem.mp hy
  obtain ⟨i,hi⟩ := (face_mem.mp hw).2
  have he := congrArg Fin.val (congrFun h i)
  have ha := (choices_mem.mp hx).2 i
  have hb := lb i
  dsimp only [down] at he
  omega

theorem down_inj {x y : Choice n} (hx : x ∈ choices s n) (hy : y ∈ choices s n)
    (h : down x = down y) : x = y := by
  have eq := (unique_drop hx hy h).antisymm (unique_drop hy hx h.symm)
  refine Sigma.ext (x := x) (y := y) ?_ (show HEq (x.2 : ℕ) (y.2 : ℕ) from heq_of_eq eq)
  funext i
  have he := congrArg Fin.val (congrFun h i)
  have ha := (choices_mem.mp hx).2 i
  have hb := (choices_mem.mp hy).2 i
  dsimp only [down] at he
  exact Fin.ext (by omega)

theorem down_onto (w : Word n) (h : w ∈ inner s n) :
    ∃ x ∈ choices s n, down x = w := by
  obtain ⟨hm,hl⟩ := inner_mem.mp h
  obtain ⟨j,_,hj⟩ := exists_max_image univ (fun i ↦ (w i).val) univ_nonempty
  let k := n - (w j).val
  have hk : 0 < k := Nat.sub_pos_of_lt (hl j)
  let v : Word n := fun i ↦ ⟨(w i).val + k, by
    have := hj i (mem_univ _)
    dsimp only [k]
    omega⟩
  refine ⟨⟨v,k-1⟩,choices_mem.mpr ⟨face_mem.mpr ⟨?_,j,?_⟩,?_⟩,?_⟩
  · intro hs i i' hi
    exact Nat.add_le_add_right (hm hs hi) k
  · dsimp only [v,k]
    have := hl j
    omega
  · intro i
    dsimp only [v]
    omega
  · funext i
    apply Fin.ext
    dsimp only [down,v]
    omega

theorem minimum_sum (s : Bool) (n : ℕ) :
    (∑ w ∈ wordSet s true n, digitMin w) = (inner s n).card := by
  have eq : (choices s n).card = (inner s n).card :=
    card_bij (fun x _ ↦ down x) down_mem (fun _ hx _ hy ↦ down_inj hx hy)
      (fun w hw ↦ by obtain ⟨x,hx,rfl⟩ := down_onto w hw; exact ⟨x,hx,rfl⟩)
  simpa only [choices,card_sigma,card_range] using eq

end CalibrationInformation.Normal.Upper.Counting
