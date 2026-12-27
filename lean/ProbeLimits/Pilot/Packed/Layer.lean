module

public import ProbeLimits.Pilot.Packed.Recurrence

/-! Checkpoints for the kernel evaluation. Storing all 33 sample sizes
at a layer permits the kernel to discard the preceding calculation. -/

@[expose] public section

namespace ProbeLimits.Pilot.Packed

def layer (n : ℕ) := (List.range 33).map (row n)

def lookup (xs : List ℕ) (j : ℕ) := xs[j]?.getD 0

def run (n : ℕ) (xs : List ℕ) : ℕ → List ℕ
  | 0 => xs
  | k+1 =>
    let prev := run n xs k
    (List.range 33).map fun j ↦
      advance (n+k) j (lookup prev j) (if j = 0 then 0 else lookup prev (j-1))

theorem lookup_layer (n j : ℕ) (hj : j < 33) : lookup (layer n) j = row n j := by
  rw [lookup,layer,List.getElem?_map,List.getElem?_range hj]
  rfl

theorem run_layer (n k : ℕ) : run n (layer n) k = layer (n+k) := by
  induction k with
  | zero => rfl
  | succ k ih =>
    rw [run]
    apply List.map_congr_left
    intro j hj
    have h := List.mem_range.mp hj
    rw [ih,lookup_layer _ _ h,lookup_layer _ (j-1) (by omega), Nat.add_succ,row]

theorem checked_layer {n : ℕ} {xs ys : List ℕ} (k : ℕ)
    (prev : layer n = xs) (h : run n xs k = ys) : layer (n+k) = ys := by
  rw [← run_layer,prev,h]

end ProbeLimits.Pilot.Packed
