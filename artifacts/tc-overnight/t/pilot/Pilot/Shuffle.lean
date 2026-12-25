module

public import Pilot.Fibers
public import Pilot.Rectangle

@[expose] public section

namespace Pilot

variable {is os : List Nat} {s t : Nat}

/-- Common multiplicity of each subset pair among permutations. -/
def multiplicity (is os : List Nat) (s t : Nat) : Nat :=
  (fiber is os s t (is.take s) (os.take t)).length

private theorem first_sample {xs : List Nat} (hs : s ≤ xs.length) :
    xs.take s ∈ samples xs s :=
  mem_samples.mpr ⟨List.take_sublist .., List.length_take.trans (Nat.min_eq_left hs)⟩

/-- A single uniform shuffle has the product law on unordered subsets.
The weights `f` are arbitrary functions of their canonical representatives. -/
theorem shuffle_law (hd : (is ++ os).Nodup) (hs : s ≤ is.length) (ht : t ≤ os.length)
    (f : Statistic) :
    total (orders (is ++ os)) (fun w => f (canonical is s w) (canonical os t w)) =
      multiplicity is os s t * pilots is os s t f := by
  obtain ⟨di, do', _⟩ := List.nodup_append.mp hd
  have inside : ∀ w ∈ orders (is ++ os), canonical is s w ∈ samples is s := by
    intro w hw
    have h := (mem_orders.mp hw).symm
    exact canonical_sample di (h.nodup hd)
      (fun _ hi => h.subset (List.mem_append_left _ hi)) hs
  have outside : ∀ w ∈ orders (is ++ os), canonical os t w ∈ samples os t := by
    intro w hw
    have h := (mem_orders.mp hw).symm
    exact canonical_sample do' (h.nodup hd)
      (fun _ ho => h.subset (List.mem_append_right _ ho)) ht
  rw [split_total _ _ _ _ (samples_nodup di s) inside, pilots, ← total_mul]
  apply total_congr
  intro u hu
  rw [split_total _ _ (canonical os t) _ (samples_nodup do' t)
    (fun w hw => outside w (List.mem_filter.mp hw).1), ← total_mul]
  apply total_congr
  intro v hv
  have weight := uniform_pairs hd hu hv (first_sample hs) (first_sample ht)
  rw [multiplicity, ← weight, ← total_const]
  apply total_congr
  intro w hw
  obtain ⟨_, cu, cv⟩ := mem_fiber.mp hw
  rw [cu, cv]

theorem inversions_perm {u v u' v' : List Nat} (hu : u.Perm u') (hv : v.Perm v') :
    inversions u v = inversions u' v' := by
  have eq : hits u = hits u' := funext (fun _ => hu.countP_eq _)
  rw [inversions, eq, inversions]
  exact (hv.map (hits u')).sum_nat

/-- The measured test uses the two prefixes in the order sampled. -/
def approved (is os : List Nat) (s t a : Nat) : Nat :=
  total (orders (is ++ os)) fun w =>
    indicator a (inversions (picked is s w) (picked os t w))

/-- Passing counts and draw counts scale by the same positive integer. -/
theorem shuffle_counts (hd : (is ++ os).Nodup) (hs : s ≤ is.length) (ht : t ≤ os.length) :
    ∃ c : Nat, 0 < c ∧ (orders (is ++ os)).length = c * draws is.length os.length s t ∧
      ∀ a, approved is os s t a = c * passes inversions is os s t a := by
  have size := shuffle_law hd hs ht (fun _ _ => 1)
  rw [total_const, Nat.mul_one, pilots_one] at size
  have pos := orders_pos (is ++ os)
  rw [size] at pos
  refine ⟨multiplicity is os s t, Nat.pos_of_mul_pos_right pos, size, ?_⟩
  intro a
  rw [passes, ← shuffle_law hd hs ht]
  apply total_congr
  intro w hw
  have nd := (mem_orders.mp hw).symm.nodup hd
  obtain ⟨di, do', _⟩ := List.nodup_append.mp hd
  rw [inversions_perm (canonical_perm di nd s) (canonical_perm do' nd t)]

end Pilot
