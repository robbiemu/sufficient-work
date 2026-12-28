module

public import Pilot.Pick
public import Pilot.Orders
public import Pilot.Relabel

@[expose] public section

namespace Pilot

/-- All permutations giving one particular pair of canonical draws. -/
def fiber (is os : List Nat) (s t : Nat) (u v : List Nat) : List (List Nat) :=
  ((orders (is ++ os)).filter (fun w => decide (canonical is s w = u))).filter
    (fun w => decide (canonical os t w = v))

variable {is os u v a b w : List Nat} {s t : Nat}

theorem mem_fiber :
    w ∈ fiber is os s t u v ↔
      w.Perm (is ++ os) ∧ canonical is s w = u ∧ canonical os t w = v := by
  simp only [fiber, List.mem_filter, mem_orders, decide_eq_true_eq, and_assoc]

private theorem fiber_le (hd : (is ++ os).Nodup)
    (hu : u ∈ samples is s) (hv : v ∈ samples os t)
    (ha : a ∈ samples is s) (hb : b ∈ samples os t) :
    (fiber is os s t u v).length ≤ (fiber is os s t a b).length := by
  obtain ⟨f, inj, ⟨mi, ui⟩, ⟨mo, vo⟩⟩ := relabel hd hu hv ha hb
  obtain ⟨di, do', _⟩ := List.nodup_append.mp hd
  have nd : (fiber is os s t u v).Nodup :=
    (orders_nodup hd).sublist (List.filter_sublist.trans List.filter_sublist)
  have unique : ((fiber is os s t u v).map (List.map f)).Nodup :=
    nd.map _ (fun _ _ ne eq => ne ((List.map_inj_right (f := f) (fun _ _ e => inj e)).mp eq))
  rw [← List.length_map (f := List.map f)]
  apply unique.length_le_of_subset
  intro _ hw
  obtain ⟨w, hsrc, rfl⟩ := List.mem_map.mp hw
  obtain ⟨perm, cu, cv⟩ := mem_fiber.mp hsrc
  have maps := perm.map f
  rw [List.map_append] at maps
  exact mem_fiber.mpr ⟨maps.trans (mi.append mo), canonical_map di inj mi ha ui cu,
    canonical_map do' inj mo hb vo cv⟩

/-- The joint draw is uniform, even though one shuffle supplies both prefixes. -/
theorem uniform_pairs (hd : (is ++ os).Nodup)
    (hu : u ∈ samples is s) (hv : v ∈ samples os t)
    (ha : a ∈ samples is s) (hb : b ∈ samples os t) :
    (fiber is os s t u v).length = (fiber is os s t a b).length :=
  Nat.le_antisymm (fiber_le hd hu hv ha hb) (fiber_le hd ha hb hu hv)

end Pilot
