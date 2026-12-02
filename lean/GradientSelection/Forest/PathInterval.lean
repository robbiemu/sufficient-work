module

public import GradientSelection.Forest.SphericalStep
public import Mathlib.Data.List.Induction

/-!
# Exact endpoint angle interval of a path

Start from the singleton angle zero and process edge intervals in path order.
The upper endpoint uses the equivalent minimum of pi, the largest angle sum,
and two pi minus the smallest angle sum. The proof eliminates the two
intermediate angles from the spherical triangle inequalities.
-/

@[expose] public section

noncomputable section

namespace GradientSelection.Forest

open Real InnerProductGeometry Set

/-- A nonempty closed interval of spherical angles. -/
structure AngleBand where
  lo : ℝ
  hi : ℝ
  nonneg : 0 ≤ lo
  ordered : lo ≤ hi
  le_pi : hi ≤ π

namespace AngleBand

def carrier (D : AngleBand) : Set ℝ := Icc D.lo D.hi

def origin : AngleBand := ⟨0, 0, le_rfl, le_rfl, pi_nonneg⟩

/-- The manuscript's path-append recurrence in piecewise-linear form. -/
def append (A B : AngleBand) : AngleBand where
  lo := max 0 (max (A.lo - B.hi) (B.lo - A.hi))
  hi := min π (min (A.hi + B.hi) (2 * π - (A.lo + B.lo)))
  nonneg := le_max_left _ _
  ordered := by
    have := A.nonneg; have := A.ordered; have := A.le_pi
    have := B.nonneg; have := B.ordered; have := B.le_pi
    simp only [max_le_iff, le_min_iff]
    grind
  le_pi := min_le_left _ _

theorem mem_unit {D : AngleBand} {θ : ℝ} (hθ : θ ∈ D.carrier) : θ ∈ Icc 0 π :=
  ⟨D.nonneg.trans hθ.1, hθ.2.trans D.le_pi⟩

/-- Eliminating the old endpoint angle and last edge angle leaves precisely
the interval from the displayed recurrence. -/
theorem mem_append_iff (A B : AngleBand) (γ : ℝ) :
    γ ∈ (A.append B).carrier ↔
      ∃ α ∈ A.carrier, ∃ θ ∈ B.carrier, TriangleAngles α θ γ := by
  have := A.nonneg; have := A.ordered; have := A.le_pi
  have := B.nonneg; have := B.ordered; have := B.le_pi
  simp only [carrier, append, mem_Icc, max_le_iff, le_min_iff, TriangleAngles]
  constructor
  · rintro ⟨⟨hg, hl₁, hl₂⟩, hgπ, hu₁, hu₂⟩
    -- First choose the least possible old angle for this endpoint, then the
    -- least admissible angle on the new edge.
    let α := max A.lo (max (B.lo - γ) (γ - B.hi))
    have hα₁ : A.lo ≤ α := le_max_left _ _
    have hα₂ : B.lo - γ ≤ α := (le_max_left _ _).trans (le_max_right _ _)
    have hα₃ : γ - B.hi ≤ α := (le_max_right _ _).trans (le_max_right _ _)
    have upper (u : ℝ) (h₁ : A.lo ≤ u) (h₂ : B.lo - γ ≤ u) (h₃ : γ - B.hi ≤ u) :
        α ≤ u := max_le h₁ (max_le h₂ h₃)
    have hαA : α ≤ A.hi := upper _ A.ordered (by linarith) (by linarith)
    have hαB : α ≤ B.hi + γ := upper _ (by linarith) (by linarith) (by linarith)
    have hαP : α ≤ 2*π - γ - B.lo := upper _ (by linarith) (by linarith) (by linarith)
    have hα₀ := A.nonneg.trans hα₁
    have hαπ := hαA.trans A.le_pi
    let θ := max B.lo (max (α - γ) (γ - α))
    have hθ₁ : B.lo ≤ θ := le_max_left _ _
    have hθ₂ : α - γ ≤ θ := (le_max_left _ _).trans (le_max_right _ _)
    have hθ₃ : γ - α ≤ θ := (le_max_right _ _).trans (le_max_right _ _)
    have upper' (u : ℝ) (h₁ : B.lo ≤ u) (h₂ : α - γ ≤ u) (h₃ : γ - α ≤ u) :
        θ ≤ u := max_le h₁ (max_le h₂ h₃)
    refine ⟨α, ⟨hα₁, hαA⟩, θ, ⟨hθ₁, upper' _ B.ordered (by linarith) (by linarith)⟩,
      by linarith, upper' _ (by linarith) (by linarith) (by linarith), by linarith, ?_⟩
    have := upper' (2*π - α - γ) (by linarith) (by linarith) (by linarith)
    linarith
  · rintro ⟨α, ⟨ha, ha'⟩, θ, ⟨ht, ht'⟩, h₁, h₂, h₃, h₄⟩
    grind

/-- The numerical upper endpoint equals pi minus the distance from pi to the
interval of angle sums. Here interval distance is written as two positive parts. -/
theorem append_hi_eq (A B : AngleBand) :
    (A.append B).hi = π - max 0 (max (A.lo + B.lo - π) (π - (A.hi + B.hi))) := by
  simp only [append]
  grind

end AngleBand

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

/-- Extend a realized partial path by its next angle interval. Each point
of the new set is the actual last unit vector of an extended path. -/
def extendPath (S : Set V) (D : AngleBand) : Set V :=
  {z | ‖z‖ = 1 ∧ ∃ y ∈ S, angle y z ∈ D.carrier}

def endpointVectors (x : V) (edges : List AngleBand) : Set V :=
  edges.foldl extendPath {x}

def endpointBand (edges : List AngleBand) : AngleBand :=
  edges.foldl AngleBand.append AngleBand.origin

/-- The full interval is attained by actual unit vectors in the given
ambient space for a path of any finite length, including the empty path. -/
theorem path_endpoint_interval [FiniteDimensional ℝ V] (hd : 3 ≤ Module.finrank ℝ V)
    (x : V) (hx : ‖x‖ = 1) (edges : List AngleBand) :
    angle x '' endpointVectors x edges = (endpointBand edges).carrier := by
  suffices (∀ z ∈ endpointVectors x edges, ‖z‖ = 1) ∧
      angle x '' endpointVectors x edges = (endpointBand edges).carrier from this.2
  induction edges using List.reverseRecOn with
  | nil =>
    have hx₀ : x ≠ 0 := fun h => by simp [h] at hx
    simp [endpointVectors, endpointBand, AngleBand.origin, AngleBand.carrier, hx, hx₀]
  | append_singleton edges D ih =>
    simp only [endpointVectors, endpointBand, List.foldl_append, List.foldl_cons, List.foldl_nil]
    change (∀ z ∈ extendPath (endpointVectors x edges) D, ‖z‖ = 1) ∧
      angle x '' extendPath (endpointVectors x edges) D = ((endpointBand edges).append D).carrier
    refine ⟨fun _ h => h.1, ?_⟩
    ext γ
    rw [AngleBand.mem_append_iff]
    constructor
    · rintro ⟨z, ⟨_, y, hy, hθ⟩, rfl⟩
      exact ⟨angle x y, ih.2 ▸ mem_image_of_mem _ hy, angle y z, hθ, triangleAngles_of_vectors _ _ _⟩
    · rintro ⟨α, hα, θ, hθ, hγ⟩
      obtain ⟨y, hy, rfl⟩ := ih.2.symm ▸ hα
      have hband := (AngleBand.mem_append_iff (endpointBand edges) D γ).2 ⟨_, hα, _, hθ, hγ⟩
      obtain ⟨z, hz, hyz, hxz⟩ := (spherical_step_iff hd hx (ih.1 y hy)
        (AngleBand.mem_unit hθ) (AngleBand.mem_unit hband)).2 hγ
      exact ⟨z, ⟨hz, y, hy, hyz ▸ hθ⟩, hxz⟩

end GradientSelection.Forest
