module

public import KVReads.Halfspace.Geometry.Dual

/-! The one-coordinate six-row fixture in Section 5, including the extra zero. -/

@[expose] public section

namespace KVReads.Halfspace.Geometry.Example

def key (a : ℤ) : Key 1 := fun _ => a

def rows (i : Fin 6) : Key 1 := key (![-1, -1, 0, 1, 1, 1] i)

def changed (i : Fin 6) : Key 1 := key (![-1, -1, 0, 0, 1, 1] i)

def sample : List (Key 1) := [key (-1), key 1]

end KVReads.Halfspace.Geometry.Example
