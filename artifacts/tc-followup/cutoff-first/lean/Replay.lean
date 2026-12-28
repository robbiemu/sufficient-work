import AngleGate

open AngleGate

/-- Missing triples use negative energy. Valid reports have a positive visible norm. -/
private def requests : List Int → Option (List Request)
  | [] => some []
  | a :: d :: v :: rest => do
    let tail ← requests rest
    let result : Option Stage := if v < 0 then none else some ⟨a,d,v⟩
    return (fun _ => result) :: tail
  | _ => none

private def replay (line : String) : IO Unit := do
  let some values := (line.trimAscii.toString.splitOn " ").mapM String.toInt?
    | throw (IO.userError "malformed integer")
  let b :: t :: a :: d :: rest := values
    | throw (IO.userError "missing full input")
  let some rs := requests rest | throw (IO.userError "incomplete triple")
  unless 0 < b && 0 < t && 0 < d do throw (IO.userError "invalid target")
  for r in rs do
    if let some s := r () then
      let z := a-s.dot
      let v := d-s.norm
      unless 0 ≤ v && z*z ≤ s.remaining*v do throw (IO.userError "invalid Gram")
  let result := scan b t (fun _ => exact b t a d) rs
  IO.println s!"{result.accept} {result.paidFull} {result.visited}"

def main : IO Unit := do
  let input ← IO.getStdin
  repeat
    let line ← input.getLine
    if line.isEmpty then break
    replay line
