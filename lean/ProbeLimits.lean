module

public import ProbeLimits.Direction
public import ProbeLimits.Transcripts
public import ProbeLimits.Exchange.Geometry
public import ProbeLimits.Limits
public import ProbeLimits.Boundary
public import ProbeLimits.Accounting
public import ProbeLimits.Pilot
public import ProbeLimits.Coverage

/-! Sharp diagnostic limits on the actual gradient panels. The entry point
`ProbeLimits.sharp_probe_limits` joins the four IsLeast statements.
`ProbeLimits.Pilot.uniform_pilot` covers the distinct 32-row rule.
`ProbeLimits.Coverage.sharp_coverage` adds a promise on excellent directions. -/
