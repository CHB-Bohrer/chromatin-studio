# 1 kb clock for the `jusuf2026_1kb` preset (2026-11-30)

Compact outputs of the Fbn2 RAD21-2h fit of the bare 1 kb Jusuf polymer (no extrusion, E-P or marks) in this engine. The method, numbers and interpretation are in [docs/JUSUF2026.md](../../../docs/JUSUF2026.md#this-engines-1-kb-clock-fitted-2026-11-30-owners-pc-not-yet-accepted).

- `clock-report.json`: stationarity, ⟨R²⟩ at 515 beads and ⟨R²(s)⟩ scaling, length, time, fit diagnostics, replica and half-block bootstraps, window sensitivity, holdout (no refit), and the single-bead MSD at 0.05–0.5 s.
- `dtcheck-1kb.json`: dt 0.002 against dt 0.004, replica 0, 40,000 reduced units each.

Run data (trajectories, the frozen source `228a5ba`, runner and analysis scripts) stay outside the repository in the data folder named in the machine's `LOCAL_DATA.md`. Status: not an accepted clock. The 515 kb pair is confinement-limited in this one-unit preset.
