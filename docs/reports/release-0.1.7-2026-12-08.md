# PyMaCRUISE 0.1.7 release notes — 2026-12-08

Version 0.1.7 has two fixes since the 0.1.6 tester release. It changes no numerical
algorithm or default, so BASE outputs from runs that completed under 0.1.6 stay valid.
`pymacruise --version` and provenance sidecars now report 0.1.7. Runs from 0.1.6 and
0.1.7 can no longer be confused.

## Input affine tolerance (9a395a74)

Some brain masks and MaSeg label images have affines that differ from the T1 by about
1.5e-5. Such inputs passed the 1e-4 grid check but failed a stricter 1e-5 check after
orientation-only conversion. `base-run` then rejected valid inputs before processing,
which happened most often with oblique scans. Inputs within the 1e-4 grid tolerance now
adopt the T1 affine exactly. Voxel data is unchanged, and the adjustment is recorded in
`run.json` under `input_affine_harmonization`. Larger mismatches are still rejected.

`--resume` now starts a fresh run when the output folder has no `run.json`. Without
`--resume`, an existing run is refused with a one-line message naming its status (exit
status 2), not a traceback. The tester launcher (`run-base.py`) behaves the same way.

**Who should rerun:** testers whose 0.1.6 run was rejected at input validation with an
affine-mismatch error. Rerun into a new output folder.

## Original-compatible thickness summary (314944ad)

The original MaCRUISE reports `mean_thickness` as the mean over all inner-surface
vertices of the one-sided closest-point distance from inner to outer surface.
PyMaCRUISE's summary reported only the symmetric mean over nonzero vertices, which is
10–16 % lower on real brains. `thickness_summary.json` now also writes
`surface_thickness_inner_to_outer`, matching the original's definition. The symmetric
`surface_thickness` entry is kept. PLUS thickness metrics gain `surface_inner_to_outer`.
`scripts/compare_external_base_run.py` and `compare_external_plus_run.py` now compare the
original's `whole_thickness` with this one-sided quantity. The per-vertex
`distance_inner_to_outer_mm` field of `inner_surface_thickness.vtk` is unchanged.

**Who should rerun:** nobody. Recompute or re-read the one-sided mean from existing
`inner_surface_thickness.vtk` outputs when comparing thickness with the original.

## Upgrading

Reinstall the package (`pip install -e .` for a source checkout, or the 0.1.7 wheel) so
that the installed metadata reports 0.1.7.
