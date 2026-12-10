# Scientific level-set surface extraction

## Production method

MaCRUISEplus calls the VandyCRUISE `GetMeshSurfaceFromLevelSet` wrapper, which calls JIST `IsoSurfaceOnGrid.solveOriginal` with connectivity 18, iso-level zero, and `inclusive=false`. Python production extraction uses a compact 256-case table generated from that supplied Java implementation. It preserves the selected near-zero perturbation, 18/6 case templates, grid-edge interpolation, shared-edge vertex IDs, source traversal order, and face winding. The Java harness is used only for development validation; runtime extraction is Python-native and does not depend on Java or scikit-image.

`pymacruise.surfaces.extract_levelset_surface` normalizes non-RAS input axes with a warning, applies the source perturbation and source-derived templates, and transforms voxel vertices through the complete normalized NIfTI affine. `SurfaceMesh` coordinates and exported legacy VTK `POLYDATA` are RAS+ millimetres. LPS VTK inputs are converted with a warning and reversed face winding; untagged legacy VTK requires an explicit input frame.

## Validation

The selected Java implementation generated all 256 corner-sign patterns used by the Python table. The exhaustive and saved-volume checks show exact ordered triangle connectivity; paired coordinates differ only by floating point rounding (maximum **7.15×10⁻⁶ mm** in the saved base and PLUS surfaces). See [the case-template port report](reports/jist-connectivity18-case-template-port-2026-10-08.md).

The corrected terminal synthetic PLUS case also compares Java JIST and the Python production extractor on identical level-set arrays. Each of the three meshes has identical topology and face connectivity in both results. Both show four connected components and Euler characteristic −8, confirming that those surface properties originate in the level sets for this case. See [the terminal comparison](reports/plus-terminal-jist-surface-comparison-2026-10-12.md).

Synthetic analytic checks cover spheres and ellipsoids, including closed two-manifold edges, Euler characteristic, winding, millimetre bounds, oblique affine handling, RAS normalization, LPS conversion, and VTK round trips. Historical scikit-image comparisons remain useful for documenting the rejected alternative but do not describe the production method.

## Surface I/O

New BASE and PLUS runs and standalone BASE surface exports default to
compressed VTK XML (`.vtp`).

| `--surface-format` | Extension | Encoding |
| --- | --- | --- |
| `vtp` | `.vtp` | VTK XML PolyData with zlib-compressed binary arrays and float64 coordinates and vertex measurements |
| `vtk` | `.vtk` | ASCII legacy VTK PolyData |
| `vtk.gz` | `.vtk.gz` | The same legacy VTK text in a gzip wrapper, a non-standard VTK file format |
| `gii` | `.gii` | GIFTI, with float32 coordinates and support for GIFTI intents, labels, and metadata |

### Change the output format

Pass `--surface-format vtk`, `--surface-format vtk.gz`, or
`--surface-format gii` to `base-run`, `base-resume-from-toads`,
`base-surface-thickness`, `base-native-export`, `plus-run`, or `plus-full-run`.
Omit the flag to use VTP for new runs. Use `--help` on any of those commands
to see the choices.

For `workflow-run --config config.json`, add the setting to the existing
`run_options` object. In a BASE config, use
`"run_options": {"surface_format": "vtk.gz"}`. In a PLUS config, use
`"run_options": {"plus": {"surface_format": "vtk.gz"}}`. Keep any other
options already in those objects.

Resuming an existing run uses its recorded format. Older checkpoints without
a format entry use `.vtk`. To change the format of finished surfaces, convert
them directly. The filename extension also selects the format for
`surface-extract` and `thickness-surface`.

```sh
pymacruise surface-convert --input inner_surface_thickness.vtp \
  --output inner_surface_thickness.vtk.gz
```

For a viewer that expects plain legacy VTK, use `.vtk` or decompress
`.vtk.gz` with `gunzip -k inner_surface_thickness.vtk.gz`.

### Coordinates and vertex data

The VTP writer records RAS+ millimetres in VTK `FieldData`. For external VTK
files without a frame tag, pass `--input-frame RAS` or `--input-frame LPS`
during conversion or inspection. The VTP reader accepts single-piece
triangular PolyData with ASCII, binary, or appended numeric arrays using
zlib or no compression. See [GIFTI surfaces and measurements](gifti.md) for
GIFTI-specific metadata and precision. Mesh I/O and closest-point thickness
run without a VTK or PyVista installation.
