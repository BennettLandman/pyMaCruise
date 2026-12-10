"""Restartable base MaCRUISE workflow orchestration.

This module composes existing stage CLIs. It adds checkpointing, provenance,
and stage contracts; it does not replace any image-processing algorithm.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from contextlib import redirect_stderr, redirect_stdout
import hashlib
import io
import json
from pathlib import Path
import re
import shutil
from typing import Any
import uuid

import nibabel as nib
import numpy as np

from pymacruise.cli import main as cli_main
from pymacruise.contracts import has_finite_integer_values
from pymacruise.image_io import (
    is_axis_aligned_ras_grid,
    normalize_image_to_ras,
    orient_to_ras_without_obliquity,
    regrid_to_orthogonal_ras,
    save_nifti_ras,
)
from pymacruise.surfaces import BASE_SURFACE_STEMS, resolve_surface_format


# Same-grid inputs whose affines agree with the T1 within this absolute
# tolerance are accepted and stamped with the T1 affine; anything further apart
# is a different grid and is rejected.
INPUT_GRID_AFFINE_ATOL = 1e-4


class RunExistsError(FileExistsError):
    """An output directory already holds a run and ``resume`` was not requested."""


def _adopt_reference_affine(
    image: nib.spatialimages.SpatialImage,
    reference: nib.spatialimages.SpatialImage,
) -> nib.spatialimages.SpatialImage:
    """Return ``image`` voxels unchanged on exactly the ``reference`` affine.

    Callers must already have verified that both images share the grid within
    :data:`INPUT_GRID_AFFINE_ATOL`. Writers round header affines independently,
    so masks and labels derived from a T1 often differ from it by ~1e-5 mm;
    stamping the T1 affine keeps every downstream same-grid check exact.
    """
    data = np.asanyarray(image.dataobj)
    header = image.header.copy()
    header.set_data_dtype(data.dtype)
    header.set_slope_inter(None, None)
    output = nib.Nifti1Image(data, reference.affine, header=header)
    if isinstance(reference, (nib.Nifti1Image, nib.Nifti2Image)):
        _, qcode = reference.get_qform(coded=True)
        _, scode = reference.get_sform(coded=True)
    else:
        qcode, scode = 0, 1
    output.set_qform(reference.affine if qcode else None, code=int(qcode), strip_shears=True)
    output.set_sform(reference.affine, code=int(scode) if scode else 1)
    if not np.array_equal(output.affine, reference.affine):
        raise ValueError("Could not stamp the T1 affine onto a same-grid input")
    return output


class _TeeTextIO:
    """Capture stage output in memory while persisting it as the stage runs."""

    def __init__(self, capture: io.StringIO, log: Any) -> None:
        self.capture = capture
        self.log = log

    def write(self, text: str) -> int:
        self.capture.write(text)
        written = self.log.write(text)
        self.log.flush()
        return written

    def flush(self) -> None:
        self.capture.flush()
        self.log.flush()


@dataclass(frozen=True)
class BaseRunOptions:
    """Full selected-source BASE profile, with explicit caller overrides."""

    regrid_inputs: bool = False
    n4_estimation_mask: str = "all"
    registration_levels: int = 4
    registration_iterations: int = 50
    post_refresh_registration_iterations: int = 5
    registration_max_iterations: int = 5
    toads_iterations: int = 50
    toads_axis_order: str = "LPS"
    dura_iterations: int = 5
    dura_membership_level: float = 0.3
    crop_edge_width: int = 5
    ace_diffusion_iterations: int = 25
    gvf_iterations: int = 200
    # ``tgdm_iterations`` remains the compatibility value for existing JSON
    # configurations. An explicitly supplied per-surface count takes precedence;
    # without either override, use the source's independent 6/4/7 schedule.
    tgdm_iterations: int | None = None
    tgdm_initial_iterations: int | None = None
    tgdm_inner_iterations: int | None = None
    tgdm_central_iterations: int | None = None
    wm_iso_level: float = 0.5
    ace_use_updated_csf_in_ace: int = 2
    source_faithful_refinement: bool = True
    surface_format: str | None = None

    def effective_tgdm_iterations(self) -> tuple[int, int, int]:
        """Resolve per-surface overrides, common override, then source defaults."""
        return tuple(
            int(value if value is not None else
                self.tgdm_iterations if self.tgdm_iterations is not None else default)
            for value, default in zip(
                (self.tgdm_initial_iterations, self.tgdm_inner_iterations,
                 self.tgdm_central_iterations),
                (6, 4, 7),
                strict=True,
            )
        )


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _json_hash(value: Any) -> str:
    return hashlib.sha256(
        json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    ).hexdigest()


def _find_atlas_conversion_audit(atlas_root: Path) -> Path | None:
    """Find the conversion audit using the same nearest-ancestor rule as TOADS."""
    return next(
        (
            parent / "CONVERSION_AUDIT.json"
            for parent in (atlas_root, *atlas_root.parents)
            if (parent / "CONVERSION_AUDIT.json").is_file()
        ),
        None,
    )


def _implementation_signature(source_root: Path | None = None) -> str:
    """Fingerprint packaged Python code so resume never trusts stale stages.

    Stage inputs and options alone cannot distinguish outputs made before a
    source change. Hash sorted module paths and contents; this also works from
    an installed wheel where the package lives outside the project checkout.
    """
    root = Path(source_root) if source_root is not None else Path(__file__).resolve().parent
    sources = sorted(root.rglob("*.py"))
    if not sources:
        raise RuntimeError(f"No Python implementation files found beneath {root}")
    return _json_hash([
        {"path": path.relative_to(root).as_posix(), "sha256": _sha256(path)}
        for path in sources
    ])


def _write_manifest(path: Path, manifest: dict[str, Any]) -> None:
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(manifest, indent=2, sort_keys=True, allow_nan=False) + "\n")
    tmp.replace(path)


def _output_records(
    paths: list[Path],
    reference: nib.spatialimages.SpatialImage,
    *,
    require_reference_grid: bool = True,
    require_ras: bool = True,
) -> list[dict[str, Any]]:
    records = []
    for path in paths:
        if not path.is_file() or path.is_symlink():
            raise RuntimeError(f"Stage did not create a regular output file: {path}")
        if path.name.lower().endswith(".nii.gz"):
            image = nib.load(str(path))
            if not isinstance(image, (nib.Nifti1Image, nib.Nifti2Image)):
                raise RuntimeError(f"Stage output is not NIfTI: {path}")
            if len(image.shape) not in (3, 4):
                raise RuntimeError(f"Stage output is not 3D or component-last 4D NIfTI: {path}")
            if require_reference_grid and (
                image.shape != reference.shape
                or not np.allclose(image.affine, reference.affine, rtol=0, atol=1e-4)
            ):
                raise RuntimeError(f"Stage output is not on the native grid: {path}")
            if require_ras and nib.aff2axcodes(image.affine) != ("R", "A", "S"):
                raise RuntimeError(f"Stage output is not RAS: {path}")
            values = np.asanyarray(image.dataobj)
            if not np.issubdtype(values.dtype, np.number) or not np.isfinite(values).all():
                raise RuntimeError(f"Stage output has nonfinite or nonnumeric voxels: {path}")
        record = {"path": str(path.resolve()), "sha256": _sha256(path), "bytes": path.stat().st_size}
        if path.name.lower().endswith(".nii.gz"):
            record["shape"] = [int(size) for size in image.shape]
            record["axis_codes"] = list(nib.aff2axcodes(image.affine))
        records.append(record)
    return records


def _stage_is_valid(record: dict[str, Any] | None, dependency_signature: str | None = None) -> bool:
    if not record or record.get("status") != "complete" or not record.get("outputs"):
        return False
    if dependency_signature is not None and record.get("dependency_signature") != dependency_signature:
        return False
    for output in record["outputs"]:
        path = Path(output["path"])
        if not path.is_file() or path.is_symlink() or _sha256(path) != output["sha256"]:
            return False
    return True


def _toads_telemetry(text: str) -> dict[str, Any] | None:
    match = re.search(
        r"iterations=(\d+), .*?terminal_energy_ratio=([-+0-9.eE]+), "
        r"energy_threshold_reached=(true|false), iteration_limit_reached=(true|false)",
        text,
    )
    if match is None:
        return None
    return {
        "iterations": int(match.group(1)),
        "terminal_energy_ratio": float(match.group(2)),
        "energy_threshold_reached": match.group(3) == "true",
        "iteration_limit_reached": match.group(4) == "true",
    }


def _materialize_dura_atlas(source_descriptor: Path, destination: Path) -> Path:
    """Copy a descriptor and its image assets, applying wrapper tissue names.

    The TOADS source itself does not need this rename; the Dura/CRUISE output
    adapter classifies tissue products by these names. Copying keeps the run
    self-contained and leaves the supplied atlas untouched.
    """
    source_root = source_descriptor.parent.resolve()
    destination.mkdir(parents=True, exist_ok=True)
    text = source_descriptor.read_text(encoding="utf-8")
    mapping = {
        "Csf1": "SulcalCSF", "Csf2": "Ventricles",
        "Gm1": "CerebellarGM", "Gm2": "CerebralGM", "Gm3": "Caudate",
        "Gm4": "Thalamus", "Gm5": "Putamen",
        "Wm1": "Brainstem", "Wm2": "CerebellarWM", "Wm3": "CerebralWM",
    }
    source_names = set(mapping)
    output_names = set(mapping.values())
    present = {
        line.partition(":")[2].strip()
        for line in text.splitlines()
        if line.startswith("Structure:")
    }
    if source_names <= present:
        for old, new in mapping.items():
            text = text.replace(old, new)
    elif not output_names <= present:
        missing = sorted(output_names - present)
        raise ValueError(
            "Base atlas must provide the selected ten Dura tissue structures; "
            "missing " + ", ".join(missing)
        )
    for line in source_descriptor.read_text(encoding="utf-8").splitlines():
        if not line.startswith("File:"):
            continue
        relative = Path(line.partition(":")[2].strip())
        if relative.is_absolute() or ".." in relative.parts:
            raise ValueError(f"Unsafe atlas asset path in descriptor: {relative}")
        source = (source_root / relative).resolve()
        if not source.is_relative_to(source_root) or not source.is_file():
            raise FileNotFoundError(f"Missing or unsafe atlas asset: {source}")
        target = destination / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        if target.exists():
            if _sha256(target) != _sha256(source):
                raise ValueError(f"Existing run atlas resource differs from input: {target}")
        else:
            shutil.copy2(source, target)
    audit_source = _find_atlas_conversion_audit(source_root)
    if audit_source is not None:
        try:
            audit = json.loads(audit_source.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as exc:
            raise ValueError(f"Cannot read atlas conversion audit {audit_source}: {exc}") from exc
        audit_root = audit_source.parent.resolve()
        prefix = source_root.relative_to(audit_root)
        if prefix.parts:
            for row in audit.get("images", []):
                relative = Path(str(row.get("nifti_output", "")))
                try:
                    row["nifti_output"] = relative.relative_to(prefix).as_posix()
                except ValueError:
                    # The audit can cover sibling atlases. Only paths under
                    # the copied descriptor root are used by this run.
                    continue
        audit_target = destination / "CONVERSION_AUDIT.json"
        audit_bytes = (json.dumps(audit, indent=2, sort_keys=True) + "\n").encode("utf-8")
        if audit_target.exists():
            if audit_target.read_bytes() != audit_bytes:
                raise ValueError(f"Existing run atlas audit differs from source: {audit_target}")
        else:
            tmp = audit_target.with_suffix(".json.tmp")
            tmp.write_bytes(audit_bytes)
            tmp.replace(audit_target)
    target_descriptor = destination / source_descriptor.name
    desired_bytes = text.encode("utf-8")
    if target_descriptor.exists():
        if target_descriptor.read_bytes() != desired_bytes:
            raise ValueError(f"Existing derived atlas descriptor differs from expected content: {target_descriptor}")
    else:
        tmp = target_descriptor.with_suffix(target_descriptor.suffix + ".tmp")
        tmp.write_bytes(desired_bytes)
        tmp.replace(target_descriptor)
    return target_descriptor


def run_base_workflow(
    *,
    t1_path: str | Path,
    brain_mask_path: str | Path,
    atlas_descriptor: str | Path,
    maseg_path: str | Path,
    output_dir: str | Path,
    options: BaseRunOptions = BaseRunOptions(),
    resume: bool = False,
) -> Path:
    """Run N4 → TOADS → Dura → TOADS → optional MaSeg cleanup → CRUISE.

    A stage is skipped only when its complete output set still matches the
    recorded SHA-256 values and the run input/configuration signature matches.
    A failed/incomplete attempt is preserved; retry uses a fresh attempt
    directory, making interruption recovery non-destructive.
    """
    t1_path = Path(t1_path).expanduser().resolve()
    brain_mask_path = Path(brain_mask_path).expanduser().resolve()
    atlas_descriptor = Path(atlas_descriptor).expanduser().resolve()
    output_dir = Path(output_dir).expanduser().resolve()
    maseg_path = Path(maseg_path).expanduser().resolve()
    inputs = {"t1": t1_path, "brain_mask": brain_mask_path, "atlas_descriptor": atlas_descriptor}
    inputs["maseg"] = maseg_path
    for role, path in inputs.items():
        if not path.is_file() or path.is_symlink():
            raise FileNotFoundError(f"Missing regular {role} input: {path}")
    if not t1_path.name.lower().endswith(".nii.gz") or not brain_mask_path.name.lower().endswith(".nii.gz"):
        raise ValueError("T1 and brain-mask inputs must be .nii.gz")
    if not maseg_path.name.lower().endswith(".nii.gz"):
        raise ValueError("MaSeg input must be .nii.gz")
    raw_reference = nib.load(str(t1_path))
    raw_mask = nib.load(str(brain_mask_path))
    reference = normalize_image_to_ras(raw_reference, source_name="base workflow T1")
    mask = normalize_image_to_ras(raw_mask, source_name="base workflow brain mask")
    if reference.shape != mask.shape or not np.allclose(
        reference.affine, mask.affine, rtol=0, atol=INPUT_GRID_AFFINE_ATOL
    ):
        raise ValueError("Brain mask must match the input T1 grid")
    raw_maseg = nib.load(str(maseg_path))
    maseg_image = normalize_image_to_ras(raw_maseg, source_name="base workflow MaSeg")
    maseg_values = np.asanyarray(maseg_image.dataobj)
    if maseg_image.shape != reference.shape or not np.allclose(
        maseg_image.affine, reference.affine, rtol=0, atol=INPUT_GRID_AFFINE_ATOL
    ):
        raise ValueError("MaSeg input must match the input T1 grid")
    # Within tolerance, stamp the T1 affine onto the mask and MaSeg so that
    # orientation-only conversion and the stage CLIs see one exact grid.
    affine_harmonization: dict[str, float] = {}
    for role, image in (("brain_mask", mask), ("maseg", maseg_image)):
        if not np.array_equal(image.affine, reference.affine):
            affine_harmonization[role] = float(np.max(np.abs(image.affine - reference.affine)))
    if affine_harmonization:
        print(
            "Base workflow: adopting the T1 affine for "
            + ", ".join(
                f"{role} (max |difference| {difference:.3g})"
                for role, difference in affine_harmonization.items()
            )
            + "; voxel data are unchanged."
        )
        if "brain_mask" in affine_harmonization:
            mask = _adopt_reference_affine(mask, reference)
        if "maseg" in affine_harmonization:
            maseg_image = _adopt_reference_affine(maseg_image, reference)
    if not has_finite_integer_values(maseg_values):
        raise ValueError("MaSeg input must contain finite integer labels")
    if not reference.shape or len(reference.shape) != 3:
        raise ValueError("Input T1 must be a 3D image")
    atlas_assets: list[Path] = []
    atlas_root = atlas_descriptor.parent.resolve()
    for line in atlas_descriptor.read_text(encoding="utf-8").splitlines():
        if line.startswith("File:"):
            relative = Path(line.partition(":")[2].strip())
            if relative.is_absolute() or ".." in relative.parts:
                raise ValueError(f"Unsafe atlas asset path in descriptor: {relative}")
            asset = (atlas_root / relative).resolve()
            if not asset.is_relative_to(atlas_root) or not asset.is_file():
                raise FileNotFoundError(f"Missing or unsafe atlas asset: {asset}")
            atlas_assets.append(asset)
    if not atlas_assets:
        raise ValueError("Atlas descriptor does not reference any asset files")
    atlas_conversion_audit = _find_atlas_conversion_audit(atlas_root)

    settings = asdict(options)
    surface_format = resolve_surface_format(settings.pop("surface_format"))
    membership_level = settings.pop("dura_membership_level")
    count_values = [
        value for key, value in settings.items()
        if key not in {
            "wm_iso_level", "ace_use_updated_csf_in_ace", "source_faithful_refinement",
            "regrid_inputs",
            "toads_axis_order",
            "n4_estimation_mask",
        }
        and value is not None
    ]
    if any(
        isinstance(value, bool) or not isinstance(value, int) or value < 1
        for value in count_values
    ):
        raise ValueError("All base workflow iteration/count options must be positive integers")
    if not np.isfinite(membership_level) or not 0.0 <= membership_level <= 1.0:
        raise ValueError("Dura membership level must be finite and in [0, 1]")
    if not np.isfinite(options.wm_iso_level) or not 0.0 < options.wm_iso_level < 1.0:
        raise ValueError("WM iso level must be finite and strictly between 0 and 1")
    if (
        isinstance(options.ace_use_updated_csf_in_ace, bool)
        or not isinstance(options.ace_use_updated_csf_in_ace, int)
        or options.ace_use_updated_csf_in_ace not in (0, 1, 2, 3)
    ):
        raise ValueError("ACE updated-CSF mode must be one of 0, 1, 2, or 3")
    if not isinstance(options.source_faithful_refinement, bool):
        raise ValueError("source_faithful_refinement must be boolean")
    if not isinstance(options.regrid_inputs, bool):
        raise ValueError("regrid_inputs must be boolean")
    if options.toads_axis_order not in {"RAS", "LPS"}:
        raise ValueError("toads_axis_order must be RAS or LPS")
    if options.n4_estimation_mask not in {"all", "legacy-otsu"}:
        raise ValueError("n4_estimation_mask must be all or legacy-otsu")
    # Persist resolved phase counts only after validating the caller's values.
    settings.update(zip(
        ("tgdm_initial_iterations", "tgdm_inner_iterations", "tgdm_central_iterations"),
        options.effective_tgdm_iterations(), strict=True,
    ))
    signature_payload = {
        "schema_version": 1,
        "spatial_convention": "RAS",
        "inputs": {name: {"path": str(path), "sha256": _sha256(path)} for name, path in inputs.items()},
        "atlas_assets": [{"path": str(path), "sha256": _sha256(path)} for path in atlas_assets],
        "atlas_conversion_audit": (
            None
            if atlas_conversion_audit is None
            else {
                "path": str(atlas_conversion_audit),
                "sha256": _sha256(atlas_conversion_audit),
            }
        ),
        "options": settings,
    }
    signature = _json_hash(signature_payload)
    implementation_signature = _implementation_signature()
    output_dir.mkdir(parents=True, exist_ok=True)
    manifest_path = output_dir / "run.json"
    if manifest_path.exists() and not resume:
        try:
            previous_status = json.loads(manifest_path.read_text(encoding="utf-8")).get("status")
        except (OSError, ValueError):
            previous_status = None
        state = {
            "complete": "a completed run",
            "running": "a run that was started but did not finish (or is still running)",
            "failed": "a run that stopped with an error",
        }.get(previous_status, "an earlier run")
        raise RunExistsError(
            f"{output_dir} already holds {state} ({manifest_path.name}). "
            "Rerun the same command with --resume to continue it, "
            "or choose a new --output-dir for an independent run."
        )

    regridded_resources: list[dict[str, Any]] = []
    orientation_only_resources: list[dict[str, Any]] = []
    harmonized_resources: list[dict[str, Any]] = []
    if options.regrid_inputs and not is_axis_aligned_ras_grid(reference):
        print(
            "Base workflow: regridding oblique RAS T1, brain mask, and MaSeg "
            "to an orthogonal RAS grid (intensity linear; mask/labels nearest neighbor)."
        )
        orthogonal_t1 = regrid_to_orthogonal_ras(reference, interpolation_order=1)
        orthogonal_mask = regrid_to_orthogonal_ras(
            mask, reference=orthogonal_t1, interpolation_order=0
        )
        orthogonal_maseg = regrid_to_orthogonal_ras(
            maseg_image, reference=orthogonal_t1, interpolation_order=0
        )
        regridded_dir = output_dir / "resources" / "regridded-inputs"
        regridded_dir.mkdir(parents=True, exist_ok=True)
        regridded_paths = {
            "t1": regridded_dir / "T1.nii.gz",
            "brain_mask": regridded_dir / "BrainMask.nii.gz",
            "maseg": regridded_dir / "MaSeg.nii.gz",
        }
        for role, image in (
            ("t1", orthogonal_t1),
            ("brain_mask", orthogonal_mask),
            ("maseg", orthogonal_maseg),
        ):
            save_nifti_ras(image, regridded_paths[role])
            regridded_resources.append(
                {
                    "path": str(regridded_paths[role]),
                    "sha256": _sha256(regridded_paths[role]),
                }
            )
        t1_path = regridded_paths["t1"]
        brain_mask_path = regridded_paths["brain_mask"]
        maseg_path = regridded_paths["maseg"]
        reference = normalize_image_to_ras(orthogonal_t1, source_name="regridded base T1")
        mask = normalize_image_to_ras(orthogonal_mask, source_name="regridded brain mask")
        maseg_image = normalize_image_to_ras(orthogonal_maseg, source_name="regridded MaSeg")
    elif not options.regrid_inputs:
        orientation_images = {
            "t1": orient_to_ras_without_obliquity(reference, source_name="base workflow T1"),
            "brain_mask": orient_to_ras_without_obliquity(mask, source_name="base workflow brain mask"),
            "maseg": orient_to_ras_without_obliquity(maseg_image, source_name="base workflow MaSeg"),
        }
        needs_orientation_only = any(
            not is_axis_aligned_ras_grid(image)
            for image in (raw_reference, raw_mask, raw_maseg)
        )
        # Cardinal LPS/other inputs may already be axis aligned after in-memory
        # normalization, but the stage CLIs read paths, so materialize that RAS
        # voxel ordering as well.
        needs_orientation_only = needs_orientation_only or any(
            nib.aff2axcodes(image.affine) != ("R", "A", "S")
            for image in (raw_reference, raw_mask, raw_maseg)
        )
        if needs_orientation_only:
            print(
                "Base workflow: using orientation-only RAS inputs (axis permutations/flips only; "
                "no interpolation; oblique direction cosines are discarded)."
            )
            oriented_dir = output_dir / "resources" / "orientation-only-inputs"
            oriented_dir.mkdir(parents=True, exist_ok=True)
            paths = {
                "t1": oriented_dir / "T1.nii.gz",
                "brain_mask": oriented_dir / "BrainMask.nii.gz",
                "maseg": oriented_dir / "MaSeg.nii.gz",
            }
            target = orientation_images["t1"]
            for role in ("brain_mask", "maseg"):
                image = orientation_images[role]
                if image.shape != target.shape or not np.allclose(image.affine, target.affine, rtol=0, atol=1e-5):
                    raise ValueError(f"{role} must match the T1 grid after orientation-only RAS conversion")
            for role, image in orientation_images.items():
                save_nifti_ras(image, paths[role])
                orientation_only_resources.append(
                    {"role": role, "path": str(paths[role]), "sha256": _sha256(paths[role])}
                )
            t1_path = paths["t1"]
            brain_mask_path = paths["brain_mask"]
            maseg_path = paths["maseg"]
            reference, mask, maseg_image = (
                orientation_images["t1"], orientation_images["brain_mask"], orientation_images["maseg"]
            )
    if affine_harmonization and not regridded_resources and not orientation_only_resources:
        # Stage CLIs read paths; give them the harmonized mask/MaSeg files.
        harmonized_dir = output_dir / "resources" / "affine-harmonized-inputs"
        harmonized_dir.mkdir(parents=True, exist_ok=True)
        if "brain_mask" in affine_harmonization:
            brain_mask_path = harmonized_dir / "BrainMask.nii.gz"
            save_nifti_ras(mask, brain_mask_path)
            harmonized_resources.append(
                {"role": "brain_mask", "path": str(brain_mask_path), "sha256": _sha256(brain_mask_path)}
            )
        if "maseg" in affine_harmonization:
            maseg_path = harmonized_dir / "MaSeg.nii.gz"
            save_nifti_ras(maseg_image, maseg_path)
            harmonized_resources.append(
                {"role": "maseg", "path": str(maseg_path), "sha256": _sha256(maseg_path)}
            )
    run_atlas = _materialize_dura_atlas(atlas_descriptor, output_dir / "resources" / "dura-atlas")
    materialized_audit = run_atlas.parent / "CONVERSION_AUDIT.json"
    if manifest_path.exists():
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        surface_format = resolve_surface_format(options.surface_format, existing_run=manifest)
        if manifest.get("run_signature") != signature:
            legacy_keys = (
                "schema_version",
                "spatial_convention",
                "inputs",
                "atlas_assets",
                "options",
            )
            audit_signature_migration = (
                "atlas_conversion_audit" not in manifest
                and all(manifest.get(key) == signature_payload.get(key) for key in legacy_keys)
            )
            if not audit_signature_migration:
                raise ValueError("Cannot resume: inputs or run settings differ from recorded manifest")
            manifest["previous_run_signature"] = manifest["run_signature"]
            manifest.update(signature_payload)
            manifest["run_signature"] = signature
            manifest.setdefault("history", []).append(
                {
                    "stage": "run-signature-migration",
                    "status": "invalidated",
                    "reason": "TOADS atlas conversion audit is now tracked as an input",
                }
            )
    else:
        if resume:
            print(f"Resume: no {manifest_path.name} in {output_dir}; starting a fresh run.")
        manifest = {
            **signature_payload,
            "surface_format": surface_format,
            "run_signature": signature,
            "implementation_signature": implementation_signature,
            "status": "running",
            "stages": {},
            "history": [],
            "workflow_scope": (
                "restartable base route with optional resampling or orientation-only RAS conversion; "
                "source equivalence not implied"
            ),
            "input_geometry_handling": (
                "resampled-to-orthogonal-RAS" if options.regrid_inputs
                else "axis-permute-flip-and-discard-obliquity-without-interpolation"
            ),
            "derived_resources": [
                {"path": str(run_atlas), "sha256": _sha256(run_atlas)},
                *regridded_resources,
                *orientation_only_resources,
                *harmonized_resources,
                *(
                    [{"path": str(materialized_audit), "sha256": _sha256(materialized_audit)}]
                    if materialized_audit.is_file()
                    else []
                ),
            ],
        }
        _write_manifest(manifest_path, manifest)
    manifest["surface_format"] = surface_format
    manifest["derived_resources"] = [
        {"path": str(run_atlas), "sha256": _sha256(run_atlas)},
        *regridded_resources,
        *orientation_only_resources,
        *harmonized_resources,
        *(
            [{"path": str(materialized_audit), "sha256": _sha256(materialized_audit)}]
            if materialized_audit.is_file()
            else []
        ),
    ]
    manifest["input_geometry_handling"] = (
        "resampled-to-orthogonal-RAS" if options.regrid_inputs
        else "axis-permute-flip-and-discard-obliquity-without-interpolation"
    )
    manifest["input_affine_harmonization"] = {
        "tolerance": INPUT_GRID_AFFINE_ATOL,
        "adopted_t1_affine_max_abs_difference": affine_harmonization,
    }
    if manifest.get("implementation_signature") != implementation_signature:
        previous_signature = manifest.get("implementation_signature")
        if previous_signature is not None:
            manifest["previous_implementation_signature"] = previous_signature
        manifest["implementation_signature"] = implementation_signature
        _write_manifest(manifest_path, manifest)

    # Use a new immutable attempt directory whenever a prior attempt did not
    # finish cleanly. This preserves partial products for diagnosis.
    def run_stage(
        name: str,
        outputs: list[Path],
        command: list[str],
        dependencies: list[Path],
        *,
        output_reference: nib.spatialimages.SpatialImage | None = None,
        require_ras: bool = True,
    ) -> None:
        dependency_signature = _json_hash({
            "implementation_signature": implementation_signature,
            "dependencies": [
                {"path": str(path.resolve()), "sha256": _sha256(path)}
                for path in dependencies
            ],
        })
        previous = manifest["stages"].get(name)
        if _stage_is_valid(previous, dependency_signature):
            print(f"Resume: verified {name}; skipping")
            return
        attempts = 1 + sum(item.get("stage") == name for item in manifest["history"])
        stage_root = output_dir / "stages" / name
        planned_stage_dir = stage_root / f"attempt-{attempts:02d}"
        stage_dir = planned_stage_dir
        while stage_dir.exists():
            # A process may have stopped after creating its attempt directory
            # but before recording a completed stage in run.json. Preserve that
            # partial attempt and choose a fresh directory on restart.
            attempts += 1
            stage_dir = output_dir / "stages" / name / f"attempt-{attempts:02d}"
        stage_dir.mkdir(parents=True, exist_ok=False)
        attempt_outputs = [
            stage_dir / path.relative_to(planned_stage_dir)
            if path.is_relative_to(planned_stage_dir)
            else path
            for path in outputs
        ]
        stdout_buffer, stderr_buffer = io.StringIO(), io.StringIO()
        log_path = stage_dir / "stage.log"
        try:
            with log_path.open("w", encoding="utf-8") as log_stream:
                with redirect_stdout(_TeeTextIO(stdout_buffer, log_stream)), redirect_stderr(stderr_buffer):
                    try:
                        exit_code = cli_main(command_for_dir(command, stage_dir))
                    except SystemExit as exc:
                        # argparse errors (including missing ANTsPy) raise
                        # SystemExit, which bypasses the stage's Exception
                        # handler. Surface the captured error and record the
                        # failed attempt instead of silently leaving it running.
                        detail = stderr_buffer.getvalue().strip()
                        raise RuntimeError(
                            f"Stage {name} exited with code {exc.code}"
                            + (f":\n{detail}" if detail else "")
                        ) from exc
                    if exit_code not in (None, 0):
                        raise RuntimeError(f"Stage {name} returned exit code {exit_code}")
                if stderr_buffer.getvalue():
                    log_stream.write("\n[stderr]\n")
                    log_stream.write(stderr_buffer.getvalue())
                    log_stream.flush()
            print(stdout_buffer.getvalue(), end="")
            records = _output_records(
                [*attempt_outputs, log_path], reference if output_reference is None else output_reference,
                require_reference_grid=name not in {"cruise-core", "base-tissue-preparation"},
                require_ras=require_ras,
            )
            if name == "base-tissue-preparation":
                cropped_names = (
                    "atlas_gm_cropped.nii.gz", "atlas_wm_cropped.nii.gz",
                    "atlas_mask_cropped.nii.gz", "atlas_brain_tissue_mask_cropped.nii.gz",
                    "toads_gm_cropped.nii.gz", "toads_wmfill_cropped.nii.gz",
                    "toads_mask_cropped.nii.gz", "boundary_csf_raw.nii.gz",
                    "boundary_csf_toads_cleaned.nii.gz", "boundary_csf.nii.gz",
                    "fused_gm.nii.gz",
                    "fused_wmfill.nii.gz", "fused_mask.nii.gz",
                )
                by_name = {Path(item["path"]).name: Path(item["path"]) for item in records}
                cropped_images = [nib.load(str(by_name[filename])) for filename in cropped_names]
                if any(
                    image.shape != cropped_images[0].shape
                    or not np.allclose(image.affine, cropped_images[0].affine, rtol=0, atol=1e-4)
                    for image in cropped_images[1:]
                ):
                    raise RuntimeError("MaSeg/TOADS cropped preparation maps do not share one RAS grid")
            if name == "cruise-core":
                by_name = {Path(item["path"]).name: Path(item["path"]) for item in records}
                for filename in ("inner.nii.gz", "central.nii.gz", "outer.nii.gz"):
                    image = nib.load(str(by_name[filename]))
                    if image.shape != reference.shape or not np.allclose(image.affine, reference.affine, rtol=0, atol=1e-4):
                        raise RuntimeError(f"CRUISE native output is not on the T1 grid: {filename}")
                crop_names = (
                    "gm_cropped.nii.gz", "wmfill_cropped.nii.gz", "wmmask_cropped.nii.gz",
                    "wmfill_topology_corrected.nii.gz", "ace_enhanced_gm.nii.gz",
                    "ace_skeleton.nii.gz", "ace_thinned_skeleton.nii.gz",
                )
                crop_images = [nib.load(str(by_name[filename])) for filename in crop_names]
                if any(image.shape != crop_images[0].shape or not np.allclose(image.affine, crop_images[0].affine, rtol=0, atol=1e-4) for image in crop_images[1:]):
                    raise RuntimeError("CRUISE cropped tissue/ACE outputs do not share one grid")
                gvf = nib.load(str(by_name["gvf.nii.gz"]))
                if gvf.shape != (*crop_images[0].shape, 3) or not np.allclose(gvf.affine, crop_images[0].affine, rtol=0, atol=1e-4):
                    raise RuntimeError("CRUISE GVF output does not share the cropped grid")
            stage_record: dict[str, Any] = {
                "status": "complete", "attempt": attempts,
                "outputs": records,
                "dependency_signature": dependency_signature,
                "command": command_for_dir(command, stage_dir),
            }
            if name in {"toads-first", "toads-second"}:
                telemetry = _toads_telemetry(stdout_buffer.getvalue())
                if telemetry is None:
                    raise RuntimeError(f"Could not record selected TOADS stop telemetry for {name}")
                stage_record["toads_stop"] = telemetry
                stage_record["converged"] = telemetry["energy_threshold_reached"]
            manifest["stages"][name] = stage_record
            manifest["history"].append({"stage": name, "attempt": attempts, "status": "complete"})
            _write_manifest(manifest_path, manifest)
            print(f"Stage check passed: {name} ({len(records)} outputs)")
        except Exception as exc:
            with log_path.open("a", encoding="utf-8") as log_stream:
                if stderr_buffer.getvalue():
                    log_stream.write("\n[stderr]\n")
                    log_stream.write(stderr_buffer.getvalue())
                log_stream.write(f"\n[exception] {type(exc).__name__}: {exc}\n")
            print(stdout_buffer.getvalue(), end="")
            manifest["status"] = "failed"
            manifest["stages"][name] = {"status": "failed", "attempt": attempts, "error": f"{type(exc).__name__}: {exc}"}
            manifest["history"].append({"stage": name, "attempt": attempts, "status": "failed"})
            _write_manifest(manifest_path, manifest)
            raise

    # Command output roots are fixed to each attempt directory. Resolve the
    # latest valid attempt by pointing the stable aliases at its products.
    def command_for_dir(command: list[str], stage_dir: Path) -> list[str]:
        return [arg.replace("{STAGE}", str(stage_dir)) for arg in command]

    def active_output(
        stage_name: str, relative: str, dependencies: list[Path] | None = None
    ) -> Path:
        record = manifest["stages"].get(stage_name)
        expected = None
        if dependencies is not None:
            expected = _json_hash({
                "implementation_signature": implementation_signature,
                "dependencies": [
                    {"path": str(path.resolve()), "sha256": _sha256(path)}
                    for path in dependencies
                ],
            })
        if _stage_is_valid(record, expected):
            match = next((Path(item["path"]) for item in record["outputs"] if Path(item["path"]).name == Path(relative).name), None)
            if match is not None:
                return match
        # current attempt path is predictable before it runs
        count = 1 + sum(item.get("stage") == stage_name for item in manifest["history"])
        return output_dir / "stages" / stage_name / f"attempt-{count:02d}" / relative

    # Source order is N4 on the acquisition, then conversion for TOADS. N4's
    # spline estimation must not use a previously deobliqued/resampled image.
    n4_dependencies = [inputs["t1"], t1_path]
    n4_command = ["n4", "--input", str(inputs["t1"]),
                  "--estimation-mask", options.n4_estimation_mask,
                  "--working-reference", str(t1_path), "--output", "{STAGE}/t1-n4.nii.gz"]
    if not options.regrid_inputs:
        n4_command.append("--orientation-only-working-grid")
    n4 = active_output("n4", "t1-n4.nii.gz", n4_dependencies)
    run_stage("n4", [n4], n4_command, n4_dependencies)
    n4 = active_output("n4", "t1-n4.nii.gz", n4_dependencies)

    preprocessing_dependencies = [n4, brain_mask_path]
    preprocessing_outputs = [
        active_output("base-preprocessing", name, preprocessing_dependencies)
        for name in ("t1-n4.nii.gz", "toads-mask.nii.gz", "provenance.json")
    ]
    run_stage("base-preprocessing", preprocessing_outputs, [
        "base-preprocessing", "--t1-n4", str(n4), "--brain-mask", str(brain_mask_path),
        "--output-dir", "{STAGE}", "--provenance", "{STAGE}/provenance.json",
    ], preprocessing_dependencies)
    # Source MultiAtlasStripping masks before axial interpolation. Keep its
    # ringing for TOADS and pass the same prepared intensity image to Dura.
    prepared_t1 = active_output("base-preprocessing", "t1-n4.nii.gz", preprocessing_dependencies)
    toads_mask = active_output("base-preprocessing", "toads-mask.nii.gz", preprocessing_dependencies)

    toads_common = [
        "--atlas-descriptor", str(run_atlas),
        "--source-axis-order", options.toads_axis_order,
        "--modality", "T1_MPRAGE",
        "--registration-levels", str(options.registration_levels),
        "--registration-iterations", str(options.registration_iterations),
        "--post-refresh-registration-iterations", str(options.post_refresh_registration_iterations),
        "--registration-max-iterations", str(options.registration_max_iterations),
        "--maximum-iterations", str(options.toads_iterations),
        "--convergence-threshold", "1e-4",
        "--maximum-distance", "1e-4",
    ]
    materialized_assets = [
        run_atlas.parent / asset.relative_to(atlas_root) for asset in atlas_assets
    ]
    atlas_dependencies = [run_atlas, *materialized_assets]
    if materialized_audit.is_file():
        atlas_dependencies.append(materialized_audit)
    first_dependencies = [prepared_t1, toads_mask, *atlas_dependencies]
    first_dura_files = [
        active_output("toads-first", "classification.nii.gz", first_dependencies),
        active_output("toads-first", "dura-inputs/t1-n4_wmfill.nii.gz", first_dependencies),
        active_output("toads-first", "dura-inputs/t1-n4_gm.nii.gz", first_dependencies),
        active_output("toads-first", "dura-inputs/t1-n4_wmmask.nii.gz", first_dependencies),
        active_output("toads-first", "dura-inputs/t1-n4_csf.nii.gz", first_dependencies),
    ]
    run_stage("toads-first", first_dura_files, [
        "toads-loop", "--t1-n4", str(prepared_t1), "--brain-mask", str(toads_mask),
        "--output", "{STAGE}/classification.nii.gz", "--dura-output-dir", "{STAGE}/dura-inputs",
        *toads_common,
    ], first_dependencies)
    first_label = active_output("toads-first", "classification.nii.gz")
    first_outputs = manifest["stages"]["toads-first"]["outputs"]
    first_files = {Path(item["path"]).name: Path(item["path"]) for item in first_outputs}
    first_wm = next(path for name, path in first_files.items() if name.endswith("_wmfill.nii.gz"))
    first_gm = next(path for name, path in first_files.items() if name.endswith("_gm.nii.gz"))
    first_wmmask = next(path for name, path in first_files.items() if name.endswith("_wmmask.nii.gz"))
    dura_dependencies = [prepared_t1, first_wm, first_gm, first_wmmask]
    dura_products = [active_output("dura", f"{name}.nii.gz", dura_dependencies) for name in (
        "stripped_t1", "corrected_white_matter", "corrected_gray_matter", "brain_mask_level_set", "brain_mask", "wm_topology", "gm_topology"
    )]
    run_stage("dura", dura_products, [
        "dura", "--t1", str(prepared_t1), "--white", str(first_wm), "--gray", str(first_gm),
        "--source-axis-order", options.toads_axis_order,
        "--white-mask", str(first_wmmask), "--output-dir", "{STAGE}",
        "--max-iterations", str(options.dura_iterations),
        "--membership-level", str(options.dura_membership_level),
        "--wm-topology-regularization", "0.05",
        "--gm-topology-regularization", "0.02",
    ], dura_dependencies)
    stripped = active_output("dura", "stripped_t1.nii.gz", dura_dependencies)
    brain = active_output("dura", "brain_mask.nii.gz", dura_dependencies)
    second_dependencies = [stripped, brain, *atlas_dependencies]
    second_outputs = [
        active_output("toads-second", "classification.nii.gz", second_dependencies),
        active_output("toads-second", "dura-inputs/stripped_t1_wmfill.nii.gz", second_dependencies),
        active_output("toads-second", "dura-inputs/stripped_t1_gm.nii.gz", second_dependencies),
        active_output("toads-second", "dura-inputs/stripped_t1_wmmask.nii.gz", second_dependencies),
        active_output("toads-second", "dura-inputs/stripped_t1_csf.nii.gz", second_dependencies),
    ]
    run_stage("toads-second", second_outputs, [
        "toads-loop", "--t1-n4", str(stripped), "--brain-mask", str(brain),
        "--output", "{STAGE}/classification.nii.gz", "--dura-output-dir", "{STAGE}/dura-inputs",
        *toads_common,
    ], [stripped, brain, *atlas_dependencies])
    second_outputs = manifest["stages"]["toads-second"]["outputs"]
    second_files = {Path(item["path"]).name: Path(item["path"]) for item in second_outputs}
    second_gm = next(path for name, path in second_files.items() if name.endswith("_gm.nii.gz"))
    second_wm = next(path for name, path in second_files.items() if name.endswith("_wmfill.nii.gz"))
    second_wmmask = next(path for name, path in second_files.items() if name.endswith("_wmmask.nii.gz"))
    prep_dependencies = [maseg_path, second_gm, second_wm, second_wmmask]
    prep_output_names = (
        "atlas_gm.nii.gz", "atlas_wm.nii.gz", "atlas_mask.nii.gz",
        "atlas_brain_tissue_mask.nii.gz", "toads_gm_transferred.nii.gz",
        "toads_wmfill_transferred.nii.gz", "toads_mask_transferred.nii.gz",
        "atlas_gm_cropped.nii.gz", "atlas_wm_cropped.nii.gz",
        "atlas_mask_cropped.nii.gz", "atlas_brain_tissue_mask_cropped.nii.gz",
        "toads_gm_cropped.nii.gz", "toads_wmfill_cropped.nii.gz",
        "toads_mask_cropped.nii.gz", "boundary_csf_raw.nii.gz",
        "boundary_csf_toads_cleaned.nii.gz", "boundary_csf.nii.gz",
        "fused_gm.nii.gz", "fused_wmfill.nii.gz",
        "fused_mask.nii.gz", "provenance.json",
    )
    prep_outputs = [
        active_output("base-tissue-preparation", name, prep_dependencies)
        for name in prep_output_names
    ]
    run_stage("base-tissue-preparation", prep_outputs, [
        "base-tissue-preparation", "--maseg", str(maseg_path),
        "--gm", str(second_gm), "--wm-fill", str(second_wm),
        # The selected V3 run_Toads_pipeline path does not enable the optional
        # brainstem/cerebellum removal used by a separate TOADS-Cruise route.
        "--wm-mask", str(second_wmmask),
        "--separate-hemispheres",
        "--edge-width", str(options.crop_edge_width),
        "--gm-confident-level", "0.001", "--output-dir", "{STAGE}",
        "--provenance", "{STAGE}/provenance.json",
    ], prep_dependencies)
    prepared_gm = active_output("base-tissue-preparation", "fused_gm.nii.gz", prep_dependencies)
    prepared_wm = active_output("base-tissue-preparation", "fused_wmfill.nii.gz", prep_dependencies)
    prepared_mask = active_output("base-tissue-preparation", "fused_mask.nii.gz", prep_dependencies)
    prepared_boundary = active_output(
        "base-tissue-preparation", "boundary_csf.nii.gz", prep_dependencies
    )
    preparation_provenance = active_output(
        "base-tissue-preparation", "provenance.json", prep_dependencies
    )
    # run_TGDMinvcrop_jist.m supplies no optional Brain Mask Level Set.
    # Dura controls second-pass TOADS; forwarding its level set here changes
    # the reconstruction bounds and is not the selected BASE source route.
    core_dependencies = [
        prepared_gm, prepared_wm, prepared_mask, prepared_boundary,
        preparation_provenance,
    ]
    core_outputs = [active_output("cruise-core", f"{name}.nii.gz", core_dependencies) for name in (
        "gm_cropped", "wmfill_cropped", "wmmask_cropped", "wmfill_topology_corrected",
        "ace_enhanced_gm", "ace_skeleton", "ace_thinned_skeleton", "gvf", "inner", "central", "outer"
    )]
    core_outputs.append(active_output("cruise-core", "provenance.json", core_dependencies))
    run_stage("cruise-core", core_outputs, [
        "toads-cruise-core", "--gm", str(prepared_gm), "--wm-fill", str(prepared_wm),
        "--boundary-csf", str(prepared_boundary),
        "--wm-mask", str(prepared_mask), "--base-preparation-provenance",
        str(preparation_provenance), "--edge-width", str(options.crop_edge_width),
        "--topology-propagation", "background->object", "--topology-source-axis-order", "RAS",
        "--ace-diffusion-iterations", str(options.ace_diffusion_iterations),
        "--use-updated-csf-in-ace", str(options.ace_use_updated_csf_in_ace),
        "--gvf-iterations", str(options.gvf_iterations),
        "--wm-iso-level", str(options.wm_iso_level),
        "--tgdm-initial-iterations", str(options.effective_tgdm_iterations()[0]),
        "--tgdm-inner-iterations", str(options.effective_tgdm_iterations()[1]),
        "--tgdm-central-iterations", str(options.effective_tgdm_iterations()[2]),
        "--output-dir", "{STAGE}",
        "--provenance", "{STAGE}/provenance.json",
    ], core_dependencies)
    core_files = {Path(item["path"]).name: Path(item["path"]) for item in manifest["stages"]["cruise-core"]["outputs"]}
    refine_dir = output_dir / "stages" / "maseg-refinement" / "attempt-01"
    refined_output = active_output("maseg-refinement", "SEG_refine.nii.gz", [
        maseg_path, core_files["inner.nii.gz"], core_files["outer.nii.gz"]
    ])
    refine_summary = refined_output.with_name("SEG_refine-summary.json")
    run_stage("maseg-refinement", [refined_output, refine_summary], [
        "segmentation-refine", "--segmentation", str(maseg_path),
        "--inner-levelset", str(core_files["inner.nii.gz"]),
        "--outer-levelset", str(core_files["outer.nii.gz"]),
        "--output", "{STAGE}/SEG_refine.nii.gz",
        "--summary", "{STAGE}/SEG_refine-summary.json",
        "--source-faithful" if options.source_faithful_refinement else "--no-source-faithful",
    ], [maseg_path, core_files["inner.nii.gz"], core_files["outer.nii.gz"]])
    surface_dependencies = [
        core_files["inner.nii.gz"],
        core_files["central.nii.gz"],
        core_files["outer.nii.gz"],
    ]
    surface_output_names = (
        *(f"{stem}.{surface_format}" for stem in BASE_SURFACE_STEMS),
        "thickness_levelset.nii.gz",
        "thickness_summary.json",
        "provenance.json",
    )
    surface_outputs = [
        active_output("surface-thickness", name, surface_dependencies)
        for name in surface_output_names
    ]
    run_stage("surface-thickness", surface_outputs, [
        "base-surface-thickness",
        "--inner-levelset", str(core_files["inner.nii.gz"]),
        "--central-levelset", str(core_files["central.nii.gz"]),
        "--outer-levelset", str(core_files["outer.nii.gz"]),
        "--output-dir", "{STAGE}",
        "--surface-format", surface_format,
        "--provenance", "{STAGE}/provenance.json",
    ], surface_dependencies)
    from pymacruise.base_native_export import native_output_names

    # Always deliver the original input lattice, regardless of the internal
    # orthogonal working grid or orientation-only compatibility processing.
    surface_files = {
        Path(item["path"]).name: Path(item["path"])
        for item in manifest["stages"]["surface-thickness"]["outputs"]
    }
    refined_output = next(
        Path(item["path"]) for item in manifest["stages"]["maseg-refinement"]["outputs"]
        if Path(item["path"]).name == "SEG_refine.nii.gz"
    )
    original_t1_path = Path(inputs["t1"])
    native_dependencies = [original_t1_path, t1_path, refined_output,
                           *surface_dependencies, *surface_files.values()]
    native_outputs = [
        active_output("native-export", name, native_dependencies)
        for name in native_output_names(surface_format)
    ]
    native_command = [
        "base-native-export", "--reference", str(original_t1_path),
        "--working-reference", str(t1_path), "--segmentation", str(refined_output),
        "--inner-levelset", str(core_files["inner.nii.gz"]),
        "--central-levelset", str(core_files["central.nii.gz"]),
        "--outer-levelset", str(core_files["outer.nii.gz"]),
        "--surface-dir", str(surface_files["thickness_levelset.nii.gz"].parent),
        "--output-dir", "{STAGE}",
        "--surface-format", surface_format,
    ]
    if not options.regrid_inputs:
        native_command.append("--orientation-only")
    run_stage("native-export", native_outputs, native_command, native_dependencies,
              output_reference=raw_reference, require_ras=False)
    manifest["status"] = "complete"
    manifest["converged"] = all(
        manifest["stages"][stage]["toads_stop"]["energy_threshold_reached"]
        for stage in ("toads-first", "toads-second")
    )
    manifest["result_interpretation"] = (
        "base-stage-run-converged"
        if manifest["converged"]
        else "stage-run-complete-but-toads-did-not-meet-energy-threshold"
    )
    manifest["source_equivalence_claim"] = False
    manifest["final_outputs"] = manifest["stages"]["native-export"]["outputs"]
    manifest["final_output_grid"] = {
        "reference": str(original_t1_path), "shape": list(raw_reference.shape),
        "affine": raw_reference.affine.tolist(),
        "axis_codes": list(nib.aff2axcodes(raw_reference.affine)),
        "surface_coordinate_frame": "RAS", "surface_units": "mm",
    }
    _write_manifest(manifest_path, manifest)
    return manifest_path
