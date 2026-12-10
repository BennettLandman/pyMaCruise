"""Small command line entry point for implemented PyMaCRUISE stages."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import hashlib
from importlib.metadata import PackageNotFoundError, version
import json
import sys
from pathlib import Path
import time

import nibabel as nib
import numpy as np

from pymacruise.atlas_resources import get_bundled_atlas_descriptor
from pymacruise.atlas_em_descriptor import parse_atlas_em_descriptor
from pymacruise.ace import ace_enhance
from pymacruise.plus_atlas_em_dura import run_atlas_em_prelesion_dura
from pymacruise.cortical_separation import cortical_separation
from pymacruise.gvf import generalized_gvf_image
from pymacruise.image_io import (
    nifti_ras_on_reference,
    normalize_image_to_ras,
    regrid_to_orthogonal_ras,
    reorient_array_to_ras,
    save_nifti_ras,
)
from pymacruise.n4 import N4Config, N4DependencyError, n4_bias_correct
from pymacruise.raw_preparation import prepare_raw
from pymacruise.segmentation_refine import refine_segmentation_by_surfaces
from pymacruise.surfaces import (
    DEFAULT_SURFACE_FORMAT,
    SURFACE_FORMATS,
    extract_levelset_surface,
    read_surface,
    surface_format_for_path,
    write_surface,
)
from pymacruise.gifti_io import load_gifti_point_data, write_gifti_point_data
from pymacruise.tgdm import TGDMBaselineParameters, tgdm_nested_images
from pymacruise.thickness import closest_point_thickness, levelset_subtraction_thickness
from pymacruise.topology import topology_correct
from pymacruise.toads_dura import run_dura_removal
from pymacruise.toads_output_io import (
    reorient_toads_wrapper_buffers_to_ras,
    save_toads_dura_wrapper_outputs,
)
from pymacruise.toads_cerebellum import remove_brainstem_and_cerebellum
from pymacruise.toads_tissue_crop import crop_toads_tissue_maps
from pymacruise.toads_cruise_preparation import prepare_toads_cruise_inputs
from pymacruise.toads_cruise_core import run_toads_cruise_core
from pymacruise.toads_alignment_startup import register_toads_from_atlas_assets
from pymacruise.toads_atlas import (
    load_toads_atlas,
    load_toads_intensity_variance_factors,
    load_toads_optimized_factors,
)
from pymacruise.toads_registered_loop import (
    ToadsRegisteredLoopConfig,
    run_registered_toads_loop,
    toads_effective_prior_coefficient,
    toads_effective_smoothing,
)
from pymacruise.volume_ops import calculate_volume
from pymacruise.workflow import load_workflow_config_file, preflight_workflow


def _package_version() -> str:
    try:
        return version("pymacruise")
    except PackageNotFoundError:
        return "0.1.0+source"


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="pymacruise")
    parser.add_argument("--version", action="version", version=f"%(prog)s {_package_version()}")
    commands = parser.add_subparsers(dest="command", required=True)

    prepare = commands.add_parser(
        "prepare-raw", help="validate and prepare T1, MaSeg, and brain mask inputs"
    )
    prepare.add_argument("--t1", required=True, type=Path)
    prepare.add_argument("--maseg", required=True, type=Path)
    prepare.add_argument("--brain-mask", required=True, type=Path)
    prepare.add_argument("--output-dir", required=True, type=Path)
    prepare.add_argument("--overwrite", action="store_true")

    masks = commands.add_parser(
        "cortical-separation", help="derive the four MaSeg-based cortical masks"
    )
    masks.add_argument("--maseg", required=True, type=Path)
    masks.add_argument("--output-dir", required=True, type=Path)

    calculate = commands.add_parser("calculate", help="apply a generic aligned volume operation")
    calculate.add_argument("--input-a", required=True, type=Path)
    calculate.add_argument("--input-b", required=True, type=Path)
    calculate.add_argument("--operation", required=True)
    calculate.add_argument("--output", required=True, type=Path)
    _add_provenance_option(calculate)

    topology = commands.add_parser(
        "topology-correct", help="apply source-selected (6,18) topology correction"
    )
    topology.add_argument("--volume", required=True, type=Path, help="scalar volume .nii.gz")
    topology.add_argument("--paint-mask", required=True, type=Path, help="object paint mask .nii.gz")
    topology.add_argument("--multi-atlas-wm", type=Path, help="optional multi-atlas WM mask .nii.gz")
    topology.add_argument(
        "--output", required=True, type=Path, help="topology-corrected volume .nii.gz"
    )
    topology.add_argument(
        "--atlas-refined-output",
        type=Path,
        help="optional V3 multi-atlas-refined volume .nii.gz; requires --multi-atlas-wm",
    )
    topology.add_argument("--paint-threshold", type=float, default=0.5)
    topology.add_argument("--lowest-level", type=float, default=0.0)
    topology.add_argument("--highest-level", type=float, default=1.0)
    topology.add_argument("--regularize", type=float, default=1e-4)
    _add_provenance_option(topology)

    refine = commands.add_parser(
        "segmentation-refine",
        help="refine MaSeg labels using inner and outer level sets",
    )
    refine.add_argument("--segmentation", required=True, type=Path, help="MaSeg labels .nii.gz")
    refine.add_argument("--inner-levelset", required=True, type=Path, help="inner level set .nii.gz")
    refine.add_argument("--outer-levelset", required=True, type=Path, help="outer level set .nii.gz")
    refine.add_argument("--output", required=True, type=Path, help="refined labels .nii.gz")
    refine.add_argument("--summary", required=True, type=Path, help="JSON per-rule result summary")
    refine.add_argument("--inner-coefficient-mm", type=float, default=0.2)
    refine.add_argument("--outer-coefficient-mm", type=float, default=0.2)
    refine.add_argument("--inner-central-coefficient-mm", type=float, default=0.2)
    refine.add_argument("--outer-central-coefficient-mm", type=float, default=0.2)
    refine.add_argument(
        "--deal-with-central",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="enable central-label handling (default: enabled)",
    )
    refine.add_argument("--neighborhood-radius", type=int, default=2)
    refine.add_argument("--max-sweeps", type=int, default=50)
    refine.add_argument(
        "--source-faithful",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="match MATLAB positive-integer tabulate/maxind labels (default: enabled; both modes agree)",
    )
    _add_provenance_option(refine)

    ace = commands.add_parser("ace", help="run the supported MaACE/ACE enhancement stage")
    ace.add_argument("--gray", required=True, type=Path)
    ace.add_argument("--white", required=True, type=Path)
    ace.add_argument("--atlas-csf", type=Path)
    ace.add_argument("--enhanced", required=True, type=Path, help="enhanced GM .nii.gz")
    ace.add_argument("--skeleton", required=True, type=Path, help="ACE skeleton .nii.gz")
    ace.add_argument("--thinned-skeleton", required=True, type=Path, help="thinned skeleton .nii.gz")
    ace.add_argument("--diffusion-iterations", type=int, default=25)
    _add_provenance_option(ace)

    gvf = commands.add_parser("gvf", help="compute generalized GVF from a scalar image")
    gvf.add_argument("--input", required=True, type=Path)
    gvf.add_argument("--output", required=True, type=Path, help="component-last vector .nii.gz")
    gvf.add_argument("--lambda", dest="lambda_value", type=float, default=1.0)
    gvf.add_argument("--max-iterations", type=int, default=200)
    gvf.add_argument("--solver-tolerance", type=float, default=1e-6)
    _add_provenance_option(gvf)

    n4 = commands.add_parser("n4", help="correct smooth intensity bias with optional ANTsPy")
    n4.add_argument("--input", required=True, type=Path)
    n4.add_argument("--output", required=True, type=Path, help="corrected image .nii.gz")
    n4.add_argument("--working-reference", type=Path, help="map corrected native-grid data to this working grid after N4")
    n4.add_argument("--orientation-only-working-grid", action="store_true", help="map to the working grid by axis order only, without interpolation")
    n4.add_argument("--shrink-factor", type=int, default=4)
    n4.add_argument("--iterations", type=int, nargs="+", default=[50, 50, 50, 50])
    n4.add_argument("--convergence-tolerance", type=float, default=0.0)
    n4.add_argument("--spline-mesh", type=int, nargs=3, default=[1, 1, 1])
    n4.add_argument("--estimation-mask", choices=("all", "legacy-otsu"), default="all",
                    help="N4 fit region; BASE selects historical ANTs 200-bin automatic Otsu")
    n4.add_argument(
        "--rescale-intensities",
        action=argparse.BooleanOptionalAction,
        default=False,
        help="rescale corrected values to the input range (default: disabled without an explicit mask)",
    )
    _add_provenance_option(n4)

    base_preprocessing = commands.add_parser(
        "base-preprocessing", help="mask corrected T1 before the selected axial windowed-sinc handoff",
    )
    base_preprocessing.add_argument("--t1-n4", required=True, type=Path)
    base_preprocessing.add_argument("--brain-mask", required=True, type=Path)
    base_preprocessing.add_argument("--output-dir", required=True, type=Path)
    _add_provenance_option(base_preprocessing)

    tgdm = commands.add_parser("tgdm", help="run supported nested CRUISE/TGDM stages")
    tgdm.add_argument("--initial", required=True, type=Path)
    tgdm.add_argument("--white", required=True, type=Path)
    tgdm.add_argument("--gray", required=True, type=Path)
    tgdm.add_argument("--ace-gray", required=True, type=Path)
    tgdm.add_argument("--brain-mask", type=Path)
    tgdm.add_argument(
        "--brain-mask-level-set", type=Path,
        help="pass an existing signed Brain Mask Level Set with its numeric magnitudes preserved",
    )
    tgdm.add_argument("--ace-skeleton", type=Path)
    tgdm.add_argument("--gvf", type=Path)
    tgdm.add_argument("--output-dir", required=True, type=Path)
    _add_provenance_option(tgdm)

    dura = commands.add_parser("dura", help="run supported Dura removal stages")
    dura.add_argument("--t1", required=True, type=Path)
    dura.add_argument("--white", required=True, type=Path)
    dura.add_argument("--gray", required=True, type=Path)
    dura.add_argument("--white-mask", required=True, type=Path)
    dura.add_argument("--output-dir", required=True, type=Path)
    dura.add_argument("--max-iterations", type=int, default=5)
    dura.add_argument("--source-axis-order", choices=("RAS", "LPS"), default="RAS",
                      help="internal Dura voxel order; BASE selects the source LPS order")
    dura.add_argument(
        "--membership-level", type=float, default=0.3,
        help="target membership (MaCRUISE run_RemoveDura_jist.m selects 0.3)",
    )
    dura.add_argument("--wm-topology-regularization", type=float, default=0.05)
    dura.add_argument("--gm-topology-regularization", type=float, default=0.02)
    _add_provenance_option(dura)

    atlasem_dura = commands.add_parser(
        "atlasem-prelesion-dura",
        help="run the AtlasEM-output to pre-LesionTOADS Dura handoff",
        description=(
            "Consume an existing channels-last AtlasEM membership NIfTI and a matching T1/mask. "
            "This runs AtlasEM output generation and the Dura stage; it does not load an atlas, "
            "estimate registration, or run the AtlasEM EM loop."
        ),
    )
    atlasem_dura.add_argument("--t1", required=True, type=Path)
    atlasem_dura.add_argument("--memberships", required=True, type=Path,
                              help="existing float membership image with classes on the last axis")
    atlasem_dura.add_argument("--brain-mask", required=True, type=Path,
                              help="binary mask on the T1 physical grid")
    atlasem_dura.add_argument("--class-names", required=True,
                              help='JSON array in membership channel order, e.g. \'["BG","CSF","GM","WM"]\'')
    atlasem_dura.add_argument("--output-dir", required=True, type=Path)
    atlasem_dura.add_argument("--max-iterations", type=int, default=5)
    _add_provenance_option(atlasem_dura)

    atlasem_inventory = commands.add_parser(
        "atlasem-atlas-inventory",
        help="inspect AtlasEM descriptor metadata and report referenced atlas files",
        description=(
            "Read descriptor metadata only. Report class order, required payload paths, "
            "and whether payload files are available as .nii.gz. Voxel data are not loaded."
        ),
    )
    atlasem_inventory.add_argument("--descriptor", required=True, type=Path)

    atlasem_run = commands.add_parser(
        "atlasem-run",
        help="run descriptor-driven AtlasEM registration, EM and RAS product export",
        description=(
            "Run the supported single-channel AtlasEM workflow from a T1 .nii.gz, matching brain "
            "mask, and descriptor whose referenced atlas payloads are compressed NIfTI files. "
            "This produces native-grid RAS AtlasEM and pre-LesionTOADS Dura products; direct "
            "optimizer parity is not established."
        ),
    )
    atlasem_run.add_argument("--t1", required=True, type=Path)
    atlasem_run.add_argument("--brain-mask", required=True, type=Path)
    atlasem_run.add_argument("--descriptor", required=True, type=Path)
    atlasem_run.add_argument("--output-dir", required=True, type=Path)
    atlasem_run.add_argument("--modality", default="T1_MPRAGE")
    atlasem_run.add_argument("--background-ratio", type=float, default=0.0)
    atlasem_run.add_argument("--crop-border", type=int, default=10)
    atlasem_run.add_argument("--levels", type=int, default=4)
    atlasem_run.add_argument("--initial-registration-iterations", type=int, default=50)
    atlasem_run.add_argument("--post-recrop-registration-iterations", type=int, default=1)
    atlasem_run.add_argument("--max-em-iterations", type=int, default=99)
    atlasem_run.add_argument("--max-membership-change", type=float, default=0.01)
    atlasem_run.add_argument("--smoothing", type=float, default=10.0)
    atlasem_run.add_argument("--max-dura-iterations", type=int, default=5)
    atlasem_run.add_argument("--resume", action="store_true")
    atlasem_run.add_argument("--overwrite", action="store_true")
    _add_provenance_option(atlasem_run)

    cerebellum = commands.add_parser(
        "remove-cerebellum",
        help="zero brainstem/cerebellum labels from second-pass TOADS tissue maps",
    )
    cerebellum.add_argument("--segmentation", required=True, type=Path, help="MaSeg label map .nii.gz")
    cerebellum.add_argument("--gm", required=True, type=Path, help="second-pass TOADS GM map .nii.gz")
    cerebellum.add_argument("--wm-fill", required=True, type=Path, help="second-pass TOADS WM-fill map .nii.gz")
    cerebellum.add_argument("--wm-mask", required=True, type=Path, help="second-pass TOADS WM-mask map .nii.gz")
    cerebellum.add_argument("--output-dir", required=True, type=Path)
    _add_provenance_option(cerebellum)

    tissue_crop = commands.add_parser(
        "crop-tissue-maps",
        help="crop second-pass GM, WM-fill, and WM-mask maps using GM support",
    )
    tissue_crop.add_argument("--gm", required=True, type=Path)
    tissue_crop.add_argument("--wm-fill", required=True, type=Path)
    tissue_crop.add_argument("--wm-mask", required=True, type=Path)
    tissue_crop.add_argument("--output-dir", required=True, type=Path)
    tissue_crop.add_argument("--edge-width", type=int, default=5)
    _add_provenance_option(tissue_crop)

    cruise_inputs = commands.add_parser(
        "prepare-cruise-inputs",
        help="optionally clean, crop, and topology-correct second-pass TOADS maps before ACE",
    )
    cruise_inputs.add_argument("--gm", required=True, type=Path)
    cruise_inputs.add_argument("--wm-fill", required=True, type=Path)
    cruise_inputs.add_argument("--wm-mask", required=True, type=Path)
    cruise_inputs.add_argument("--segmentation", type=Path, help="required with --remove-cerebellum")
    cruise_inputs.add_argument("--remove-cerebellum", action="store_true")
    cruise_inputs.add_argument("--edge-width", type=int, default=5)
    cruise_inputs.add_argument("--output-dir", required=True, type=Path)
    _add_provenance_option(cruise_inputs)

    base_tissue = commands.add_parser(
        "base-tissue-preparation",
        help="transfer, crop, and fuse MaSeg atlas masks with second-pass TOADS maps",
    )
    base_tissue.add_argument("--maseg", required=True, type=Path, help="MaSeg labels and reference grid .nii.gz")
    base_tissue.add_argument("--gm", required=True, type=Path, help="second-pass TOADS GM .nii.gz")
    base_tissue.add_argument("--wm-fill", required=True, type=Path, help="second-pass TOADS WM-fill .nii.gz")
    base_tissue.add_argument("--wm-mask", required=True, type=Path, help="second-pass TOADS WM-mask .nii.gz")
    base_tissue.add_argument("--remove-cerebellum", action="store_true")
    base_tissue.add_argument("--separate-hemispheres", action="store_true",
                            help="apply the v3.2 left/right cortical boundary exclusion (selected by base-run)")
    base_tissue.add_argument("--edge-width", type=int, default=5)
    base_tissue.add_argument("--gm-confident-level", type=float, default=0.001)
    base_tissue.add_argument("--output-dir", required=True, type=Path)
    base_tissue.add_argument("--provenance", type=Path, required=True)

    cruise_core = commands.add_parser(
        "toads-cruise-core",
        help="run second-pass preparation, ACE, GVF, and nested TGDM",
    )
    cruise_core.add_argument("--gm", required=True, type=Path)
    cruise_core.add_argument("--wm-fill", required=True, type=Path)
    cruise_core.add_argument("--wm-mask", required=True, type=Path)
    cruise_core.add_argument(
        "--brain-mask", type=Path,
        help="user-provided binary brain mask on the T1 or prepared crop grid",
    )
    cruise_core.add_argument(
        "--brain-mask-level-set", type=Path,
        help="signed Dura Brain Mask Level Set; preserves values on the T1 or crop grid",
    )
    cruise_core.add_argument(
        "--boundary-csf", type=Path,
        help="V3 MaSeg CSF boundary cleaned by TOADS and updated WM for ACE mode 2",
    )
    cruise_core.add_argument("--segmentation", type=Path)
    cruise_core.add_argument("--remove-cerebellum", action="store_true")
    cruise_core.add_argument(
        "--base-preparation-provenance",
        type=Path,
        help="reuse the recorded MaSeg-derived crop for already-fused base maps",
    )
    cruise_core.add_argument("--edge-width", type=int, default=5)
    cruise_core.add_argument("--topology-propagation", choices=("object->background", "background->object"), default="object->background")
    cruise_core.add_argument("--topology-source-axis-order", choices=("RAS", "LPS"), default="RAS")
    cruise_core.add_argument("--ace-diffusion-iterations", type=int, default=25)
    cruise_core.add_argument(
        "--use-updated-csf-in-ace", type=int, choices=(0, 1, 2, 3), default=0,
        help="ACE updated-CSF placement mode (selected MaCRUISE V3 profile: 2)",
    )
    cruise_core.add_argument("--wm-iso-level", type=float, default=0.6)
    cruise_core.add_argument("--gvf-lambda", type=float, default=1.0)
    cruise_core.add_argument("--gvf-iterations", type=int, default=200)
    cruise_core.add_argument("--gvf-solver-tolerance", type=float, default=1e-6)
    cruise_core.add_argument("--tgdm-initial-iterations", type=int, default=6)
    cruise_core.add_argument("--tgdm-inner-iterations", type=int, default=4)
    cruise_core.add_argument("--tgdm-central-iterations", type=int, default=7)
    cruise_core.add_argument("--output-dir", required=True, type=Path)
    _add_provenance_option(cruise_core)

    toads = commands.add_parser(
        "toads-loop",
        help="run the selected registered base-TOADS loop from an N4-corrected RAS T1 and brain mask",
    )
    toads.add_argument("--t1-n4", required=True, type=Path)
    toads.add_argument("--brain-mask", required=True, type=Path)
    toads.add_argument("--output", required=True, type=Path, help="native-grid classification .nii.gz")
    toads.add_argument("--dura-output-dir", type=Path, help="optional directory for the four source-scaled Dura-removal inputs")
    toads.add_argument("--atlas-descriptor", type=Path)
    toads.add_argument("--modality", default="T1_MPRAGE")
    toads.add_argument("--registration-levels", type=int, default=4)
    toads.add_argument("--registration-iterations", type=int, default=50)
    toads.add_argument(
        "--post-refresh-registration-iterations",
        type=int,
        default=5,
        help="rigid atlas updates after template refresh (selected V3 wrapper default: 5)",
    )
    toads.add_argument("--registration-max-iterations", type=int, default=5)
    toads.add_argument(
        "--source-faithful-nonfinite-registration-trials",
        action="store_true",
        help=("allow Java-style edge interpolation for NaN registration trials; "
              "degenerate inputs may produce a NaN transform and fail at the next pyramid scale"),
    )
    toads.add_argument("--padding", type=int, default=10)
    toads.add_argument("--maximum-iterations", type=int, default=50)
    toads.add_argument("--convergence-threshold", type=float, default=1e-4)
    toads.add_argument("--relation-limit", type=int, default=3)
    toads.add_argument("--maximum-distance", type=float, default=1e-4)
    toads_axis_order = toads.add_mutually_exclusive_group()
    toads_axis_order.add_argument(
        "--preserve-input-axis-order",
        action="store_true",
        help=(
            "source-compatibility mode: validate/warn and normalize the input to RAS, "
            "reconstruct its axial RAS/LPS voxel order internally, then write every image in RAS"
        ),
    )
    toads_axis_order.add_argument(
        "--source-axis-order", choices=("RAS", "LPS"),
        help="process in an explicit source voxel order internally and export RAS images",
    )
    toads.add_argument(
        "--category-exponents",
        type=float,
        nargs=3,
        default=None,
        help="override atlas CSF/GM/WM optimized factors (default: use atlas values)",
    )
    _add_provenance_option(toads)

    surface = commands.add_parser("surface-extract", help="extract a RAS-mm level-set surface")
    surface.add_argument("--level-set", required=True, type=Path)
    surface.add_argument("--output", required=True, type=Path, help=".vtp, .vtk, .vtk.gz, or .surf.gii")
    surface.add_argument("--level", type=float, default=0.0)
    _add_provenance_option(surface)

    convert = commands.add_parser("surface-convert", help="convert surfaces and vertex measurements")
    convert.add_argument("--input", required=True, type=Path)
    convert.add_argument("--output", required=True, type=Path, help=".vtp, .vtk, .vtk.gz, or .surf.gii")
    convert.add_argument("--input-frame", choices=("RAS", "LPS"), help="required for untagged VTK inputs")
    convert.add_argument("--point-data", action="append", default=[], type=Path,
                         help="attach dense GIFTI data with matching vertex order (repeatable)")
    convert.add_argument("--data-output", type=Path, help="also export vertex data without geometry as .shape.gii")
    _add_provenance_option(convert)

    info = commands.add_parser("surface-info", help="inspect surface geometry, metadata, and vertex fields as JSON")
    info.add_argument("--input", required=True, type=Path)
    info.add_argument("--input-frame", choices=("RAS", "LPS"))
    info.add_argument("--output", type=Path, help="optional JSON file (also printed to stdout)")

    level_thickness = commands.add_parser(
        "thickness-levelset", help="compute voxelwise level-set subtraction thickness"
    )
    level_thickness.add_argument("--inner", required=True, type=Path)
    level_thickness.add_argument("--outer", required=True, type=Path)
    level_thickness.add_argument("--output", required=True, type=Path, help="thickness .nii.gz")
    level_thickness.add_argument("--iso-level", type=float, default=0.0)
    _add_provenance_option(level_thickness)

    surface_thickness = commands.add_parser(
        "thickness-surface", help="compute closest-point thickness on RAS-mm surface meshes"
    )
    surface_thickness.add_argument("--inner", required=True, type=Path)
    surface_thickness.add_argument("--outer", required=True, type=Path)
    surface_thickness.add_argument("--central", type=Path)
    surface_thickness.add_argument("--inner-output", required=True, type=Path)
    surface_thickness.add_argument("--central-output", type=Path)
    _add_provenance_option(surface_thickness)

    base_surface_thickness = commands.add_parser(
        "base-surface-thickness",
        help="extract base-workflow scientific surfaces and compute selected thickness products",
    )
    base_surface_thickness.add_argument("--inner-levelset", required=True, type=Path)
    base_surface_thickness.add_argument("--central-levelset", required=True, type=Path)
    base_surface_thickness.add_argument("--outer-levelset", required=True, type=Path)
    base_surface_thickness.add_argument("--output-dir", required=True, type=Path)
    _add_surface_format_option(base_surface_thickness, default=DEFAULT_SURFACE_FORMAT)
    _add_provenance_option(base_surface_thickness)

    workflow_preflight = commands.add_parser(
        "workflow-preflight",
        help="validate a workflow config and write a dry-run manifest; no workflow stages execute",
    )
    workflow_preflight.add_argument("--config", required=True, type=Path)
    workflow_preflight.add_argument(
        "--overwrite",
        action="store_true",
        help="replace an existing run.json manifest only; do not remove other files",
    )
    workflow_run = commands.add_parser(
        "workflow-run",
        help="execute a restartable base or plus workflow from a JSON configuration",
    )
    workflow_run.add_argument("--config", required=True, type=Path)
    workflow_run.add_argument(
        "--resume", action="store_true",
        help="resume from verified checkpoints in the configured output directory",
    )
    base_run = commands.add_parser(
        "base-run",
        help="execute the restartable base MaCRUISE chain with optional RAS regridding",
    )
    base_run.add_argument("--t1", required=True, type=Path, help="input T1 .nii.gz")
    base_run.add_argument("--brain-mask", required=True, type=Path, help="same-grid brain mask .nii.gz")
    base_run.add_argument("--atlas-descriptor", required=True, type=Path)
    base_run.add_argument("--maseg", required=True, type=Path, help="same-grid MaSeg labels for cleanup and surface refinement")
    base_run.add_argument("--output-dir", required=True, type=Path)
    _add_surface_format_option(base_run)
    base_run.add_argument(
        "--resume", action="store_true",
        help="continue from verified stage outputs in run.json; starts a fresh run if the output folder has no run.json",
    )
    base_run.add_argument(
        "--n4-estimation-mask", choices=("all", "legacy-otsu"), default="all",
        help="N4 backend policy: all follows the current unmasked ANTs command; legacy-otsu reproduces historical automatic Otsu estimation",
    )
    base_run.add_argument(
        "--regrid-inputs",
        action=argparse.BooleanOptionalAction,
        default=False,
        help=(
            "resample oblique inputs to an orthogonal working grid (default: disabled); "
            "source-compatible no-regrid processing permutes/flips axes without interpolation; "
            "final outputs restore the original grid and oblique affine in both modes"
        ),
    )
    base_run.add_argument("--registration-levels", type=int, default=4)
    base_run.add_argument("--registration-iterations", type=int, default=50)
    base_run.add_argument("--post-refresh-registration-iterations", type=int, default=5)
    base_run.add_argument("--registration-max-iterations", type=int, default=5)
    base_run.add_argument("--toads-iterations", type=int, default=50)
    base_run.add_argument(
        "--toads-axis-order", choices=("RAS", "LPS"), default="LPS",
        help="internal TOADS voxel order (default: LPS, selected source wrapper)",
    )
    base_run.add_argument("--dura-iterations", type=int, default=5)
    base_run.add_argument("--dura-membership-level", type=float, default=0.3)
    base_run.add_argument("--crop-edge-width", type=int, default=5)
    base_run.add_argument("--ace-diffusion-iterations", type=int, default=25)
    base_run.add_argument("--gvf-iterations", type=int, default=200)
    base_run.add_argument(
        "--tgdm-iterations", type=int,
        help="override all TGDM phase counts; individual phase options take precedence",
    )
    base_run.add_argument("--tgdm-initial-iterations", type=int, help="initial smoothing iterations (default: 6)")
    base_run.add_argument("--tgdm-inner-iterations", type=int, help="inner surface iterations (default: 4)")
    base_run.add_argument("--tgdm-central-iterations", type=int, help="central/outer surface iterations (default: 7)")
    base_run.add_argument("--wm-iso-level", type=float, default=0.5)
    base_run.add_argument(
        "--ace-use-updated-csf-in-ace", type=int, choices=(0, 1, 2, 3), default=2,
    )
    base_run.add_argument(
        "--source-faithful-refinement", action=argparse.BooleanOptionalAction, default=True,
        help="use historical MaSeg refinement behavior (default: enabled)",
    )

    native_export = commands.add_parser(
        "base-native-export", help="restore BASE final volumes to the original input grid and surfaces to its physical frame",
    )
    for flag in ("reference", "working-reference", "segmentation", "inner-levelset",
                 "central-levelset", "outer-levelset", "surface-dir", "output-dir"):
        native_export.add_argument("--" + flag, required=True, type=Path)
    _add_surface_format_option(native_export, default=DEFAULT_SURFACE_FORMAT)
    native_export.add_argument(
        "--orientation-only", action="store_true",
        help="invert a recorded no-regrid axis-only working geometry instead of physical resampling",
    )

    base_resume = commands.add_parser(
        "base-resume-from-toads",
        help="resume the base MaCRUISE tail from a hash-verified completed toads-second stage",
    )
    base_resume.add_argument("--source-run", required=True, type=Path, help="completed source run.json; read only")
    base_resume.add_argument("--maseg", required=True, type=Path, help="same-grid MaSeg labels .nii.gz")
    base_resume.add_argument("--output-dir", required=True, type=Path, help="distinct tail-run directory")
    _add_surface_format_option(base_resume)
    base_resume.add_argument("--resume", action="store_true", help="resume verified tail stages from the tail run.json")

    plus_register = commands.add_parser(
        "plus-register-flair",
        help="register plus FLAIR to the T1 grid and persist a resumable ANTsPy checkpoint",
    )
    plus_register.add_argument("--t1", required=True, type=Path, help="fixed T1 reference .nii.gz")
    plus_register.add_argument("--flair", required=True, type=Path, help="moving FLAIR .nii.gz")
    plus_register.add_argument("--output-dir", required=True, type=Path)
    plus_register.add_argument("--resume", action="store_true")
    plus_register.add_argument("--metric", choices=("mattes", "meansquares", "GC"), default="mattes")
    plus_register.add_argument("--metric-bins", type=int, default=32)
    plus_register.add_argument("--sampling-rate", type=float, default=0.2)
    plus_register.add_argument("--iterations", type=int, nargs="+", default=[1000, 500, 250, 0])
    plus_register.add_argument("--shrink-factors", type=int, nargs="+", default=[6, 4, 2, 1])
    plus_register.add_argument("--smoothing-sigmas", type=float, nargs="+", default=[3.0, 2.0, 1.0, 0.0])

    plus_prepare_lesion = commands.add_parser(
        "plus-prepare-lesion",
        help="register FLAIR, N4-correct both modalities, and apply the supplied T1-grid brain mask",
    )
    plus_prepare_lesion.add_argument("--t1", required=True, type=Path, help="input T1 .nii.gz")
    plus_prepare_lesion.add_argument("--flair", required=True, type=Path, help="moving FLAIR .nii.gz")
    plus_prepare_lesion.add_argument("--brain-mask", required=True, type=Path, help="same-grid T1 brain mask .nii.gz")
    plus_prepare_lesion.add_argument("--output-dir", required=True, type=Path)
    plus_prepare_lesion.add_argument("--resume", action="store_true")
    plus_prepare_lesion.add_argument("--metric", choices=("mattes", "meansquares", "GC"), default="mattes")
    plus_prepare_lesion.add_argument("--metric-bins", type=int, default=32)
    plus_prepare_lesion.add_argument("--sampling-rate", type=float, default=0.2)
    plus_prepare_lesion.add_argument("--registration-iterations", type=int, nargs="+", default=[1000, 500, 250, 0])
    plus_prepare_lesion.add_argument("--shrink-factors", type=int, nargs="+", default=[6, 4, 2, 1])
    plus_prepare_lesion.add_argument("--smoothing-sigmas", type=float, nargs="+", default=[3.0, 2.0, 1.0, 0.0])
    plus_prepare_lesion.add_argument("--n4-shrink-factor", type=int, default=4)
    plus_prepare_lesion.add_argument("--n4-iterations", type=int, nargs="+", default=[50, 50, 50, 50])
    plus_prepare_lesion.add_argument("--n4-convergence-tolerance", type=float, default=0.0)
    plus_prepare_lesion.add_argument("--n4-spline-mesh", type=int, nargs=3, default=[1, 1, 1])

    plus_crop_lesion = commands.add_parser(
        "plus-crop-lesion-inputs",
        help="normalize source-ordered T1/FLAIR modalities and prepare the padded LesionTOADS crop",
    )
    plus_crop_lesion.add_argument("--modalities", required=True, type=Path, help="4-D T1-then-FLAIR .nii.gz")
    plus_crop_lesion.add_argument("--topology", required=True, type=Path, help="LesionTOADS topology atlas .nii.gz")
    plus_crop_lesion.add_argument("--output-dir", required=True, type=Path)
    plus_crop_lesion.add_argument("--padding", type=int, default=10)
    plus_crop_lesion.add_argument("--resume", action="store_true")

    plus_lesion_align = commands.add_parser(
        "plus-lesion-initial-align",
        help="initialize source-ordered 13-class LesionTOADS memberships and rigid atlas alignment",
    )
    plus_lesion_align.add_argument("--cropped-modalities", required=True, type=Path)
    plus_lesion_align.add_argument("--crop-manifest", required=True, type=Path)
    plus_lesion_align.add_argument("--atlas-descriptor", required=True, type=Path)
    plus_lesion_align.add_argument("--output-dir", required=True, type=Path)
    plus_lesion_align.add_argument("--init-align-iterations", type=int, default=10)
    plus_lesion_align.add_argument("--pyramid-levels", type=int, default=2)
    plus_lesion_align.add_argument("--resume", action="store_true")

    plus_lesion_recrop = commands.add_parser(
        "plus-lesion-registered-recrop",
        help="apply the post-registration uncrop, recrop, and atlas-grid refresh checkpoint",
    )
    plus_lesion_recrop.add_argument("--normalized-modalities", required=True, type=Path)
    plus_lesion_recrop.add_argument("--crop-manifest", required=True, type=Path)
    plus_lesion_recrop.add_argument("--initial-alignment-manifest", required=True, type=Path)
    plus_lesion_recrop.add_argument("--atlas-descriptor", required=True, type=Path)
    plus_lesion_recrop.add_argument("--output-dir", required=True, type=Path)
    plus_lesion_recrop.add_argument("--resume", action="store_true")

    plus_lesion_first = commands.add_parser(
        "plus-lesion-first-iteration",
        help="compute registered LesionTOADS initial memberships and first thinning pass",
    )
    plus_lesion_first.add_argument("--registered-recrop-manifest", required=True, type=Path)
    plus_lesion_first.add_argument("--atlas-descriptor", required=True, type=Path)
    plus_lesion_first.add_argument("--output-dir", required=True, type=Path)
    plus_lesion_first.add_argument("--iterations", type=int, default=99)
    plus_lesion_first.add_argument("--first-thinning-limit", type=float, default=3.0)
    plus_lesion_first.add_argument("--first-thinning-volume-ratio", type=float, default=0.5)
    plus_lesion_first.add_argument("--finite-zero-variance", action="store_true")
    plus_lesion_first.add_argument("--resume", action="store_true")

    plus_lesion_branch = commands.add_parser(
        "plus-lesion-registered-branch",
        help="continue registered plus LesionTOADS through one post-thinning branch",
    )
    plus_lesion_branch.add_argument("--registered-recrop-manifest", required=True, type=Path)
    plus_lesion_branch.add_argument("--atlas-descriptor", required=True, type=Path)
    plus_lesion_branch.add_argument("--output-dir", required=True, type=Path)
    plus_lesion_branch.add_argument("--iterations", type=int, default=99)
    plus_lesion_branch.add_argument("--first-thinning-limit", type=float, default=3.0)
    plus_lesion_branch.add_argument("--first-thinning-volume-ratio", type=float, default=0.5)
    plus_lesion_branch.add_argument("--max-distance", type=float, default=1e-4)
    plus_lesion_branch.add_argument("--first-iteration-manifest", type=Path)
    plus_lesion_branch.add_argument("--finite-zero-variance", action="store_true")
    plus_lesion_branch.add_argument("--resume", action="store_true")

    plus_lesion_loop = commands.add_parser(
        "plus-lesion-registered-loop",
        help="continue and checkpoint a bounded registered plus LesionTOADS loop segment",
    )
    plus_lesion_loop.add_argument("--registered-checkpoint-manifest", required=True, type=Path)
    plus_lesion_loop.add_argument("--atlas-descriptor", required=True, type=Path)
    plus_lesion_loop.add_argument("--output-dir", required=True, type=Path)
    plus_lesion_loop.add_argument("--iterations", type=int, default=99)
    plus_lesion_loop.add_argument("--thinning-limit", type=float, default=3.0)
    plus_lesion_loop.add_argument("--max-passes", type=int, default=1)
    plus_lesion_loop.add_argument(
        "--correction-fields", type=Path,
        help="optional channel-last RAS .nii.gz correction fields matching the registered modalities",
    )
    plus_lesion_loop.add_argument(
        "--correction-polynomial-degree", type=int, choices=(1, 2, 3),
        help="refit and carry adaptive correction fields with this source degree ceiling",
    )
    plus_lesion_loop.add_argument("--initial-correction-degree", type=int)
    plus_lesion_loop.add_argument("--finite-zero-variance", action="store_true")
    plus_lesion_loop.add_argument("--resume", action="store_true")

    plus_lesion_workflow = commands.add_parser(
        "plus-lesion-loop-run",
        help="run persisted plus LesionTOADS initialization through a restartable or terminal loop result",
    )
    plus_lesion_workflow.add_argument("--registered-recrop-manifest", required=True, type=Path)
    plus_lesion_workflow.add_argument("--atlas-descriptor", required=True, type=Path)
    plus_lesion_workflow.add_argument("--output-dir", required=True, type=Path)
    plus_lesion_workflow.add_argument("--iterations", type=int, default=99)
    plus_lesion_workflow.add_argument("--first-thinning-limit", type=float, default=3.0)
    plus_lesion_workflow.add_argument("--first-thinning-volume-ratio", type=float, default=0.5)
    plus_lesion_workflow.add_argument("--max-distance", type=float, default=1e-4)
    plus_lesion_workflow.add_argument(
        "--loop-convergence-threshold", type=float,
        help="optional P41m convergence threshold, separate from P41k max-distance",
    )
    plus_lesion_workflow.add_argument("--n-iter-max", type=int, default=99)
    plus_lesion_workflow.add_argument("--thinning-limit", type=float, default=3.0)
    plus_lesion_workflow.add_argument("--max-passes", type=int, default=99)
    plus_lesion_workflow.add_argument("--correction-fields", type=Path)
    plus_lesion_workflow.add_argument(
        "--correction-polynomial-degree", type=int, choices=(1, 2, 3),
    )
    plus_lesion_workflow.add_argument("--initial-correction-degree", type=int)
    plus_lesion_workflow.add_argument(
        "--finite-zero-variance", action="store_true",
        help="use finite limiting similarities; default preserves source-faithful NaN behavior",
    )
    plus_lesion_workflow.add_argument("--resume", action="store_true")

    plus_full = commands.add_parser(
        "plus-full-run",
        help="run raw T1/FLAIR/MaSeg/mask inputs through restartable MaCRUISEplus surfaces",
    )
    plus_full.add_argument("--t1", required=True, type=Path)
    plus_full.add_argument("--flair", required=True, type=Path)
    plus_full.add_argument("--brain-mask", required=True, type=Path)
    plus_full.add_argument("--maseg", required=True, type=Path)
    plus_full.add_argument("--atlas-descriptor", required=True, type=Path)
    plus_full.add_argument(
        "--atlasem-descriptor",
        type=Path,
        help=(
            "optional AtlasEM descriptor (testing target: adapted ibsr11objV3) for the source-order "
            "pre-LesionTOADS AtlasEM/Dura handoff; when omitted, run the legacy "
            "LesionTOADS-only chain"
        ),
    )
    plus_full.add_argument("--output-dir", required=True, type=Path)
    _add_surface_format_option(plus_full)
    plus_full.add_argument(
        "--regrid-inputs",
        action=argparse.BooleanOptionalAction,
        default=True,
        help=(
            "recommended: resample oblique RAS T1, mask, and MaSeg to an "
            "orthogonal grid (default: enabled; --no-regrid-inputs only permutes/flips axes to "
            "closest RAS, discards oblique directions, and does not interpolate)"
        ),
    )
    plus_full.add_argument(
        "--dura-transfer-mode",
        choices=("physical-affine", "jist-unchanged"),
        default="physical-affine",
        help=(
            "Dura mapping to native T1: recommended physical-affine default, or "
            "jist-unchanged for legacy source-grid compatibility"
        ),
    )
    plus_full.add_argument("--registration-iterations", type=int, nargs="+", default=[1000, 500, 250, 0])
    plus_full.add_argument("--shrink-factors", type=int, nargs="+", default=[6, 4, 2, 1])
    plus_full.add_argument("--smoothing-sigmas", type=float, nargs="+", default=[3.0, 2.0, 1.0, 0.0])
    plus_full.add_argument("--registration-sampling-rate", type=float, default=0.25)
    plus_full.add_argument("--n4-shrink-factor", type=int, default=4)
    plus_full.add_argument("--n4-iterations", type=int, nargs="+", default=[50, 50, 50, 50])
    plus_full.add_argument("--n4-convergence-tolerance", type=float, default=0.0)
    plus_full.add_argument("--n4-spline-mesh", type=int, nargs=3, default=[1, 1, 1])
    plus_full.add_argument("--crop-padding", type=int, default=10)
    plus_full.add_argument("--init-align-iterations", type=int, default=10)
    plus_full.add_argument("--pyramid-levels", type=int, default=2)
    plus_full.add_argument("--lesion-iterations", type=int, default=99)
    plus_full.add_argument("--first-thinning-limit", type=float, default=3.0)
    plus_full.add_argument("--first-thinning-volume-ratio", type=float, default=0.5)
    plus_full.add_argument("--max-distance", type=float, default=1e-4)
    plus_full.add_argument("--loop-convergence-threshold", type=float)
    plus_full.add_argument("--n-iter-max", type=int, default=99)
    plus_full.add_argument("--loop-thinning-limit", type=float, default=3.0)
    plus_full.add_argument("--max-passes", type=int, default=99)
    plus_full.add_argument("--finite-zero-variance", action="store_true")
    plus_full.add_argument("--resume", action="store_true")
    from pymacruise.plus_full_workflow import PLUS_STAGES
    plus_full.add_argument(
        "--stop-after-stage", choices=PLUS_STAGES,
        help="checkpoint after this stage; repeat with --resume to continue",
    )

    plus_run = commands.add_parser(
        "plus-run",
        help="run the restartable plus continuation from persisted P39 Dura channels and aligned maps",
    )
    plus_run.add_argument("--t1-reference", required=True, type=Path)
    plus_run.add_argument("--segmentation", required=True, type=Path)
    plus_run.add_argument("--dura-csf", required=True, type=Path)
    plus_run.add_argument("--dura-gm", required=True, type=Path)
    plus_run.add_argument("--dura-wm-fill", required=True, type=Path)
    plus_run.add_argument("--dura-wm-mask", required=True, type=Path)
    plus_run.add_argument("--multi-atlas-gm", required=True, type=Path)
    plus_run.add_argument("--multi-atlas-wm", required=True, type=Path)
    plus_run.add_argument(
        "--multi-atlas-mask",
        required=True,
        type=Path,
        help=(
            "MaSeg Atlas_BrainTissueMask (.nii.gz; GM+WM+other brain tissue), "
            "not the WM-only Atlas_Mask"
        ),
    )
    plus_run.add_argument("--brain-mask", required=True, type=Path)
    plus_run.add_argument("--output-dir", required=True, type=Path)
    _add_surface_format_option(plus_run)
    plus_run.add_argument(
        "--dura-transfer-mode",
        choices=("physical-affine", "jist-unchanged"),
        default="physical-affine",
        help=(
            "Dura mapping to native T1: recommended physical-affine default, or "
            "jist-unchanged for legacy source-grid compatibility"
        ),
    )
    plus_run.add_argument("--resume", action="store_true")
    plus_run.add_argument("--crop-edge-width", type=int, default=5)
    plus_run.add_argument("--gvf-lambda", type=float, default=0.2)
    plus_run.add_argument("--wm-iso-level", type=float, default=0.5)
    plus_run.add_argument(
        "--refine-topology-by-maseg",
        action=argparse.BooleanOptionalAction,
        default=True,
    )
    return parser


def _add_surface_format_option(parser: argparse.ArgumentParser, *, default: str | None = None) -> None:
    help_text = f"surface output format (default for new outputs: {DEFAULT_SURFACE_FORMAT})"
    if default is None:
        help_text += "; resumed runs use the recorded format"
    parser.add_argument("--surface-format", choices=SURFACE_FORMATS, default=default, help=help_text)


def _add_provenance_option(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--provenance",
        type=Path,
        help="optional JSON sidecar recording inputs, effective parameters, and outputs",
    )


def _load_nifti_gz(path: Path) -> nib.spatialimages.SpatialImage:
    if not path.name.lower().endswith(".nii.gz"):
        raise ValueError(f"Image inputs must use .nii.gz: {path}")
    image = nib.load(str(path))
    if not isinstance(image, (nib.Nifti1Image, nib.Nifti2Image)):
        raise ValueError(f"Input is not a NIfTI image: {path}")
    return image


def _require_nifti_gz_output(path: Path) -> None:
    if not path.name.lower().endswith(".nii.gz"):
        raise ValueError(f"Image outputs must use .nii.gz: {path}")


def _save_nifti_gz(image: nib.spatialimages.SpatialImage, path: Path) -> None:
    # This helper enforces the compressed image contract and delegates RAS
    # normalization/warnings to the shared image I/O layer.
    save_nifti_ras(image, path)


def _write_provenance(
    sidecar: Path | None,
    *,
    command: str,
    inputs: dict[str, Path | None],
    parameters: dict[str, object],
    outputs: dict[str, Path | list[Path]],
) -> None:
    if sidecar is None:
        return
    if sidecar.suffix.lower() != ".json":
        raise ValueError("Provenance sidecar must use the .json extension")

    def resolved(value: Path) -> str:
        return str(value.expanduser().resolve())

    document = {
        "schema_version": 1,
        "command": command,
        "software": {"name": "pymacruise", "version": _package_version()},
        "spatial_convention": "RAS",
        "inputs": {name: resolved(path) for name, path in inputs.items() if path is not None},
        "parameters": parameters,
        "outputs": {
            name: [resolved(item) for item in value]
            if isinstance(value, list)
            else resolved(value)
            for name, value in outputs.items()
        },
    }
    sidecar.parent.mkdir(parents=True, exist_ok=True)
    sidecar.write_text(json.dumps(document, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"Wrote provenance: {sidecar}")


def _atlasem_hash(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _atlasem_source_signature() -> str:
    source_root = Path(__file__).resolve().parent
    files = sorted(source_root.rglob("*.py"))
    content = [
        {"path": path.relative_to(source_root).as_posix(), "sha256": _atlasem_hash(path)}
        for path in files
    ]
    return hashlib.sha256(
        json.dumps(content, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def _write_workflow_manifest(path: Path, manifest: dict[str, object]) -> None:
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(manifest, indent=2, sort_keys=True, allow_nan=False) + "\n")
    temporary.replace(path)


def _workflow_stage_outputs(paths: dict[str, Path], reference: nib.spatialimages.SpatialImage) -> dict[str, dict[str, object]]:
    records = {}
    for name, path in paths.items():
        if not path.is_file() or path.is_symlink():
            raise RuntimeError(f"Workflow stage did not create a regular output file: {path}")
        image = _load_nifti_gz(path)
        if image.shape[:3] != reference.shape or not np.allclose(
            image.affine, reference.affine, rtol=0, atol=1e-4
        ):
            raise RuntimeError(f"Workflow output is not on the native T1 grid: {path}")
        if nib.aff2axcodes(image.affine) != ("R", "A", "S"):
            raise RuntimeError(f"Workflow output is not in RAS: {path}")
        values = np.asanyarray(image.dataobj)
        if not np.issubdtype(values.dtype, np.number) or not np.isfinite(values).all():
            raise RuntimeError(f"Workflow output contains nonfinite or nonnumeric voxels: {path}")
        records[name] = {
            "path": str(path.resolve()),
            "sha256": _atlasem_hash(path),
            "bytes": path.stat().st_size,
            "shape": list(image.shape),
            "axis_codes": list(nib.aff2axcodes(image.affine)),
        }
    return records


def _workflow_stage_valid(
    stage: object,
    expected_paths: dict[str, Path],
    *,
    run_signature: str,
    dependency_signature: str | None = None,
) -> bool:
    if not isinstance(stage, dict) or stage.get("status") != "complete":
        return False
    if stage.get("run_signature") != run_signature:
        return False
    if dependency_signature is not None and stage.get("dependency_signature") != dependency_signature:
        return False
    outputs = stage.get("outputs")
    if not isinstance(outputs, dict) or set(outputs) != set(expected_paths):
        return False
    for name, item in outputs.items():
        if not isinstance(item, dict):
            return False
        path = Path(str(item.get("path", "")))
        if (
            path.resolve() != expected_paths[name].resolve()
            or not path.is_file()
            or path.is_symlink()
            or _atlasem_hash(path) != item.get("sha256")
        ):
            return False
    return True


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if getattr(args, "provenance", None) is not None and args.provenance.suffix.lower() != ".json":
        raise ValueError("Provenance sidecar must use the .json extension")
    if args.command == "workflow-preflight":
        config = load_workflow_config_file(args.config)
        manifest_path, manifest = preflight_workflow(
            config, overwrite=args.overwrite
        )
        print(f"Preflight passed: {manifest_path}")
        print("Dry run only; no N4 correction or segmentation workflow was executed.")
        print(f"Workflow profile: {manifest['workflow_profile']}")
    elif args.command == "workflow-run":
        from pymacruise.workflow import run_workflow_config

        config = load_workflow_config_file(args.config)
        manifest_path = run_workflow_config(config, resume=args.resume)
        print(f"Workflow complete: {manifest_path}")
        print(f"Workflow profile: {config.profile.value}")
    elif args.command == "base-run":
        from pymacruise.base_workflow import BaseRunOptions, RunExistsError, run_base_workflow

        try:
            manifest_path = run_base_workflow(
                t1_path=args.t1,
                brain_mask_path=args.brain_mask,
                atlas_descriptor=args.atlas_descriptor,
                maseg_path=args.maseg,
                output_dir=args.output_dir,
                resume=args.resume,
                options=BaseRunOptions(
                    regrid_inputs=args.regrid_inputs,
                    n4_estimation_mask=args.n4_estimation_mask,
                    registration_levels=args.registration_levels,
                    registration_iterations=args.registration_iterations,
                    post_refresh_registration_iterations=args.post_refresh_registration_iterations,
                    registration_max_iterations=args.registration_max_iterations,
                    toads_iterations=args.toads_iterations,
                    toads_axis_order=args.toads_axis_order,
                    dura_iterations=args.dura_iterations,
                    dura_membership_level=args.dura_membership_level,
                    crop_edge_width=args.crop_edge_width,
                    ace_diffusion_iterations=args.ace_diffusion_iterations,
                    gvf_iterations=args.gvf_iterations,
                    tgdm_iterations=args.tgdm_iterations,
                    tgdm_initial_iterations=args.tgdm_initial_iterations,
                    tgdm_inner_iterations=args.tgdm_inner_iterations,
                    tgdm_central_iterations=args.tgdm_central_iterations,
                    wm_iso_level=args.wm_iso_level,
                    ace_use_updated_csf_in_ace=args.ace_use_updated_csf_in_ace,
                    source_faithful_refinement=args.source_faithful_refinement,
                    surface_format=args.surface_format,
                ),
            )
        except RunExistsError as error:
            print(f"pymacruise base-run: error: {error}", file=sys.stderr)
            return 2
        print(f"Base run complete: {manifest_path} (inspect stage checks and TOADS stop metadata)")
    elif args.command == "base-native-export":
        from pymacruise.base_native_export import export_base_native_outputs

        paths = export_base_native_outputs(
            reference_path=args.reference, working_reference_path=args.working_reference,
            segmentation_path=args.segmentation, inner_path=args.inner_levelset,
            central_path=args.central_levelset, outer_path=args.outer_levelset,
            surface_dir=args.surface_dir, output_dir=args.output_dir,
            orientation_only=args.orientation_only,
            surface_format=args.surface_format,
        )
        for path in paths.values():
            print(f"Wrote original-grid BASE product: {path}")
    elif args.command == "base-resume-from-toads":
        from pymacruise.base_resume_workflow import run_base_resume_from_toads

        manifest_path = run_base_resume_from_toads(
            source_run=args.source_run,
            maseg_path=args.maseg,
            output_dir=args.output_dir,
            resume=args.resume,
            surface_format=args.surface_format,
        )
        print(f"Base tail complete: {manifest_path} (source TOADS outputs imported and hash-verified)")
    elif args.command == "plus-register-flair":
        from pymacruise.plus_workflow import run_plus_flair_registration_checkpoint
        from pymacruise.registration import RegistrationConfig

        result = run_plus_flair_registration_checkpoint(
            args.t1,
            args.flair,
            args.output_dir,
            config=RegistrationConfig(
                transform_type="Rigid",
                metric=args.metric,
                metric_bins=args.metric_bins,
                sampling_rate=args.sampling_rate,
                iterations=tuple(args.iterations),
                shrink_factors=tuple(args.shrink_factors),
                smoothing_sigmas=tuple(args.smoothing_sigmas),
            ),
            resume=args.resume,
        )
        verb = "Verified and resumed" if result.resumed else "Registered"
        print(f"{verb} FLAIR on the T1 RAS grid: {result.warped_flair_path}")
        print(f"Registration manifest: {result.manifest_path}")
    elif args.command == "plus-prepare-lesion":
        from pymacruise.plus_lesion_preprocessing import run_plus_lesion_preprocessing_checkpoint
        from pymacruise.registration import RegistrationConfig

        result = run_plus_lesion_preprocessing_checkpoint(
            args.t1,
            args.flair,
            args.brain_mask,
            args.output_dir,
            registration_config=RegistrationConfig(
                transform_type="Rigid",
                metric=args.metric,
                metric_bins=args.metric_bins,
                sampling_rate=args.sampling_rate,
                iterations=tuple(args.registration_iterations),
                shrink_factors=tuple(args.shrink_factors),
                smoothing_sigmas=tuple(args.smoothing_sigmas),
            ),
            n4_config=N4Config(
                shrink_factor=args.n4_shrink_factor,
                iterations=tuple(args.n4_iterations),
                convergence_tolerance=args.n4_convergence_tolerance,
                spline_mesh=tuple(args.n4_spline_mesh),
            ),
            resume=args.resume,
        )
        verb = "Verified and resumed" if result.resumed else "Prepared"
        print(f"{verb} source-ordered T1/FLAIR inputs: {result.modalities_path}")
        print(f"Lesion-preprocessing manifest: {result.manifest_path}")
    elif args.command == "plus-crop-lesion-inputs":
        from pymacruise.plus_lesion_crop import run_plus_lesion_crop_checkpoint

        result = run_plus_lesion_crop_checkpoint(
            args.modalities,
            args.topology,
            args.output_dir,
            padding=args.padding,
            resume=args.resume,
        )
        verb = "Verified and resumed" if result.resumed else "Normalized and cropped"
        print(f"{verb} LesionTOADS modalities: {result.cropped_path}")
        print(f"Inclusive source bounds: {result.crop_bounds}")
        print(f"Lesion-crop manifest: {result.manifest_path}")
    elif args.command == "plus-lesion-initial-align":
        from pymacruise.plus_lesion_atlas_init import run_plus_lesion_initial_atlas_alignment_checkpoint

        result = run_plus_lesion_initial_atlas_alignment_checkpoint(
            args.cropped_modalities,
            args.crop_manifest,
            args.atlas_descriptor,
            args.output_dir,
            init_align_iterations=args.init_align_iterations,
            pyramid_levels=args.pyramid_levels,
            resume=args.resume,
        )
        verb = "Verified and resumed" if result.resumed else "Initialized"
        print(f"{verb} LesionTOADS initial atlas alignment: {result.memberships_path}")
        print(f"Initial rigid transform: {result.transform}")
        print(f"Initial-alignment manifest: {result.manifest_path}")
    elif args.command == "plus-lesion-registered-recrop":
        from pymacruise.plus_lesion_registered_recrop import run_plus_lesion_registered_recrop_checkpoint

        result = run_plus_lesion_registered_recrop_checkpoint(
            args.normalized_modalities,
            args.crop_manifest,
            args.initial_alignment_manifest,
            args.atlas_descriptor,
            args.output_dir,
            resume=args.resume,
        )
        verb = "Verified and resumed" if result.resumed else "Completed"
        print(f"{verb} LesionTOADS registered recrop: {result.modalities_path}")
        print(f"Transformed topology: {result.topology_path}")
        print(f"Registered shape maps: {result.shapes_path}")
        print(f"Registered-recrop manifest: {result.manifest_path}")
    elif args.command == "plus-lesion-first-iteration":
        from pymacruise.plus_lesion_first_iteration import run_plus_lesion_first_iteration_checkpoint

        result = run_plus_lesion_first_iteration_checkpoint(
            args.registered_recrop_manifest,
            args.atlas_descriptor,
            args.output_dir,
            iterations=args.iterations,
            first_thinning_limit=args.first_thinning_limit,
            first_thinning_volume_ratio=args.first_thinning_volume_ratio,
            source_zero_variance_nan=not args.finite_zero_variance,
            resume=args.resume,
        )
        verb = "Verified and resumed" if result.resumed else "Completed"
        print(f"{verb} LesionTOADS initial memberships: {result.memberships_path}")
        print(f"First thinning segmentation: {result.segmentation_path}")
        print(f"First-iteration manifest: {result.manifest_path}")
    elif args.command == "plus-lesion-registered-branch":
        from pymacruise.plus_lesion_registered_branch import run_plus_lesion_registered_branch_checkpoint

        result = run_plus_lesion_registered_branch_checkpoint(
            args.registered_recrop_manifest,
            args.atlas_descriptor,
            args.output_dir,
            iterations=args.iterations,
            first_thinning_limit=args.first_thinning_limit,
            first_thinning_volume_ratio=args.first_thinning_volume_ratio,
            source_zero_variance_nan=not args.finite_zero_variance,
            max_distance=args.max_distance,
            first_iteration_manifest_path=args.first_iteration_manifest,
            resume=args.resume,
        )
        verb = "Verified and resumed" if result.resumed else "Completed"
        print(f"{verb} registered LesionTOADS branch: {result.manifest_path}")
        print(f"Updated segmentation: {result.segmentation_path}")
    elif args.command == "plus-lesion-registered-loop":
        from pymacruise.plus_lesion_registered_loop import persist_plus_lesion_registered_loop_checkpoint

        result = persist_plus_lesion_registered_loop_checkpoint(
            args.registered_checkpoint_manifest,
            args.atlas_descriptor,
            args.output_dir,
            n_iter_max=args.iterations,
            thinning_limit=args.thinning_limit,
            source_zero_variance_nan=not args.finite_zero_variance,
            max_passes=args.max_passes,
            correction_fields_path=args.correction_fields,
            correction_polynomial_degree=args.correction_polynomial_degree,
            initial_correction_degree=args.initial_correction_degree,
            resume=args.resume,
        )
        verb = "Verified and resumed" if result.resumed else "Completed"
        print(f"{verb} registered LesionTOADS loop segment: {result.manifest_path}")
        print(f"Updated segmentation: {result.segmentation_path}")
    elif args.command == "plus-lesion-loop-run":
        from pymacruise.plus_lesion_loop_workflow import run_plus_lesion_loop_workflow

        result = run_plus_lesion_loop_workflow(
            args.registered_recrop_manifest,
            args.atlas_descriptor,
            args.output_dir,
            iterations=args.iterations,
            first_thinning_limit=args.first_thinning_limit,
            first_thinning_volume_ratio=args.first_thinning_volume_ratio,
            source_zero_variance_nan=not args.finite_zero_variance,
            max_distance=args.max_distance,
            loop_convergence_threshold=args.loop_convergence_threshold,
            n_iter_max=args.n_iter_max,
            thinning_limit=args.thinning_limit,
            max_passes=args.max_passes,
            correction_fields_path=args.correction_fields,
            correction_polynomial_degree=args.correction_polynomial_degree,
            initial_correction_degree=args.initial_correction_degree,
            resume=args.resume,
        )
        verb = "Verified and resumed" if result.resumed else "Completed"
        print(f"{verb} plus LesionTOADS loop workflow: {result.manifest_path}")
        if result.classification_path is not None:
            print(f"Terminal classification: {result.classification_path}")
        refined_path = getattr(result, "refined_segmentation_path", None)
        if refined_path is not None:
            print(f"MaCRUISEplus SEG_refine: {refined_path}")
        if result.lesion_subtype_path is not None:
            print(f"Lesion subtype: {result.lesion_subtype_path}")
    elif args.command == "plus-full-run":
        from pymacruise.plus_full_workflow import run_plus_full_workflow
        from pymacruise.registration import RegistrationConfig

        registration_config = RegistrationConfig(
            transform_type="Rigid",
            metric="mattes",
            sampling_rate=args.registration_sampling_rate,
            iterations=tuple(args.registration_iterations),
            shrink_factors=tuple(args.shrink_factors),
            smoothing_sigmas=tuple(args.smoothing_sigmas),
        )
        n4_config = N4Config(
            shrink_factor=args.n4_shrink_factor,
            iterations=tuple(args.n4_iterations),
            convergence_tolerance=args.n4_convergence_tolerance,
            spline_mesh=tuple(args.n4_spline_mesh),
        )
        result = run_plus_full_workflow(
            args.t1, args.flair, args.brain_mask, args.maseg,
            args.atlas_descriptor, args.output_dir,
            atlasem_descriptor_path=args.atlasem_descriptor,
            registration_config=registration_config,
            n4_config=n4_config,
            crop_padding=args.crop_padding,
            init_align_iterations=args.init_align_iterations,
            pyramid_levels=args.pyramid_levels,
            lesion_iterations=args.lesion_iterations,
            first_thinning_limit=args.first_thinning_limit,
            first_thinning_volume_ratio=args.first_thinning_volume_ratio,
            source_zero_variance_nan=not args.finite_zero_variance,
            max_distance=args.max_distance,
            loop_convergence_threshold=args.loop_convergence_threshold,
            n_iter_max=args.n_iter_max,
            loop_thinning_limit=args.loop_thinning_limit,
            max_passes=args.max_passes,
            regrid_inputs=args.regrid_inputs,
            dura_transfer_mode=args.dura_transfer_mode,
            resume=args.resume,
            stop_after_stage=args.stop_after_stage,
            surface_format=args.surface_format,
        )
        from pymacruise.plus_full_workflow import PlusWorkflowCheckpoint
        if isinstance(result, PlusWorkflowCheckpoint):
            print(f"Checkpointed after {result.completed_stage}: {result.manifest_path}")
            return 0
        verb = "Verified and resumed" if result.resumed else "Completed"
        print(f"{verb} raw-input plus LesionTOADS workflow: {result.manifest_path}")
        if result.classification_path is not None:
            print(f"Terminal classification: {result.classification_path}")
        if result.lesion_subtype_path is not None:
            print(f"Lesion subtype: {result.lesion_subtype_path}")
        for channel, path in result.dura_output_paths.items():
            print(f"LesionTOADS {channel} for Dura: {path}")
        for channel, path in result.native_dura_output_paths.items():
            print(f"Native-T1 LesionTOADS {channel}: {path}")
        for product, path in result.surface_output_paths.items():
            print(f"MaCRUISEplus {product}: {path}")
        if result.refined_segmentation_path is not None:
            print(f"Refined MaSeg: {result.refined_segmentation_path}")
    elif args.command == "plus-run":
        from pymacruise.plus_file_workflow import run_plus_file_workflow
        from pymacruise.plus_pipeline import PlusPipelineOptions

        result = run_plus_file_workflow(
            t1_reference_path=args.t1_reference,
            segmentation_path=args.segmentation,
            dura_csf_path=args.dura_csf,
            dura_gm_path=args.dura_gm,
            dura_wm_fill_path=args.dura_wm_fill,
            dura_wm_mask_path=args.dura_wm_mask,
            multi_atlas_gm_path=args.multi_atlas_gm,
            multi_atlas_wm_path=args.multi_atlas_wm,
            multi_atlas_mask_path=args.multi_atlas_mask,
            brain_mask_path=args.brain_mask,
            output_dir=args.output_dir,
            crop_edge_width=args.crop_edge_width,
            dura_transfer_mode=args.dura_transfer_mode,
            options=PlusPipelineOptions(
                gvf_lambda=args.gvf_lambda,
                wm_iso_level=args.wm_iso_level,
                refine_topology_by_maseg=args.refine_topology_by_maseg,
            ),
            resume=args.resume,
            surface_format=args.surface_format,
        )
        print(f"Plus continuation complete: {result.manifest_path}")
        print(f"Verified stages skipped: {', '.join(result.resumed_stages) or 'none'}")
        for name, path in result.outputs.items():
            print(f"{name}: {path}")
    elif args.command == "toads-loop":
        _require_nifti_gz_output(args.output)
        if args.output.exists():
            raise FileExistsError(f"Refusing to overwrite TOADS output: {args.output}")
        progress_started = time.perf_counter()

        def report_toads_progress(message: str) -> None:
            elapsed = time.perf_counter() - progress_started
            print(f"TOADS progress +{elapsed:.1f}s: {message}", flush=True)

        report_toads_progress("loading descriptor and atlas registration inputs")
        descriptor = args.atlas_descriptor or get_bundled_atlas_descriptor(
            "cruise-atlas-10obj-toads2008.txt"
        )
        atlas = load_toads_atlas(descriptor)
        t1_n4 = _load_nifti_gz(args.t1_n4)
        brain_mask = _load_nifti_gz(args.brain_mask)
        preserve_axis_order = args.preserve_input_axis_order or args.source_axis_order is not None
        if args.source_axis_order is not None:
            # The source SPECTRE handoff is axial LPS even when the acquisition
            # is stored RAS. Reorder only the internal arrays, preserving world
            # locations and the public RAS image-output contract.
            target = nib.orientations.axcodes2ornt(tuple(args.source_axis_order))
            ras = nib.orientations.axcodes2ornt(("R", "A", "S"))
            transform = nib.orientations.ornt_transform(ras, target)
            t1_n4 = normalize_image_to_ras(t1_n4, source_name="TOADS source T1").as_reoriented(transform)
            brain_mask = normalize_image_to_ras(brain_mask, source_name="TOADS source mask").as_reoriented(transform)
        report_toads_progress("starting atlas alignment")
        alignment = register_toads_from_atlas_assets(
            t1_n4,
            brain_mask,
            atlas,
            levels=args.registration_levels,
            max_iterations=args.registration_iterations,
            refinement_iterations=args.post_refresh_registration_iterations,
            allow_nonfinite_trials=args.source_faithful_nonfinite_registration_trials,
            modality=args.modality,
            padding=args.padding,
            relation_limit=args.relation_limit,
            energy_tolerance=1e-6,
            minimum_lambda=1e-3,
            progress_callback=report_toads_progress,
            preserve_input_axis_order=preserve_axis_order,
        )
        class_indices = {"optimized_csf": 0, "optimized_gm": 1, "optimized_wm": 2}
        if args.category_exponents is None:
            category_exponents = load_toads_optimized_factors(
                atlas.descriptor, [args.modality]
            )
        else:
            category_exponents = np.asarray([args.category_exponents], dtype=np.float32)
        exponent_by_class = np.empty((1, len(atlas.structures)), dtype=np.float32)
        for index, structure in enumerate(atlas.structures):
            topology = structure.topology.lower()
            if topology == "mask":
                exponent_by_class[0, index] = np.float32(1.0)
            elif topology in class_indices:
                exponent_by_class[0, index] = category_exponents[0, class_indices[topology]]
            else:
                raise ValueError(f"Unsupported base-TOADS structure topology: {structure.topology!r}")
        config = ToadsRegisteredLoopConfig(
            category_exponents=category_exponents,
            exponent_by_channel_class=exponent_by_class,
            modality_weights=np.ones(1, dtype=np.float32),
            class_variance_weights=load_toads_intensity_variance_factors(
                atlas.descriptor, [args.modality]
            ),
            smoothing_priors=np.ones(len(atlas.structures), dtype=np.float32),
            atlas_shape_priors=np.ones(len(atlas.structures), dtype=np.float32),
            smoothing=toads_effective_smoothing(0.2, len(atlas.structures)),
            # AlgorithmMultipleToads hard-codes atlasCoupling=0.5; this is
            # forwarded as priorFactor to MultipleToadSegmentation.
            prior_factor=0.5,
            prior_coefficient=toads_effective_prior_coefficient(2.0, len(atlas.structures)),
            maximum_iterations=args.maximum_iterations,
            convergence_threshold=args.convergence_threshold,
            relation_limit=args.relation_limit,
            do_growing=True,
            maximum_polynomial_degree=3,
            maximum_distance=args.maximum_distance,
            max_registration_iterations=args.registration_max_iterations,
        )
        report_toads_progress("starting registered TOADS segmentation loop")
        result = run_registered_toads_loop(
            alignment, config, progress_callback=report_toads_progress
        )
        report_toads_progress("registered TOADS segmentation loop complete")
        if result.native_classification is None:
            raise RuntimeError("selected TOADS loop returned without terminal classification")
        ras_t1 = normalize_image_to_ras(t1_n4, source_name="N4-corrected T1 output reference")
        output_classification = result.native_classification
        output_buffers = result.wrapper_output_buffers
        if preserve_axis_order:
            output_classification = reorient_array_to_ras(
                output_classification,
                t1_n4.affine,
            )
            if output_buffers is not None:
                output_buffers = reorient_toads_wrapper_buffers_to_ras(
                    output_buffers,
                    tuple(int(value) for value in t1_n4.shape),
                    t1_n4.affine,
                )
        output_image = nifti_ras_on_reference(
            ras_t1,
            output_classification,
            dtype=np.uint8,
        )
        _save_nifti_gz(output_image, args.output)
        outputs: dict[str, Path | list[Path]] = {"classification": args.output}
        if args.dura_output_dir is not None:
            if output_buffers is None:
                raise RuntimeError("selected TOADS loop did not return Dura-removal wrapper outputs")
            dura_outputs = save_toads_dura_wrapper_outputs(
                output_buffers,
                ras_t1,
                args.dura_output_dir,
                input_name=args.t1_n4,
            )
            outputs["dura_removal_inputs"] = list(dura_outputs.values())
            for name, path in dura_outputs.items():
                print(f"Wrote Dura-removal input {name}: {path}")
        print(
            f"Wrote {args.output}; iterations={result.iteration_count}, "
            f"changed_classification_voxels={result.changed_classification_voxels}, "
            f"terminal_energy_ratio={float(result.terminal_energy_ratio):.9g}, "
            f"energy_threshold_reached={str(result.energy_threshold_reached).lower()}, "
            f"iteration_limit_reached={str(result.iteration_limit_reached).lower()} (RAS)"
        )
        _write_provenance(
            args.provenance,
            command=args.command,
            inputs={"t1_n4": args.t1_n4, "brain_mask": args.brain_mask},
            parameters={
                "atlas_descriptor": str(descriptor),
                "modality": args.modality,
                "registration_levels": args.registration_levels,
                "registration_iterations": args.registration_iterations,
                "maximum_iterations": args.maximum_iterations,
                "maximum_distance": args.maximum_distance,
                "preserve_input_axis_order": preserve_axis_order,
                "source_axis_order": args.source_axis_order,
                "category_exponents": category_exponents[0].tolist(),
            },
            outputs=outputs,
        )
    elif args.command == "prepare-raw":
        result = prepare_raw(
            args.t1,
            args.maseg,
            args.brain_mask,
            args.output_dir,
            overwrite=args.overwrite,
        )
        print(f"Prepared T1: {result.t1_path}")
        print(f"Prepared MaSeg: {result.maseg_path}")
        print(f"Prepared brain mask: {result.brain_mask_path}")
    elif args.command == "cortical-separation":
        image = nib.load(str(args.maseg))
        if not isinstance(image, (nib.Nifti1Image, nib.Nifti2Image)):
            raise ValueError(f"MaSeg input is not a NIfTI image: {args.maseg}")
        outputs = cortical_separation(image, args.output_dir)
        for name in outputs:
            print(f"Wrote {args.output_dir / f'{name}.nii.gz'}")
    elif args.command == "base-tissue-preparation":
        from pymacruise.base_tissue_preparation import prepare_base_tissue_maps

        result = prepare_base_tissue_maps(
            _load_nifti_gz(args.maseg),
            _load_nifti_gz(args.gm),
            _load_nifti_gz(args.wm_fill),
            _load_nifti_gz(args.wm_mask),
            crop_edge_width=args.edge_width,
            gm_confident_level=args.gm_confident_level,
            remove_cerebellum=args.remove_cerebellum,
            separate_hemispheres=args.separate_hemispheres,
        )
        images = {
            "atlas_gm": result.atlas_gm,
            "atlas_wm": result.atlas_wm,
            "atlas_mask": result.atlas_mask,
            "atlas_brain_tissue_mask": result.atlas_brain_tissue_mask,
            "toads_gm_transferred": result.transferred_toads_gm,
            "toads_wmfill_transferred": result.transferred_toads_wm_fill,
            "toads_mask_transferred": result.transferred_toads_mask,
            "atlas_gm_cropped": result.cropped_atlas_gm,
            "atlas_wm_cropped": result.cropped_atlas_wm,
            "atlas_mask_cropped": result.cropped_atlas_mask,
            "atlas_brain_tissue_mask_cropped": result.cropped_atlas_brain_tissue_mask,
            "toads_gm_cropped": result.cropped_toads_gm,
            "toads_wmfill_cropped": result.cropped_toads_wm_fill,
            "toads_mask_cropped": result.cropped_toads_mask,
            "boundary_csf_raw": result.raw_boundary_csf,
            "boundary_csf_toads_cleaned": result.toads_cleaned_boundary_csf,
            "boundary_csf": result.boundary_csf,
            "fused_gm": result.gray_matter,
            "fused_wmfill": result.white_matter,
            "fused_mask": result.mask,
        }
        output_paths = {name: args.output_dir / f"{name}.nii.gz" for name in images}
        collisions = [path for path in [*output_paths.values(), args.provenance] if path.exists()]
        if collisions:
            raise FileExistsError(
                "Refusing to overwrite base tissue preparation output(s): "
                + ", ".join(str(path) for path in collisions)
            )
        args.output_dir.mkdir(parents=True, exist_ok=True)
        for name, image in images.items():
            _save_nifti_gz(image, output_paths[name])
            print(f"Wrote {output_paths[name]} (RAS)")
        parameters = {
            **result.provenance,
            "stage_order": list(result.stage_order),
        }
        _write_provenance(
            args.provenance,
            command=args.command,
            inputs={
                "maseg": args.maseg,
                "toads_gm": args.gm,
                "toads_wm_fill": args.wm_fill,
                "toads_mask": args.wm_mask,
            },
            parameters=parameters,
            outputs=output_paths,
        )
    elif args.command == "calculate":
        _require_nifti_gz_output(args.output)
        effective_operation = args.operation.strip().upper()
        result = calculate_volume(
            _load_nifti_gz(args.input_a),
            _load_nifti_gz(args.input_b),
            effective_operation,
        )
        _save_nifti_gz(result, args.output)
        print(f"Wrote {args.output}")
        _write_provenance(
            args.provenance,
            command=args.command,
            inputs={"image_a": args.input_a, "image_b": args.input_b},
            parameters={"operation": effective_operation},
            outputs={"result": args.output},
        )
    elif args.command == "topology-correct":
        _require_nifti_gz_output(args.output)
        if args.atlas_refined_output is not None:
            _require_nifti_gz_output(args.atlas_refined_output)
        if (args.multi_atlas_wm is None) != (args.atlas_refined_output is None):
            parser.error("--multi-atlas-wm and --atlas-refined-output must be supplied together")
        parameters = {
            "paint_threshold": args.paint_threshold,
            "lowest_level": args.lowest_level,
            "highest_level": args.highest_level,
            "regularize": args.regularize,
        }
        result = topology_correct(
            _load_nifti_gz(args.volume),
            _load_nifti_gz(args.paint_mask),
            multi_atlas_wm=(
                None if args.multi_atlas_wm is None else _load_nifti_gz(args.multi_atlas_wm)
            ),
            **parameters,
        )
        _save_nifti_gz(result.corrected, args.output)
        outputs: dict[str, Path] = {"corrected_volume": args.output}
        print(f"Wrote {args.output} (RAS)")
        if result.atlas_refined is not None and args.atlas_refined_output is not None:
            _save_nifti_gz(result.atlas_refined, args.atlas_refined_output)
            outputs["atlas_refined_volume"] = args.atlas_refined_output
            print(f"Wrote {args.atlas_refined_output} (RAS)")
        _write_provenance(
            args.provenance,
            command=args.command,
            inputs={
                "volume": args.volume,
                "paint_mask": args.paint_mask,
                "multi_atlas_wm": args.multi_atlas_wm,
            },
            parameters={
                **parameters,
                "atlas_refinement_enabled": args.multi_atlas_wm is not None,
            },
            outputs=outputs,
        )
    elif args.command == "segmentation-refine":
        _require_nifti_gz_output(args.output)
        if args.summary.suffix.lower() != ".json":
            parser.error("Segmentation refinement summary must use the .json extension")
        refinement_parameters = {
            "inner_coefficient_mm": args.inner_coefficient_mm,
            "outer_coefficient_mm": args.outer_coefficient_mm,
            "inner_central_coefficient_mm": args.inner_central_coefficient_mm,
            "outer_central_coefficient_mm": args.outer_central_coefficient_mm,
            "deal_with_central": args.deal_with_central,
            "neighborhood_radius": args.neighborhood_radius,
            "max_sweeps": args.max_sweeps,
            "source_faithful": args.source_faithful,
        }
        result = refine_segmentation_by_surfaces(
            _load_nifti_gz(args.segmentation),
            _load_nifti_gz(args.inner_levelset),
            _load_nifti_gz(args.outer_levelset),
            **refinement_parameters,
        )
        _save_nifti_gz(result.image, args.output)
        rule_names = sorted(
            set(result.changed_voxels)
            | set(result.unresolved_voxels)
            | set(result.sweeps)
            | set(result.threshold_voxels)
            | set(result.candidate_masks)
        )
        summary = {
            "schema_version": 1,
            "command": args.command,
            "spatial_convention": "RAS",
            "source_faithful": args.source_faithful,
            "output": str(args.output.expanduser().resolve()),
            "changed_voxels": dict(result.changed_voxels),
            "unresolved_voxels": dict(result.unresolved_voxels),
            "sweeps": dict(result.sweeps),
            "threshold_voxels": dict(result.threshold_voxels),
            "rules": {
                name: {
                    "candidate_voxels": (
                        int(result.candidate_masks[name].sum())
                        if name in result.candidate_masks
                        else 0
                    ),
                    "changed_voxels": result.changed_voxels.get(name, 0),
                    "unresolved_voxels": result.unresolved_voxels.get(name, 0),
                    "sweeps": result.sweeps.get(name, 0),
                    "threshold_voxels": result.threshold_voxels.get(name),
                }
                for name in rule_names
            },
        }
        args.summary.parent.mkdir(parents=True, exist_ok=True)
        args.summary.write_text(
            json.dumps(summary, indent=2, sort_keys=True, allow_nan=False) + "\n",
            encoding="utf-8",
        )
        print(f"Wrote {args.output} (RAS)")
        print(f"Wrote rule summary: {args.summary}")
        print(f"source_faithful={str(args.source_faithful).lower()}")
        _write_provenance(
            args.provenance,
            command=args.command,
            inputs={
                "segmentation": args.segmentation,
                "inner_levelset": args.inner_levelset,
                "outer_levelset": args.outer_levelset,
            },
            parameters=refinement_parameters,
            outputs={"refined_segmentation": args.output, "rule_summary": args.summary},
        )
    elif args.command == "ace":
        for path in (args.enhanced, args.skeleton, args.thinned_skeleton):
            _require_nifti_gz_output(path)
        ace_parameters = {
            "intensity_threshold": 126.9,
            "tensor_alpha": 1.6,
            "gaussian_alpha": 1.8,
            "diffusion_iterations": args.diffusion_iterations,
            "use_updated_csf_in_ace": 2,
            "merge_method": "Merge",
        }
        result = ace_enhance(
            _load_nifti_gz(args.gray),
            _load_nifti_gz(args.white),
            multi_atlas_csf=None if args.atlas_csf is None else _load_nifti_gz(args.atlas_csf),
            **ace_parameters,
        )
        for image, path in (
            (result.enhanced_gray_matter, args.enhanced),
            (result.skeleton, args.skeleton),
            (result.thinned_skeleton, args.thinned_skeleton),
        ):
            _save_nifti_gz(image, path)
            print(f"Wrote {path}")
        _write_provenance(
            args.provenance,
            command=args.command,
            inputs={"gray": args.gray, "white": args.white, "atlas_csf": args.atlas_csf},
            parameters=ace_parameters,
            outputs={
                "enhanced_gray_matter": args.enhanced,
                "skeleton": args.skeleton,
                "thinned_skeleton": args.thinned_skeleton,
            },
        )
    elif args.command == "gvf":
        _require_nifti_gz_output(args.output)
        gvf_parameters = {
            "lambda_value": args.lambda_value,
            "max_iterations": args.max_iterations,
            "solver_tolerance": args.solver_tolerance,
        }
        result = generalized_gvf_image(
            _load_nifti_gz(args.input),
            **gvf_parameters,
        )
        _save_nifti_gz(result.vector_field, args.output)
        print(f"Wrote {args.output} (RAS component-last vector field)")
        _write_provenance(
            args.provenance,
            command=args.command,
            inputs={"scalar_image": args.input},
            parameters=gvf_parameters,
            outputs={"vector_field": args.output},
        )
    elif args.command == "n4":
        _require_nifti_gz_output(args.output)
        if args.orientation_only_working_grid and args.working_reference is None:
            parser.error("--orientation-only-working-grid requires --working-reference")
        config = N4Config(
            estimation_mask=args.estimation_mask,
            shrink_factor=args.shrink_factor,
            iterations=tuple(args.iterations),
            convergence_tolerance=args.convergence_tolerance,
            spline_mesh=tuple(args.spline_mesh),
            rescale_intensities=args.rescale_intensities,
        )
        try:
            result = n4_bias_correct(_load_nifti_gz(args.input), config=config)
        except N4DependencyError as exc:
            parser.error(str(exc))
        estimation_details = result.extra.get("n4_estimation_mask")
        if args.working_reference is not None:
            working = normalize_image_to_ras(_load_nifti_gz(args.working_reference), source_name="N4 working reference")
            if args.orientation_only_working_grid:
                if result.shape != working.shape or not np.allclose(
                    nib.affines.voxel_sizes(result.affine), nib.affines.voxel_sizes(working.affine),
                    rtol=0, atol=1e-5,
                ):
                    raise ValueError("Orientation-only N4 mapping requires the same voxel dimensions and spacing")
                result = nifti_ras_on_reference(working, np.asanyarray(result.dataobj), dtype=np.float32)
            else:
                result = regrid_to_orthogonal_ras(result, reference=working, interpolation_order=1)
        _save_nifti_gz(result, args.output)
        print(f"Wrote {args.output} (RAS)")
        n4_inputs = {"intensity_image": args.input}
        n4_parameters = asdict(config)
        if estimation_details is not None:
            n4_parameters["estimation_mask_details"] = estimation_details
        if args.working_reference is not None:
            n4_inputs["working_reference"] = args.working_reference
            n4_parameters["working_grid_mapping"] = "axis-only" if args.orientation_only_working_grid else "physical-affine"
        _write_provenance(
            args.provenance,
            command=args.command,
            inputs=n4_inputs,
            parameters=n4_parameters,
            outputs={"corrected_image": args.output},
        )
    elif args.command == "base-preprocessing":
        from pymacruise.base_preprocessing import prepare_base_stripped_t1

        stripped, mask = prepare_base_stripped_t1(
            _load_nifti_gz(args.t1_n4), _load_nifti_gz(args.brain_mask),
        )
        outputs = {"stripped_t1": args.output_dir / "t1-n4.nii.gz",
                   "toads_mask": args.output_dir / "toads-mask.nii.gz"}
        _save_nifti_gz(stripped, outputs["stripped_t1"])
        _save_nifti_gz(mask, outputs["toads_mask"])
        _write_provenance(
            args.provenance, command=args.command,
            inputs={"t1_n4": args.t1_n4, "brain_mask": args.brain_mask},
            parameters={"operation": "mask-then-axial-windowed-sinc",
                        "source_clip": False, "output_axis_order": "RAS",
                        "toads_mask_policy": "all-voxels; do not remask interpolation support"},
            outputs=outputs,
        )
        print(f"Prepared source axial T1: {outputs['stripped_t1']}")
    elif args.command == "tgdm":
        tgdm_parameters = TGDMBaselineParameters()
        result = tgdm_nested_images(
            _load_nifti_gz(args.initial),
            _load_nifti_gz(args.white),
            _load_nifti_gz(args.gray),
            _load_nifti_gz(args.ace_gray),
            brain_mask=None if args.brain_mask is None else _load_nifti_gz(args.brain_mask),
            brain_mask_level_set=(
                None if args.brain_mask_level_set is None
                else _load_nifti_gz(args.brain_mask_level_set)
            ),
            ace_skeleton=None if args.ace_skeleton is None else _load_nifti_gz(args.ace_skeleton),
            gvf=None if args.gvf is None else _load_nifti_gz(args.gvf),
            parameters=tgdm_parameters,
        )
        args.output_dir.mkdir(parents=True, exist_ok=True)
        tgdm_outputs = {}
        for name in ("initial_level_set", "tissue_sign", "initial_inner", "inner", "central", "outer"):
            path = args.output_dir / f"{name}.nii.gz"
            _save_nifti_gz(getattr(result, name), path)
            print(f"Wrote {path}")
            tgdm_outputs[name] = path
        _write_provenance(
            args.provenance,
            command=args.command,
            inputs={
                "initial_membership": args.initial,
                "white_matter": args.white,
                "gray_matter": args.gray,
                "ace_gray_matter": args.ace_gray,
                "brain_mask": args.brain_mask,
                "ace_skeleton": args.ace_skeleton,
                "gvf": args.gvf,
            },
            parameters=asdict(tgdm_parameters),
            outputs=tgdm_outputs,
        )
    elif args.command == "dura":
        dura_parameters = {
            "source_axis_order": args.source_axis_order,
            "membership_level": args.membership_level,
            "wm_topology_regularization": args.wm_topology_regularization,
            "gm_topology_regularization": args.gm_topology_regularization,
            "curvature_force": 0.5,
            "alignment_force": 1.0,
            "pressure_force": 0.5,
            "alignment_alpha": 0.5,
            "max_iterations": args.max_iterations,
            "mask_translation": 2.0,
            "level_set_translation": 0.0,
            "record_passes": False,
        }
        result = run_dura_removal(
            _load_nifti_gz(args.t1),
            _load_nifti_gz(args.white),
            _load_nifti_gz(args.gray),
            _load_nifti_gz(args.white_mask),
            **dura_parameters,
        )
        args.output_dir.mkdir(parents=True, exist_ok=True)
        dura_outputs = {}
        for name in (
            "stripped_t1", "corrected_white_matter", "corrected_gray_matter",
            "brain_mask_level_set", "brain_mask", "wm_topology", "gm_topology",
        ):
            path = args.output_dir / f"{name}.nii.gz"
            _save_nifti_gz(getattr(result, name), path)
            print(f"Wrote {path}")
            dura_outputs[name] = path
        _write_provenance(
            args.provenance,
            command=args.command,
            inputs={
                "t1": args.t1,
                "white_matter": args.white,
                "gray_matter": args.gray,
                "white_matter_mask": args.white_mask,
            },
            parameters=dura_parameters,
            outputs=dura_outputs,
        )
    elif args.command == "atlasem-atlas-inventory":
        descriptor = parse_atlas_em_descriptor(args.descriptor)
        shape_roles = {path: name for name, path in descriptor.shape_files.items()}
        assets = []
        for path in descriptor.referenced_files:
            role = "topology" if path == descriptor.topology_file else f"shape:{shape_roles[path]}"
            assets.append({
                "role": role,
                "path": str(path),
                "exists": path.is_file(),
                "compressed_nifti": path.suffixes[-2:] == [".nii", ".gz"],
            })
        inventory = {
            "descriptor": str(descriptor.path),
            "class_order": [
                {"name": item.name, "label": item.label, "topology": item.topology}
                for item in descriptor.structures
            ],
            "registered_classes": list(descriptor.registered_shapes),
            "topology_dimensions_xyz": list(descriptor.topology_dimensions_xyz),
            "topology_resolutions_mm": list(descriptor.topology_resolutions_mm),
            "shape_samples": descriptor.shape_samples,
            "shape_resolutions_mm": list(descriptor.shape_resolutions_mm),
            "assets": assets,
            "voxel_data_loaded": False,
            "resources_present_as_nifti_gz": all(
                asset["exists"] and asset["compressed_nifti"] for asset in assets
            ),
        }
        print(json.dumps(inventory, indent=2, sort_keys=True))
        return 0 if inventory["resources_present_as_nifti_gz"] else 1
    elif args.command == "atlasem-run":
        from pymacruise.atlas_em_execution import (
            AtlasEMNiftiProducts,
            run_atlas_em_descriptor_workflow,
        )

        if args.resume and args.overwrite:
            raise ValueError("--resume and --overwrite cannot be used together")
        descriptor = parse_atlas_em_descriptor(args.descriptor)
        output_dir = args.output_dir
        output_dir.mkdir(parents=True, exist_ok=True)
        run_manifest = output_dir / "run.json"
        if run_manifest.is_symlink():
            raise ValueError(f"Refusing to use a symlinked run manifest: {run_manifest}")
        input_paths = {
            "t1": args.t1.resolve(),
            "brain_mask": args.brain_mask.resolve(),
            "descriptor": args.descriptor.resolve(),
        }
        for index, asset in enumerate(descriptor.referenced_files):
            input_paths[f"atlas_payload_{index}"] = asset.resolve()
        input_records = {}
        for role, path in input_paths.items():
            if not path.is_file() or path.is_symlink():
                raise FileNotFoundError(f"{role} must be a regular file: {path}")
            input_records[role] = {
                "path": str(path), "sha256": _atlasem_hash(path), "bytes": path.stat().st_size,
            }
        parameters = {
            "modality": args.modality,
            "background_ratio": args.background_ratio,
            "crop_border": args.crop_border,
            "levels": args.levels,
            "initial_registration_iterations": args.initial_registration_iterations,
            "post_recrop_registration_iterations": args.post_recrop_registration_iterations,
            "max_em_iterations": args.max_em_iterations,
            "max_membership_change": args.max_membership_change,
            "smoothing": args.smoothing,
            "max_dura_iterations": args.max_dura_iterations,
        }
        signature_payload = {
            "schema_version": 1,
            "spatial_convention": "RAS",
            "workflow": "descriptor_atlasem_to_prelesion_dura",
            "inputs": input_records,
            "parameters": parameters,
            "implementation_signature": _atlasem_source_signature(),
        }
        run_signature = hashlib.sha256(
            json.dumps(signature_payload, sort_keys=True, separators=(",", ":")).encode()
        ).hexdigest()
        if args.resume:
            if not run_manifest.is_file():
                raise FileNotFoundError(f"Cannot resume without a run manifest: {run_manifest}")
            manifest = json.loads(run_manifest.read_text(encoding="utf-8"))
            if manifest.get("run_signature") != run_signature:
                raise ValueError("Cannot resume: inputs, settings, atlas assets, or implementation changed")
        else:
            if run_manifest.exists() and not args.overwrite:
                raise FileExistsError(f"Run already exists: {run_manifest}; use --resume or --overwrite")
            manifest = {
                **signature_payload,
                "run_signature": run_signature,
                "status": "running",
                "stages": {},
                "history": [],
            }
            _write_workflow_manifest(run_manifest, manifest)

        atlas_names = {
            "memberships": "atlasem_memberships.nii.gz",
            "segmentation": "atlasem_segmentation.nii.gz",
            "internal_mask": "atlasem_internal_mask.nii.gz",
            "dura_inputs": "atlasem_dura_inputs.nii.gz",
        }
        atlas_paths = {key: output_dir / name for key, name in atlas_names.items()}
        atlas_stage_signature = hashlib.sha256(
            json.dumps(
                {key: record["sha256"] for key, record in sorted(
                    manifest.get("stages", {}).get("atlasem", {}).get("outputs", {}).items()
                )},
                sort_keys=True,
                separators=(",", ":"),
            ).encode()
        ).hexdigest()
        expected_dura_names = {
            "prelesion_dura_inputs": "prelesion_dura_inputs.nii.gz",
            "prelesion_dura_segmentation": "prelesion_dura_segmentation.nii.gz",
            "dura_stripped_t1": "dura_stripped_t1.nii.gz",
            "dura_corrected_white_matter": "dura_corrected_white_matter.nii.gz",
            "dura_corrected_gray_matter": "dura_corrected_gray_matter.nii.gz",
            "dura_brain_mask_level_set": "dura_brain_mask_level_set.nii.gz",
            "dura_brain_mask": "dura_brain_mask.nii.gz",
            "dura_wm_topology": "dura_wm_topology.nii.gz",
            "dura_gm_topology": "dura_gm_topology.nii.gz",
        }
        atlas_valid = args.resume and _workflow_stage_valid(
            manifest.get("stages", {}).get("atlasem"),
            atlas_paths,
            run_signature=run_signature,
        )
        dura_valid = (
            atlas_valid
            and args.resume
            and _workflow_stage_valid(
                manifest.get("stages", {}).get("prelesion_dura"),
                {key: output_dir / name for key, name in expected_dura_names.items()},
                run_signature=run_signature,
                dependency_signature=atlas_stage_signature,
            )
        )
        output_paths = dict(atlas_paths)
        output_paths.update({key: output_dir / name for key, name in expected_dura_names.items()})
        reference_t1 = normalize_image_to_ras(
            _load_nifti_gz(args.t1), source_name="AtlasEM workflow T1"
        )
        brain_mask_image = normalize_image_to_ras(
            _load_nifti_gz(args.brain_mask), source_name="AtlasEM workflow brain mask"
        )
        mask_values = np.asanyarray(brain_mask_image.dataobj)
        if (
            len(brain_mask_image.shape) != 3
            or brain_mask_image.shape != reference_t1.shape
            or not np.allclose(brain_mask_image.affine, reference_t1.affine, rtol=0, atol=1e-4)
        ):
            raise ValueError("brain mask must match the T1 physical RAS grid")
        if mask_values.dtype != np.bool_ and not np.isin(mask_values, (0, 1)).all():
            raise ValueError("brain mask must be binary")
        em_products = None
        if atlas_valid:
            em_products = AtlasEMNiftiProducts(
                *(_load_nifti_gz(atlas_paths[key]) for key in ("memberships", "segmentation", "internal_mask", "dura_inputs"))
            )
            print("AtlasEM stage: outputs hash-verified; skipping registration and EM.")
        if dura_valid:
            print("Pre-LesionTOADS Dura stage: outputs hash-verified; skipping evolution.")
            manifest["status"] = "complete"
            _write_workflow_manifest(run_manifest, manifest)
        else:
            if not atlas_valid:
                manifest.setdefault("stages", {})["atlasem"] = {"status": "running"}
                _write_workflow_manifest(run_manifest, manifest)

            def record_atlasem_stage(products: object, execution: object) -> None:
                del products
                records = _workflow_stage_outputs(atlas_paths, reference_t1)
                stage = {
                    "status": "complete",
                    "run_signature": run_signature,
                    "outputs": records,
                    "em_iterations_completed": (
                        None if execution is None else execution.iterations.iterations
                    ),
                }
                manifest["stages"]["atlasem"] = stage
                manifest["history"].append({"stage": "atlasem", "status": "complete"})
                _write_workflow_manifest(run_manifest, manifest)

            result = run_atlas_em_descriptor_workflow(
                reference_t1,
                brain_mask_image,
                args.descriptor,
                output_dir,
                modality=args.modality,
                background_ratio=args.background_ratio,
                crop_border=args.crop_border,
                levels=args.levels,
                initial_registration_iterations=args.initial_registration_iterations,
                post_recrop_registration_iterations=args.post_recrop_registration_iterations,
                max_em_iterations=args.max_em_iterations,
                max_membership_change=args.max_membership_change,
                smoothing=args.smoothing,
                max_dura_iterations=args.max_dura_iterations,
                precomputed_atlasem_products=em_products,
                on_atlasem_complete=None if atlas_valid else record_atlasem_stage,
            )
            dura_outputs = {key: result.output_paths[key] for key in expected_dura_names}
            manifest["stages"]["prelesion_dura"] = {
                "status": "complete",
                "run_signature": run_signature,
                "dependency_signature": hashlib.sha256(
                    json.dumps(
                        {key: record["sha256"] for key, record in sorted(
                            manifest["stages"]["atlasem"]["outputs"].items()
                        )},
                        sort_keys=True,
                        separators=(",", ":"),
                    ).encode()
                ).hexdigest(),
                "outputs": _workflow_stage_outputs(dura_outputs, reference_t1),
                "completed_outer_passes": result.dura_outer_passes_completed,
            }
            manifest["history"].append({"stage": "prelesion_dura", "status": "complete"})
            manifest["status"] = "complete"
            _write_workflow_manifest(run_manifest, manifest)

        for path in output_paths.values():
            print(f"Verified/wrote {path}")
        parameters.update({
            "em_iterations_completed": manifest["stages"]["atlasem"].get("em_iterations_completed"),
            "dura_outer_passes_completed": manifest["stages"]["prelesion_dura"].get("completed_outer_passes"),
            "resumed_atlasem": bool(atlas_valid),
            "resumed_prelesion_dura": bool(dura_valid),
        })
        provenance_outputs: dict[str, Path | list[Path]] = dict(output_paths)
        provenance_outputs["run_manifest"] = run_manifest
        _write_provenance(
            args.provenance,
            command=args.command,
            inputs={"t1": args.t1, "brain_mask": args.brain_mask, "atlas_descriptor": args.descriptor},
            parameters=parameters,
            outputs=provenance_outputs,
        )
        print(f"AtlasEM and pre-LesionTOADS Dura workflow complete: {run_manifest}")
    elif args.command == "atlasem-prelesion-dura":
        try:
            class_names = json.loads(args.class_names)
        except json.JSONDecodeError as exc:
            parser.error(f"--class-names must be a JSON string array: {exc.msg}")
        if not isinstance(class_names, list) or any(not isinstance(name, str) for name in class_names):
            parser.error("--class-names must be a JSON string array in membership channel order")
        result = run_atlas_em_prelesion_dura(
            _load_nifti_gz(args.t1),
            _load_nifti_gz(args.memberships),
            _load_nifti_gz(args.brain_mask),
            class_names,
            max_iterations=args.max_iterations,
        )
        args.output_dir.mkdir(parents=True, exist_ok=True)
        products = {"atlasem_dura_inputs": result.products}
        segmentation = nib.Nifti1Image(
            np.asarray(result.segmentation, dtype=np.int8),
            result.products.affine,
            header=result.products.header.copy(),
        )
        segmentation.set_data_dtype(np.int8)
        products["atlasem_segmentation"] = segmentation
        for name in (
            "stripped_t1", "corrected_white_matter", "corrected_gray_matter",
            "brain_mask_level_set", "brain_mask", "wm_topology", "gm_topology",
        ):
            products[f"dura_{name}"] = getattr(result.dura, name)
        output_paths: dict[str, Path] = {}
        for name, image in products.items():
            path = args.output_dir / f"{name}.nii.gz"
            _save_nifti_gz(image, path)
            output_paths[name] = path
            print(f"Wrote {path}")
        parameters = {"class_names": class_names, "max_iterations": args.max_iterations}
        _write_provenance(
            args.provenance,
            command=args.command,
            inputs={"t1": args.t1, "memberships": args.memberships, "brain_mask": args.brain_mask},
            parameters=parameters,
            outputs=output_paths,
        )
    elif args.command == "remove-cerebellum":
        maps = {
            "gm": args.gm,
            "wm_fill": args.wm_fill,
            "wm_mask": args.wm_mask,
        }
        segmentation = _load_nifti_gz(args.segmentation)
        output_names = {
            "gm": "gm_cerebellum_removed.nii.gz",
            "wm_fill": "wmfill_cerebellum_removed.nii.gz",
            "wm_mask": "wmmask_cerebellum_removed.nii.gz",
        }
        output_paths = {key: args.output_dir / name for key, name in output_names.items()}
        collisions = [path for path in output_paths.values() if path.exists()]
        if collisions:
            raise FileExistsError(
                "Refusing to overwrite cerebellum-removal output(s): "
                + ", ".join(str(path) for path in collisions)
            )
        args.output_dir.mkdir(parents=True, exist_ok=True)
        for key, input_path in maps.items():
            result = remove_brainstem_and_cerebellum(
                _load_nifti_gz(input_path), segmentation
            )
            _save_nifti_gz(result.image, output_paths[key])
            print(
                f"Wrote {output_paths[key]}; transferred brainstem/cerebellum "
                f"voxels={result.removed_voxels} (RAS)"
            )
        _write_provenance(
            args.provenance,
            command=args.command,
            inputs={"segmentation": args.segmentation, **maps},
            parameters={"removed_labels": sorted((35, 38, 39, 40, 41, 71, 72, 73)), "interpolation": "nearest_neighbor"},
            outputs=output_paths,
        )
    elif args.command == "crop-tissue-maps":
        cropped = crop_toads_tissue_maps(
            _load_nifti_gz(args.gm),
            _load_nifti_gz(args.wm_fill),
            _load_nifti_gz(args.wm_mask),
            edge_width=args.edge_width,
        )
        output_paths = {
            "gm": args.output_dir / "gm_cropped.nii.gz",
            "wm_fill": args.output_dir / "wmfill_cropped.nii.gz",
            "wm_mask": args.output_dir / "wmmask_cropped.nii.gz",
        }
        collisions = [path for path in output_paths.values() if path.exists()]
        if collisions:
            raise FileExistsError(
                "Refusing to overwrite crop output(s): "
                + ", ".join(str(path) for path in collisions)
            )
        args.output_dir.mkdir(parents=True, exist_ok=True)
        images = {
            "gm": cropped.gray_matter,
            "wm_fill": cropped.white_matter_fill,
            "wm_mask": cropped.white_matter_mask,
        }
        for name, image in images.items():
            _save_nifti_gz(image, output_paths[name])
            print(f"Wrote {output_paths[name]} (RAS; bounds={cropped.crop_parameters.bounds})")
        _write_provenance(
            args.provenance,
            command=args.command,
            inputs={"gm": args.gm, "wm_fill": args.wm_fill, "wm_mask": args.wm_mask},
            parameters={
                "threshold": 0.0,
                "edge_width": args.edge_width,
                "bounds": [list(axis) for axis in cropped.crop_parameters.bounds],
            },
            outputs=output_paths,
        )
    elif args.command == "prepare-cruise-inputs":
        prepared = prepare_toads_cruise_inputs(
            _load_nifti_gz(args.gm),
            _load_nifti_gz(args.wm_fill),
            _load_nifti_gz(args.wm_mask),
            segmentation=(
                None if args.segmentation is None else _load_nifti_gz(args.segmentation)
            ),
            remove_cerebellum=args.remove_cerebellum,
            crop_edge_width=args.edge_width,
        )
        output_paths = {
            "gm_crop": args.output_dir / "gm_cropped.nii.gz",
            "wm_fill_crop": args.output_dir / "wmfill_cropped.nii.gz",
            "wm_mask_crop": args.output_dir / "wmmask_cropped.nii.gz",
            "wm_fill_topology_corrected": args.output_dir / "wmfill_topology_corrected.nii.gz",
        }
        collisions = [path for path in output_paths.values() if path.exists()]
        if collisions:
            raise FileExistsError(
                "Refusing to overwrite prepared CRUISE input(s): "
                + ", ".join(str(path) for path in collisions)
            )
        args.output_dir.mkdir(parents=True, exist_ok=True)
        images = {
            "gm_crop": prepared.gray_matter,
            "wm_fill_crop": prepared.white_matter_fill,
            "wm_mask_crop": prepared.white_matter_mask,
            "wm_fill_topology_corrected": prepared.topology_corrected_white_matter_fill,
        }
        for name, image in images.items():
            _save_nifti_gz(image, output_paths[name])
            print(f"Wrote {output_paths[name]} (RAS)")
        parameters = {
            "remove_cerebellum": args.remove_cerebellum,
            "removed_voxel_counts": prepared.removed_voxel_counts,
            "crop_edge_width": args.edge_width,
            "crop_bounds": [list(axis) for axis in prepared.crop_parameters.bounds],
            "topology": {
                "foreground_background_connectivity": "(6,18)",
                "paint_threshold": 0.5,
                "lowest_level": 0.0,
                "highest_level": 1.0,
                "regularize": 1e-4,
                "multi_atlas_refinement": False,
            },
            "stage_order": prepared.stage_order,
        }
        _write_provenance(
            args.provenance,
            command=args.command,
            inputs={
                "gm": args.gm,
                "wm_fill": args.wm_fill,
                "wm_mask": args.wm_mask,
                "segmentation": args.segmentation,
            },
            parameters=parameters,
            outputs=output_paths,
        )
    elif args.command == "toads-cruise-core":
        if (
            args.base_preparation_provenance is not None
            and args.use_updated_csf_in_ace == 2
            and args.boundary_csf is None
        ):
            raise ValueError(
                "ACE mode 2 in the selected base workflow requires --boundary-csf"
            )
        prepared_crop_parameters = None
        if args.base_preparation_provenance is not None:
            if args.remove_cerebellum or args.segmentation is not None:
                raise ValueError(
                    "base preparation already performed cerebellum removal; do not repeat it in TGDM core"
                )
            provenance = json.loads(args.base_preparation_provenance.read_text(encoding="utf-8"))
            crop = provenance.get("parameters", {}).get("crop", {})
            from pymacruise.cropping import CropParameters

            try:
                prepared_crop_parameters = CropParameters(
                    original_shape=tuple(int(value) for value in crop["original_shape"]),
                    bounds=tuple(
                        tuple(int(value) for value in bound)
                        for bound in crop["bounds_inclusive"]
                    ),
                    background=0.0,
                    original_affine=np.asarray(crop["original_affine"], dtype=float),
                )
            except (KeyError, TypeError, ValueError) as exc:
                raise ValueError(
                    "base preparation provenance lacks valid MaSeg crop geometry"
                ) from exc
        elif args.remove_cerebellum and args.segmentation is None:
            raise ValueError("--segmentation is required with --remove-cerebellum")
        core_parameters = TGDMBaselineParameters(
            white_matter_iso=args.wm_iso_level,
            initial_iterations=args.tgdm_initial_iterations,
            inner_iterations=args.tgdm_inner_iterations,
            central_iterations=args.tgdm_central_iterations,
            # The selected MATLAB command wrapper passes IterCentralSurf to
            # the Java outer-iteration parameter as well.
            outer_iterations=args.tgdm_central_iterations,
        )
        result = run_toads_cruise_core(
            _load_nifti_gz(args.gm),
            _load_nifti_gz(args.wm_fill),
            _load_nifti_gz(args.wm_mask),
            brain_mask=(
                None if args.brain_mask is None else _load_nifti_gz(args.brain_mask)
            ),
            brain_mask_level_set=(
                None if args.brain_mask_level_set is None
                else _load_nifti_gz(args.brain_mask_level_set)
            ),
            segmentation=(
                None if args.segmentation is None else _load_nifti_gz(args.segmentation)
            ),
            remove_cerebellum=args.remove_cerebellum,
            crop_edge_width=args.edge_width,
            ace_diffusion_iterations=args.ace_diffusion_iterations,
            boundary_csf=(
                None if args.boundary_csf is None else _load_nifti_gz(args.boundary_csf)
            ),
            ace_use_updated_csf_in_ace=args.use_updated_csf_in_ace,
            gvf_lambda=args.gvf_lambda,
            gvf_iterations=args.gvf_iterations,
            gvf_solver_tolerance=args.gvf_solver_tolerance,
            tgdm_parameters=core_parameters,
            prepared_crop_parameters=prepared_crop_parameters,
            topology_propagation=args.topology_propagation,
            topology_source_axis_order=args.topology_source_axis_order,
        )
        args.output_dir.mkdir(parents=True, exist_ok=True)
        images = {
            "gm_cropped": result.preparation.gray_matter,
            "wmfill_cropped": result.preparation.white_matter_fill,
            "wmmask_cropped": result.preparation.white_matter_mask,
            "wmfill_topology_corrected": result.preparation.topology_corrected_white_matter_fill,
            "ace_enhanced_gm": result.ace.enhanced_gray_matter,
            "ace_skeleton": result.ace.skeleton,
            "ace_thinned_skeleton": result.ace.thinned_skeleton,
            "gvf": result.gvf.vector_field,
            "inner": result.inner_native,
            "central": result.central_native,
            "outer": result.outer_native,
        }
        output_paths = {name: args.output_dir / f"{name}.nii.gz" for name in images}
        collisions = [path for path in output_paths.values() if path.exists()]
        if collisions:
            raise FileExistsError(
                "Refusing to overwrite CRUISE core output(s): "
                + ", ".join(str(path) for path in collisions)
            )
        for name, image in images.items():
            _save_nifti_gz(image, output_paths[name])
            print(f"Wrote {output_paths[name]} (RAS)")
        core_options = {
            "topology_propagation": args.topology_propagation,
            "topology_source_axis_order": args.topology_source_axis_order,
            "remove_cerebellum": args.remove_cerebellum,
            "brain_mask": (
                None if args.brain_mask is None else str(args.brain_mask.resolve())
            ),
            "brain_mask_level_set": (
                None if args.brain_mask_level_set is None
                else str(args.brain_mask_level_set.resolve())
            ),
            "base_preparation_provenance": (
                None if args.base_preparation_provenance is None
                else str(args.base_preparation_provenance.resolve())
            ),
            "removed_voxel_counts": result.preparation.removed_voxel_counts,
            "crop_edge_width": args.edge_width,
            "crop_bounds": [list(axis) for axis in result.preparation.crop_parameters.bounds],
            "ace": {
                "intensity_threshold": 126.9,
                "tensor_alpha": 1.6,
                "gaussian_alpha": 1.8,
                "diffusion_iterations": args.ace_diffusion_iterations,
                "updated_multi_atlas_csf_mode": args.use_updated_csf_in_ace,
                "multi_atlas_csf_boundary": (
                    None if args.boundary_csf is None else str(args.boundary_csf.resolve())
                ),
                "multi_atlas_csf_boundary_supplied": args.boundary_csf is not None,
            },
            "gvf": {
                "lambda": args.gvf_lambda,
                "max_iterations": args.gvf_iterations,
                "solver_tolerance": args.gvf_solver_tolerance,
            },
            "tgdm": asdict(core_parameters),
            "uncrop_background": 20.0,
            "stage_order": [
                *result.preparation.stage_order,
                "ACE",
                "generalizedGVF",
                "nestedTGDM",
                "inverseCrop",
            ],
            "visualization_surfaces": False,
        }
        _write_provenance(
            args.provenance,
            command=args.command,
            inputs={
                "gm": args.gm,
                "wm_fill": args.wm_fill,
                "wm_mask": args.wm_mask,
                "boundary_csf": args.boundary_csf,
                "segmentation": args.segmentation,
            },
            parameters=core_options,
            outputs=output_paths,
        )
    elif args.command == "surface-extract":
        surface_format_for_path(args.output)
        mesh = extract_levelset_surface(_load_nifti_gz(args.level_set), level=args.level)
        write_surface(mesh, args.output)
        print(f"Wrote {args.output} (RAS mm)")
        _write_provenance(
            args.provenance,
            command=args.command,
            inputs={"level_set": args.level_set},
            parameters={"level": args.level, "coordinate_frame": "RAS", "units": "mm"},
            outputs={"surface": args.output},
        )
    elif args.command == "surface-convert":
        surface_format_for_path(args.output)
        mesh = read_surface(args.input, input_frame=args.input_frame)
        for path in args.point_data:
            mesh = load_gifti_point_data(mesh, path)
        if args.data_output is not None:
            write_gifti_point_data(mesh, args.data_output)
        write_surface(mesh, args.output)
        print(f"Wrote {args.output} (RAS mm)")
        _write_provenance(
            args.provenance, command=args.command,
            inputs={"surface": args.input, **{f"point_data_{i}": p for i, p in enumerate(args.point_data)}},
            parameters={"input_frame": args.input_frame},
            outputs={"surface": args.output, **({"point_data": args.data_output} if args.data_output is not None else {})},
        )
    elif args.command == "surface-info":
        mesh = read_surface(args.input, input_frame=args.input_frame)
        result = {
            "vertex_count": len(mesh.vertices), "triangle_count": len(mesh.faces),
            "coordinate_frame": mesh.coordinate_frame, "units": mesh.units,
            "bounds_mm": [mesh.vertices.min(axis=0).tolist(), mesh.vertices.max(axis=0).tolist()],
            "metadata": dict(mesh.metadata), "gifti_dataspace": mesh.gifti_dataspace,
            "point_data": {name: {"shape": list(data.shape),
                                   "intent": mesh.point_data_intents.get(name),
                                   "metadata": dict(mesh.point_data_metadata.get(name, {}))}
                           for name, data in mesh.point_data.items()},
            "labels": {} if mesh.label_table is None else mesh.label_table.get_labels_as_dict(),
        }
        rendered = json.dumps(result, indent=2) + "\n"
        if args.output is not None:
            args.output.parent.mkdir(parents=True, exist_ok=True)
            args.output.write_text(rendered, encoding="utf-8")
        print(rendered, end="")
    elif args.command == "thickness-levelset":
        _require_nifti_gz_output(args.output)
        result = levelset_subtraction_thickness(
            _load_nifti_gz(args.inner), _load_nifti_gz(args.outer), iso_level=args.iso_level
        )
        _save_nifti_gz(result.image, args.output)
        print(
            f"Wrote {args.output}; mean={result.mean_mm:.8g} mm, "
            f"SD={result.standard_deviation_mm:.8g} mm, "
            f"crossing_voxels={result.crossing_voxel_count}"
        )
        _write_provenance(
            args.provenance,
            command=args.command,
            inputs={"inner_level_set": args.inner, "outer_level_set": args.outer},
            parameters={"iso_level": args.iso_level},
            outputs={"thickness_volume": args.output},
        )
    elif args.command == "thickness-surface":
        surface_format_for_path(args.inner_output)
        if args.central_output is not None:
            surface_format_for_path(args.central_output)
        inner = read_surface(args.inner)
        outer = read_surface(args.outer)
        central = None if args.central is None else read_surface(args.central)
        if (central is None) != (args.central_output is None):
            raise ValueError("--central and --central-output must be supplied together")
        result = closest_point_thickness(inner, outer, central=central)
        write_surface(result.inner_surface, args.inner_output)
        if result.central_surface is not None and args.central_output is not None:
            write_surface(result.central_surface, args.central_output)
        print(
            f"Mean surface thickness={result.mean_mm:.8g} mm, "
            f"SD={result.standard_deviation_mm:.8g} mm, "
            f"nonzero_vertices={result.nonzero_vertex_count}"
        )
        print(
            f"Mean inner-to-outer thickness (original MaCRUISE mean_thickness)="
            f"{result.inner_to_outer_mean_mm:.8g} mm, "
            f"SD={result.inner_to_outer_standard_deviation_mm:.8g} mm, "
            f"vertices={result.vertex_count}"
        )
        surface_outputs: dict[str, Path] = {"inner_surface_with_measurements": args.inner_output}
        if args.central_output is not None:
            surface_outputs["central_surface_with_measurements"] = args.central_output
        _write_provenance(
            args.provenance,
            command=args.command,
            inputs={"inner_surface": args.inner, "outer_surface": args.outer, "central_surface": args.central},
            parameters={"central_surface_enabled": central is not None},
            outputs=surface_outputs,
        )
    elif args.command == "base-surface-thickness":
        levelset_paths = {
            "inner": args.inner_levelset,
            "central": args.central_levelset,
            "outer": args.outer_levelset,
        }
        levelsets = {
            name: normalize_image_to_ras(
                _load_nifti_gz(path), source_name=f"{name} level set"
            )
            for name, path in levelset_paths.items()
        }
        reference = levelsets["inner"]
        for name, image in levelsets.items():
            if image.shape != reference.shape or not np.allclose(
                image.affine, reference.affine, rtol=0, atol=1e-4
            ):
                raise ValueError(f"{name} level set must share the inner RAS grid")
        args.output_dir.mkdir(parents=True, exist_ok=True)
        outputs = {
            "inner_surface": args.output_dir / f"inner_surface.{args.surface_format}",
            "central_surface": args.output_dir / f"central_surface.{args.surface_format}",
            "outer_surface": args.output_dir / f"outer_surface.{args.surface_format}",
            "inner_surface_with_thickness": args.output_dir / f"inner_surface_thickness.{args.surface_format}",
            "levelset_thickness": args.output_dir / "thickness_levelset.nii.gz",
            "summary": args.output_dir / "thickness_summary.json",
        }
        collision_paths = list(outputs.values())
        if args.provenance is not None:
            collision_paths.append(args.provenance)
        if any(path.exists() for path in collision_paths):
            raise FileExistsError("Refusing to overwrite base surface/thickness product(s)")
        meshes = {
            name: extract_levelset_surface(image, level=0.0)
            for name, image in levelsets.items()
        }
        surface_result = closest_point_thickness(meshes["inner"], meshes["outer"])
        volume_result = levelset_subtraction_thickness(
            levelsets["inner"], levelsets["outer"], iso_level=0.0
        )

        def finite_or_none(value: float) -> float | None:
            return float(value) if np.isfinite(value) else None
        for name in ("inner", "central", "outer"):
            write_surface(meshes[name], outputs[f"{name}_surface"])
        write_surface(surface_result.inner_surface, outputs["inner_surface_with_thickness"])
        _save_nifti_gz(volume_result.image, outputs["levelset_thickness"])
        summary = {
            "schema_version": 1,
            "coordinate_frame": "RAS",
            "surface_units": "mm",
            "mesh_method": "PyMaCRUISE source-derived JIST IsoSurfaceOnGrid connectivity-18 templates",
            "mesh_connectivity": 18,
            "levelset_thickness": {
                "method": "absolute inner/outer level-set subtraction",
                "iso_level": 0.0,
                "mean_mm": finite_or_none(volume_result.mean_mm),
                "standard_deviation_mm": finite_or_none(volume_result.standard_deviation_mm),
                "minimum_mm": finite_or_none(volume_result.minimum_mm),
                "maximum_mm": finite_or_none(volume_result.maximum_mm),
                "crossing_voxel_count": volume_result.crossing_voxel_count,
            },
            "surface_thickness": {
                "method": "symmetric closest-point distance from inner to outer surface",
                "point_data_field": "mean_thickness_mm",
                "mean_mm": finite_or_none(surface_result.mean_mm),
                "standard_deviation_mm": finite_or_none(surface_result.standard_deviation_mm),
                "nonzero_vertex_count": surface_result.nonzero_vertex_count,
            },
            "surface_thickness_inner_to_outer": {
                "method": (
                    "one-sided closest-point distance from each inner vertex to the outer "
                    "surface, averaged over all inner vertices (original MaCRUISE "
                    "whole_thickness / mean_thickness)"
                ),
                "point_data_field": "distance_inner_to_outer_mm",
                "mean_mm": finite_or_none(surface_result.inner_to_outer_mean_mm),
                "standard_deviation_mm": finite_or_none(
                    surface_result.inner_to_outer_standard_deviation_mm
                ),
                "vertex_count": surface_result.vertex_count,
            },
        }
        summary_path = outputs["summary"]
        summary_path.write_text(json.dumps(summary, indent=2, sort_keys=True, allow_nan=False) + "\n")
        for name, path in outputs.items():
            print(f"Wrote {name}: {path}")
        _write_provenance(
            args.provenance,
            command=args.command,
            inputs={f"{name}_levelset": path for name, path in levelset_paths.items()},
            parameters={
                "iso_level": 0.0,
                "coordinate_frame": "RAS",
                "surface_units": "mm",
                "mesh_method": "PyMaCRUISE source-derived JIST IsoSurfaceOnGrid connectivity-18 templates",
            },
            outputs={**outputs, "provenance": args.provenance},
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
