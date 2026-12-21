"""
Image-based cell or nucleus segmentation using CellPose (no SOPA patching and image optimization)

Input:
    Existing SpatialData Zarr stores or TIFF images

Output:
    Reduced SpatialData Zarr stores containing segmentation results.
    => segmentation mask registered back to original Zarr store

Stages:
    1. Export selected image channels to TIFF (unless a TIFF is provided as input)
    2. Runs cellpose CLI
    3. Register segmentation mask (shapes) to original Zarr store (2D only)

NOTE (beta):
    Supports 2D segmentation only - 3D parameters exposed, but registration problem not solved
    Supports Zarr stores only
"""

from pathlib import Path
import hashlib
import json
import subprocess
import sys


# ----------------------- Global configuration ----------------------- #

configfile: "cellposeFullImage.yaml"

RESOURCES = {"threads": 4, "mem_mb": 16000, "time": "04:00:00", "partition": "short"}
RESOURCES.update(config.get("resources", {})

ZARR_DIR = Path(config["zarr_dir"])
OUTDIR = Path(config.get("segment_dir", "cellpose.cli.dir"))

# Validate segmentation parameters
IMAGE_KEY = config.get("image_key", "image")
CHANNELS = config["channels"]
if isinstance(CHANNELS, str):
    CHANNELS = [x.strip() for x in CHANNELS.split(",") if x.strip()]
if not 1 <= len(CHANNELS) <= 3:
    raise ValueError("Specify 1 to 3 named image channels.")

CP = config["cp_config"]
if CP.get("no_norm") and CP.get("norm_percentile") is not None:
    raise ValueError("Choose either no_norm or norm_percentile, not both")

# Create unique HASH for exported image
EXPORT_PARAMS = {"image_key": IMAGE_KEY, "channels": CHANNELS, "scale": "scale0"}
IMAGE_HASH = hashlib.sha256(json.dumps(EXPORT_PARAMS, sort_keys=True).encode()).hexdigest()[:12]

# Exclude output mask name and execution resources from the unique segmentation HASH
CP_PARAMS = {"image": EXPORT_PARAMS, "cellpose": {
    k: v for k, v in CP.items() if k not in ("use_gpu", "gpu_device")
}}
CP_HASH = hashlib.sha256(json.dumps(CP_PARAMS, sort_keys=True).encode()).hexdigest()[:12]
MASK_KEY = config.get("mask_key") or f"cellpose_{CP_HASH}"


# ----------------------- Sample selection ----------------------- #

if config.get("sample_ids") is not None:
    SAMPLE_IDS = config["sample_ids"]
    
    if isinstance(SAMPLE_IDS, str):
        SAMPLE_IDS = [
            s.strip()
            for s in SAMPLE_IDS.split(",")
            if s.strip()
        ]

else:
    SAMPLE_IDS = sorted(
        p.name.removesuffix(".zarr")
        for p in ZARR_DIR.glob("*.zarr")
        if p.is_dir()
    )

if not SAMPLE_IDS:
    raise ValueError("No samples found or specified.")

missing_samples = [
    sample for sample in SAMPLE_IDS
    if not (ZARR_DIR / f"{sample}.zarr").is_dir()
]

if missing_samples:
    raise ValueError(
        f"Samples not found in {ZARR_DIR}: {', '.join(missing_samples)}"
    )

if len(SAMPLE_IDS) != len(set(SAMPLE_IDS)):
    raise ValueError("Duplicate sample IDs detected.")


def original_zarr(wc):
    return str(ZARR_DIR / f"{wc.sample}.zarr")


# ----------------------- Targets ----------------------- #

rule full:
    input:
        expand(
            str(OUTDIR / f"logs/{{sample}}_cellposeRegister_{MASK_KEY}_{CP_HASH}.sentinel"),
            sample=SAMPLES,
        )
    localrule: True
    shell:
        'echo "=======> All done! <======="'


# ----------------------- Segmentation setup ----------------------- #

rule run_cellpose:
    output:
        mask=str(OUTDIR / f"runs/{{sample}}/{CP_HASH}/cellpose_masks.tif")
    params:
        zarr=original_zarr
    threads: CP_THREADS
    resources:
        **RESOURCES
    log:
        str(OUTDIR / f"logs/{{sample}}_cellpose_{CP_HASH}.log")
    run:
        Path(output.mask).parent.mkdir(parents=True, exist_ok=True)
        Path(log[0]).parent.mkdir(parents=True, exist_ok=True)

        command = [
            sys.executable, "-m", "spatialhub.scripts.runCellpose",
            params.zarr,
            output.mask,
            "--image-key", IMAGE_KEY,
            "--channels", *CHANNELS,
            "--cp-config-json", json.dumps(CP),
        ]

        with open(log[0], "w") as handle:
            subprocess.run(
                command,
                stdout=handle,
                stderr=subprocess.STDOUT,
                check=True,
            )


if not DO_3D:
    rule prepare_geojson:
        input:
            lambda wc: SHAPE_DICT[wc.smp],
        output:
            os.path.join(GEOJSON_DIR, "{smp}", f"{SHAPE_KEY}.geojson"),
        log:
            os.path.join(GEOJSON_DIR, "{smp}", f"prep_geojson.{SHAPE_KEY}.log"),
        resources:
            **RESOURCES,
        params:
            t2g=lambda wc, input: input[0].lower().endswith((".tif", ".tiff")),
        shell:
            """
            if [ "{params.t2g}" = "True" ]; then
                python -m spatialhub.scripts.convTiff2Geojson \
                    {output:q} \
                    --in-tiff {input:q} \
                    >{log:q} 2>&1
            else
                ln -s "$(realpath {input:q})" {output:q}
                echo "Input shape file is already a GeoJSON. Created symlink to {output}." >{log:q}
            fi
            """
        
    rule register_mask:
        input:
            mask=str(OUTDIR / f"runs/{{sample}}/{CP_HASH}/input_cp_masks.tif")
        output:
            sentinel=touch(str(OUTDIR / f"logs/{{sample}}_cellposeRegister_{MASK_KEY}_{CP_HASH}.sentinel"))
        params:
            zarr=original_zarr,
            overwrite=bool(config.get("overwrite_mask", False))
        threads: 1
        resources:
            **RESOURCES
        log:
            str(OUTDIR / f"logs/{{sample}}_cellposeRegister_{MASK_KEY}_{CP_HASH}.log")
        run:
            python -m spatialhub.scripts.addZarrShape \
                sample.zarr --geojson-path cells.geojson \
                --key cellpose_26712871f38e --index label \
                --image-key image --mask-tiff masks.tif
