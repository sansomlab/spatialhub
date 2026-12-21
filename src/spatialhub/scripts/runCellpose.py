#!/usr/bin/env python3
"""Run Cellpose on the full-resolution image in a SpatialData Zarr.

No input TIFF is written. Output is a 2D (YX) or 3D (ZYX) labelled TIFF.
The output uses image pixel coordinates; registration is a separate step.

Example:
    python -m spatialhub.scripts.runCellpose sample.zarr masks.tif \
        --image-key image --channels DNA \
        --cp-config-json '{"model":"cpsam_v2","do_3D":false}'
"""

import json
import os
from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import spatialdata as spd
import tifffile
import xarray as xr

from spatialhub.scripts.utils import print_arguments


SUPPORTED_OPTIONS = {
    "model", "do_3D", "anisotropy", "flow3D_smooth", "diameter",
    "min_size", "flow_threshold", "cellprob_threshold", "batch_size", "niter",
    "norm_percentile", "no_norm", "exclude_on_edges", "use_gpu", "gpu_device",
    "augment", "no_resample", "tile_overlap", "max_size_fraction",
}


def read_image(zarr_path, image_key, channels, do_3d):
    """Load selected channels of scale0 into RAM as YXC or ZYXC."""
    sdata = spd.read_zarr(zarr_path)
    if image_key not in sdata.images:
        raise KeyError(f"Image '{image_key}' not found in {zarr_path}.")

    image = sdata.images[image_key]
    if not isinstance(image, xr.DataArray):
        try:
            dataset = image["scale0"].ds
        except (KeyError, AttributeError) as exc:
            raise ValueError("Cannot locate scale0 in multiscale image.") from exc
        if len(dataset.data_vars) != 1:
            raise ValueError("Expected exactly one image array in scale0.")
        image = next(iter(dataset.data_vars.values()))

    spatial_axes = ("z", "y", "x") if do_3d else ("y", "x")
    expected_axes = set(spatial_axes) | {"c"}
    if set(image.dims) != expected_axes:
        raise ValueError(
            f"Expected axes {sorted(expected_axes)} for do_3D={do_3d}, "
            f"found {image.dims}."
        )
    if do_3d and image.sizes["z"] < 2:
        raise ValueError("3D Cellpose requires at least two Z planes.")

    if len(channels) != len(set(channels)) or not 1 <= len(channels) <= 3:
        raise ValueError("Specify one to three distinct channel names.")
    if "c" not in image.coords:
        raise ValueError("Image has no named channel coordinate 'c'.")

    available = image.coords["c"].values.tolist()
    missing = [channel for channel in channels if channel not in available]
    if missing:
        raise ValueError(f"Unknown channels {missing}; available: {available}.")

    selected = image.sel(c=channels).transpose(*spatial_axes, "c")
    data = selected.data
    data = data.compute() if hasattr(data, "compute") else data
    data = np.asarray(data)
    if not (np.issubdtype(data.dtype, np.integer) or
            np.issubdtype(data.dtype, np.floating)):
        raise TypeError(f"Image must be numeric; got {data.dtype}.")

    print(f"Loaded image: channels={channels}, shape={data.shape}, dtype={data.dtype}")
    return data


def segment(image, cp):
    """Run Cellpose v4 and return a validated integer label mask."""
    import torch
    from cellpose import models, utils

    use_gpu = bool(cp.get("use_gpu", False))
    if use_gpu:
        device_index = int(cp.get("gpu_device", 0))
        if not torch.cuda.is_available() or not 0 <= device_index < torch.cuda.device_count():
            raise RuntimeError("Requested CUDA GPU is unavailable or has an invalid index.")
        device = torch.device(f"cuda:{device_index}")
    else:
        device = torch.device("cpu")

    do_3d = bool(cp.get("do_3D", False))
    percentiles = cp.get("norm_percentile")
    if cp.get("no_norm", False):
        if percentiles is not None:
            raise ValueError("Choose either no_norm or norm_percentile, not both.")
        normalize = False
    else:
        if percentiles is None:
            percentiles = [1, 99]
        if (len(percentiles) != 2 or
                not 0 <= percentiles[0] < percentiles[1] <= 100):
            raise ValueError("norm_percentile must be [low, high] within 0..100.")
        normalize = {"percentile": percentiles}

    smoothing = cp.get("flow3D_smooth", 0)
    if isinstance(smoothing, (list, tuple)):
        if len(smoothing) != 3:
            raise ValueError("flow3D_smooth must be a scalar or three ZYX values.")
        smoothing = list(smoothing)
    elif not isinstance(smoothing, (int, float)):
        raise TypeError("flow3D_smooth must be numeric.")
    if (any(v < 0 for v in smoothing) if isinstance(smoothing, list) else smoothing < 0):
        raise ValueError("flow3D_smooth cannot be negative.")

    model_name = cp.get("model", "cpsam_v2")
    known_models = set(models.MODEL_NAMES) | set(models.get_user_models())
    if model_name not in known_models and not Path(model_name).is_file():
        raise ValueError(f"Unknown Cellpose model or missing model file: {model_name}")

    model = models.CellposeModel(
        gpu=use_gpu,
        device=device,
        pretrained_model=model_name,
    )
    print(f"Cellpose model: {model.pretrained_model}; device: {device}")
    masks, _, _ = model.eval(
        image,
        channel_axis=-1,
        z_axis=0 if do_3d else None,
        do_3D=do_3d,
        anisotropy=cp.get("anisotropy", 1.0) if do_3d else None,
        flow3D_smooth=smoothing if do_3d else 0,
        diameter=cp.get("diameter", 30),
        min_size=cp.get("min_size", 15),
        flow_threshold=cp.get("flow_threshold", 0.4),
        cellprob_threshold=cp.get("cellprob_threshold", 0.0),
        batch_size=cp.get("batch_size", 8),
        niter=cp.get("niter"),
        normalize=normalize,
        augment=cp.get("augment", False),
        resample=not cp.get("no_resample", False),
        tile_overlap=cp.get("tile_overlap", 0.1),
        max_size_fraction=cp.get("max_size_fraction", 0.4),
    )

    if cp.get("exclude_on_edges", False):
        masks = utils.remove_edge_masks(masks)

    expected_shape = image.shape[:-1]
    if masks.shape != expected_shape:
        raise ValueError(f"Mask shape {masks.shape} differs from image {expected_shape}.")
    if not np.issubdtype(masks.dtype, np.integer):
        raise TypeError(f"Cellpose returned noninteger labels: {masks.dtype}.")
    if masks.min() < 0 or masks.max() > np.iinfo(np.int32).max:
        raise ValueError("Mask labels must fit within nonnegative int32.")
    if masks.max() == 0:
        raise ValueError("Cellpose returned no cells.")
    if not np.any(masks == 0):
        raise ValueError("Mask has no background (label 0), as required by the GeoJSON converter.")
    return masks


def main():
    p = ArgumentParser(description="Segment a SpatialData Zarr image using Cellpose v4.")
    p.add_argument("zarr_path", type=Path, help="Input SpatialData Zarr directory.")
    p.add_argument("mask_out", type=Path, help="Output label TIFF (YX or ZYX).")
    p.add_argument("--image-key", required=True, help="SpatialData image element key.")
    p.add_argument("--channels", nargs="+", required=True, help="One to three channel names.")
    p.add_argument("--cp-config-json", default="{}", help="JSON object with cp_config options.")
    args = p.parse_args()
    print_arguments(args)

    if not args.zarr_path.is_dir():
        raise FileNotFoundError(args.zarr_path)
    cp = json.loads(args.cp_config_json)
    if not isinstance(cp, dict):
        raise ValueError("--cp-config-json must contain a JSON object.")
    unknown = set(cp) - SUPPORTED_OPTIONS
    if unknown:
        raise ValueError(f"Unrecognized cp_config options: {sorted(unknown)}")

    do_3d = bool(cp.get("do_3D", False))
    image = read_image(args.zarr_path, args.image_key, args.channels, do_3d)
    masks = segment(image, cp)

    args.mask_out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".cellpose_", dir=args.mask_out.parent) as tmpdir:
        temporary = Path(tmpdir) / args.mask_out.name
        tifffile.imwrite(
            temporary,
            masks,
            photometric="minisblack",
            metadata={"axes": "ZYX" if do_3d else "YX"},
        )
        os.replace(temporary, args.mask_out)

    print(f"Wrote mask: {args.mask_out}; shape={masks.shape}, max_label={int(masks.max())}")


if __name__ == "__main__":
    main()
