#!/usr/bin/env python3

"""Add GeoJSON polygons to a SpatialData Zarr, optionally aligned to an image."""

from pathlib import Path
import numpy as np
import geopandas as gpd
import spatialdata as spd
import tifffile
import xarray as xr
from spatialdata.transformations import get_transformation

from argparse import ArgumentParser as AP
from spatialhub.scripts.utils import die, print_arguments, RESET, GREEN


def image_xy_size(image):
    """Return (height, width) in pixels at the full-resolution image level."""
    if isinstance(image, xr.DataArray):
        sizes = image.sizes
    else:
        try:
            sizes = image["scale0"].ds.sizes
        except (KeyError, AttributeError) as exc:
            raise ValueError("Cannot locate scale0 in the multiscale image.") from exc

    if "x" not in sizes or "y" not in sizes:
        raise ValueError("Image must have x and y axes.")
    if "z" in sizes:
        raise ValueError("3D registration not currently supported.")
    return int(sizes["y"]), int(sizes["x"])


def validate_image_alignment(sdata, image_key, gdf, mask_tiff=None):
    """
    Validate pixel-space polygons against the reference image.

    Return the image's spatial transformations for registration,
    assuming the GeoJSON used the full-resolution image pixel grid.
    """
    if not image_key:
        return None

    if image_key not in sdata.images:
        raise KeyError(f"Image '{image_key}' not found in the Zarr.")
    image = sdata.images[image_key]
    height, width = image_xy_size(image)

    bounds = np.asarray(gdf.total_bounds, dtype=float)
    xmin, ymin, xmax, ymax = bounds
    tolerance = 1e-6
    if not np.isfinite(bounds).all() or (
        xmin < -tolerance or ymin < -tolerance
        or xmax > width + tolerance or ymax > height + tolerance
    ):
        raise ValueError(
            f"GeoJSON bounds {bounds.tolist()} exceed image pixel bounds "
            f"[0, 0, {width}, {height}]."
        )

    if mask_tiff:
        if not mask_tiff.is_file():
            raise FileNotFoundError(mask_tiff)
        with tifffile.TiffFile(mask_tiff) as tif:
            mask_shape = tif.series[0].shape
            if len(mask_shape) != 2:
                raise ValueError("Mask TIFF must be a 2D labelled image.")
            if tuple(mask_shape) != (height, width):
                raise ValueError(
                    f"Mask TIFF shape {mask_shape} does not match "
                    f"image shape {(height, width)}."
                )

    transformations = get_transformation(image, get_all=True)
    if not transformations:
        raise ValueError("Selected image has no spatial transformations.")

    return transformations


def validate_registration(zarr_path, mask_key, n_shapes, expected_ids, transformations):
    '''Verify that the added Shapes element is readable and has the expected identifiers.'''
    check = spd.read_zarr(zarr_path)
    if mask_key not in check.shapes:
        raise RuntimeError(f"Registered shapes element '{mask_key}' was not found.")
    
    registered = check.shapes[mask_key]
    if len(registered) != n_shapes or set(registered.index.astype(str)) != expected_ids:
        raise RuntimeError("Registered shapes count or identifiers do not match GeoJSON.")
    if (
        registered.geometry.isna().any()
        or registered.geometry.is_empty.any()
        or not registered.geometry.is_valid.all()
    ):
        raise RuntimeError(
            "Registered shapes contain missing, empty or invalid geometries."
        )

    if transformations is not None:
        actual = get_transformation(registered, get_all=True)
        if set(actual) != set(transformations):
            raise RuntimeError("Coordinate systems changed during registration.")
        for cs in transformations:
            source_matrix = transformations[cs].to_affine_matrix(
                input_axes=("x", "y"), output_axes=("x", "y")
            )
            written_matrix = actual[cs].to_affine_matrix(
                input_axes=("x", "y"), output_axes=("x", "y")
            )
            if not np.allclose(source_matrix, written_matrix, rtol=1e-6, atol=1e-6):
                raise RuntimeError(
                    f"Coordinate system '{cs}' transformation changed during registration."
                )


def main():
    p = AP(description="Add GeoJSON shapes to the Zarr object.")
    p.add_argument("zarr_path", type=Path, help="Path to the Zarr directory.")
    p.add_argument("--geojson-path", required=True, type=Path, help="Path to the GeoJSON file.")
    p.add_argument("--key", required=True, help="Zarr key for the shapes data.")
    p.add_argument("--index", default="index", help="Index column name in the GeoJSON file.")
    p.add_argument("--image-key", help="Reference image for spatial alignment.")
    p.add_argument("--mask-tiff", type=Path, help="Original segmentation TIFF.")
    p.add_argument("--overwrite", action="store_true", help="Replace an existing shapes element.")
    args = p.parse_args()
    print_arguments(args)

    if not args.zarr_path.is_dir():
        raise FileNotFoundError(args.zarr_path)
    if not args.geojson_path.is_file():
        raise FileNotFoundError(args.geojson_path)
    
    if args.mask_tiff and not args.image_key:
        raise ValueError("--mask-tiff requires --image-key.")

    sdata = spd.read_zarr(args.zarr_path)
    exists = args.key in sdata
    if exists:
        if args.key not in sdata.shapes:
            raise ValueError(f"Element '{args.key}' exists but is not a shapes element.")
        if not args.overwrite:
            raise FileExistsError(f"Element '{args.key}' exists; use --overwrite to replace it.")

    gdf = gpd.read_file(args.geojson_path)
    if gdf.empty:
        raise ValueError("GeoJSON contains no shapes.")
    if gdf.geometry.isna().any() or gdf.geometry.is_empty.any():
        raise ValueError("GeoJSON contains missing or empty geometries.")
    if not gdf.geometry.is_valid.all():
        raise ValueError("GeoJSON contains invalid geometries.")
    
    if args.index not in gdf.columns:
        raise KeyError(f"Index column '{args.index}' not found in GeoJSON.")
    if gdf[args.index].isna().any():
        raise ValueError(f"Missing values in index column '{args.index}'.")
    gdf.set_index(args.index, inplace=True)
    gdf.index = gdf.index.astype(str)
    if not gdf.index.is_unique:
        raise ValueError(f"Duplicate values in index column '{args.index}'.")
    gdf.index.name = None

    # spatialhub Tiff2Geojson converter produces image-pixel coordinates.
    # GeoJSON readers may infer EPSG:4326 (geographic coordinates), so we need to override them.
    gdf.set_crs(None, allow_override=True, inplace=True)
    if (gdf.geometry.area <= 0).any():
        raise ValueError("GeoJSON contains zero-area polygons.")
    
    # Parse and validate the replacement before touching any existing shape.
    transformations = validate_image_alignment(
        sdata, args.image_key, gdf, mask_tiff=args.mask_tiff
    )
    if transformations is None:
        new_shape = spd.models.ShapesModel.parse(gdf)
    else:
        new_shape = spd.models.ShapesModel.parse(gdf, transformations=transformations)

    n_shapes = len(new_shape)
    expected_ids = set(gdf.index)
    
    if exists:
        print(f"Overwriting existing shapes element: {args.key}")
        sdata.delete_element_from_disk(args.key)
        del sdata[args.key]

    sdata[args.key] = new_shape
    sdata.write_element(args.key)

    validate_registration(
        args.zarr_path, args.key, 
        n_shapes, expected_ids, transformations
    )

    print(f"{GREEN}Successfully added shape {args.key}.{RESET}")


if __name__ == "__main__":
    try:
        main()
    except Exception:
        die("Failed to add shape.")
