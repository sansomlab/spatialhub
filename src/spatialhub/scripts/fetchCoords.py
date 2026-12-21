import os
import spatialdata as spd

from argparse import ArgumentParser as AP
from pathlib import Path
from spatialhub.scripts.utils import die, print_arguments, RESET, GREEN


def main():
    p = AP(description="Fetch spatial coordinates (centroids) of cells from SpatialData Zarr file.")
    p.add_argument("csvout", help="Output CSV file path.")
    p.add_argument("--in-zarr", help="Input Zarr file path.")
    p.add_argument("--shapes", required=True, help="Shapes (segmentation mask) to fetch coordinates for.")
    )
    args = p.parse_args()
    print_arguments(args)

    if os.path.exists(args.csvout):
        raise FileExistsError(f"Output file {args.csvout} already exists.")

    sdata = spd.read_zarr(args.in_zarr)
    coords = spd.get_centroids(sdata[args.shapes]).compute()
    coords["sample_id"] = Path(args.in_zarr).stem
    coords["instance_id"] = coords.index
    print(coords)

    coords.to_csv(args.csvout, index=False)

    print(f"{GREEN}Successfully extracted coordinates.{RESET}")


if __name__ == "__main__":
    try:
        main()
    except Exception:
        die("Failed to extract coordinates.")
