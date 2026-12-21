"""
Aggregation of Points element into an external AnnData object (cell x gene matrix)

Input:
    Existing SpatialData Zarr stores.

Output:
    H5AD files derived from the specified segmentation mask (Shapes element)
    and for the specified transcripts (Points element)
"""

import os


# ----------------------- Global configuration ----------------------- #

configfile: "aggregateH5AD.yaml"

# [NOTE] this key is set by the CLI, not the config file!
if "lock" in config:
    LOCK = config["lock"].lower()
else:
    LOCK = "false"

RESOURCES = {"threads": 4, "mem_mb": 16000, "time": "04:00:00", "partition": "short"}
RESOURCES.update(config.get("resources", {}))

ZARR_DIR = Path(config["zarr_dir"])

COORDS = config.get("coords", "global")
AGGREG = config.get("agg_func", "sum")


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


def input_zarr(wildcards):
    return str(ZARR_DIR / f"{wildcards.sample}.zarr")


# ----------------------- Targets ----------------------- #

# Points elements used to generate individual and concatenated H5ADs (if applicable)
POINTS_LIST = list(map(str.strip, config["points_from"].split(",")))
POINTS_LABEL = "+".join(POINTS_LIST)

if config["concat"]:
    FULL_TARGETS = expand(
        os.path.join(
            config["h5ad_dir"],
            f"{POINTS_LABEL}.{{shapes}}.{{agg}}.{{coords}}",
            "{cap}.h5ad",
        ),
        cap=SAMPLE_IDS,
        shapes=map(str.strip, config["shapes_by"].split(",")),
        agg=map(str.strip, AGGREG.split(",")),
        coords=map(str.strip, COORDS.split(",")),
    )
else:
    FULL_TARGETS = expand(
        os.path.join(
            config["h5ad_dir"],
            "{points}.{shapes}.{agg}.{coords}",
            "{cap}.h5ad",
        ),
        cap=SAMPLE_IDS,
        points=map(str.strip, config["points_from"].split(",")),
        shapes=map(str.strip, config["shapes_by"].split(",")),
        agg=map(str.strip, AGGREG.split(",")),
        coords=map(str.strip, COORDS.split(",")),
    )

POINTS = "|".join(map(str.strip, config["points_from"].split(",")))
wildcard_constraints:
    points="|".join(POINTS)


rule full:
    input:
        FULL_TARGETS,
    localrule: True
    params:
        lock=LOCK,
        h5ad_dir=config["h5ad_dir"],
    shell:
        """
        if [ {params.lock} = true ]; then
            chmod -R a-w {params.h5ad_dir}
        fi
        echo "=======> All done! <======="
        """


# ----------------------- H5AD generation ----------------------- #

rule make_h5ad:
    input:
        os.path.join(config["zarr_dir"], "{cap}.zarr"),
    output:
        os.path.join(
            config["h5ad_dir"],
            "{points}.{shapes}." + COORDS, 
            "{cap}.h5ad",
        ),
    log:
        os.path.join(
            config["h5ad_dir"],
            "{points}.{shapes}." + COORDS, 
            "aggH5AD.{cap}.log",
        ),
    resources:
        **RESOURCES,
    params:
        coords=COORDS,
        agg_func=AGGREG,
    shell:
        """
        python -m spatialhub.scripts.aggregateH5AD \
            {output:q} \
            --in-zarr {input:q} \
            --points-from {wildcards.points:q} \
            --shapes-by {wildcards.shapes:q} \
            --coords {params.coords} \
            --agg-func {params.agg_func} \
            >{log} 2>&1
        """


rule concatenate_h5ads:
    input:
        lambda wc: [
            os.path.join(
                config["h5ad_dir"],
                f"{p}.{wc.shapes}.{COORDS}",
                f"{wc.cap}.h5ad"
                )
            for p in POINTS
        ]
    output:
        os.path.join(
            config["h5ad_dir"], 
            "+".join(POINTS) + ".{shapes}." + COORDS, 
            "{cap}.h5ad"
        )
    log:
        os.path.join(
            config["h5ad_dir"], 
            "+".join(POINTS) + ".{shapes}." + COORDS, 
            "concatH5AD.{cap}.log"
        )
    resources:
        **RESOURCES,
    params:
        points_from=config["points_from"],
        h5ad_dir=config["h5ad_dir"]
    shell:
        """
        python -m spatialhub.scripts.concatenateH5AD \
            {output:q} \
            {input:q} \
            >{log} 2>&1
        """