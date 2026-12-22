# Overview

## Introduction

SpatialHub is a collection of modular and reproducible workflows for the processing of spatial transcriptomics data. It provides a common framework for data from different technologies, building on established open-source tools and standardised data structures.

SpatialHub is designed to:

- Support technology-independent processing wherever possible
- Provide modular workflows that can be run independently or in combination
- Handle large datasets using high-performance computing (HPC) infrastructure
- Facilitate reproducible analyses through Snakemake workflows and YAML configuration files

## Supported technologies

- CosMx Spatial Molecular Imager (Bruker)
- Visium HD (10x Genomics)

Support for additional technologies is under development.

## Data structures

SpatialHub relies on two complementary data structures:

- **[SpatialData](https://spatialdata.scverse.org/):** the central spatial data structure, stored in Zarr format, integrating images, labels, transcripts, spatial geometries and associated tables within a common framework.
- **[AnnData](https://anndata.readthedocs.io/):** annotated expression matrices, stored in H5AD format, facilitating quality control and downstream analysis.

## Workflows

SpatialHub workflows cover:

- **Data preparation:** conversion of technology-specific data into SpatialData objects.
- **Segmentation and spatial annotation:** generation of alternative cell segmentations and integration of additional spatial elements.
- **Expression quantification:** extraction of pre-existing expression matrices or aggregation of transcripts within defined spatial regions.
- **Quality control:** assessment of data quality and identification of technical artefacts.
- **Downstream analysis:** see the companion repo [spatialhub-analyzer](https://github.com/sansomlab/spatialhub-analyzer).

Workflows are accessible through a common command-line interface and configured using YAML files.

Rather than imposing a fixed analysis pipeline, SpatialHub allows users to select and combine workflows according to their data and analytical objectives.
