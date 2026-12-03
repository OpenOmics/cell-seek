# <code>cell-seek <b>run</b></code>

## 1. About
The `cell-seek` executable is composed of several inter-related sub commands. Please see `cell-seek -h` for all available options.

This part of the documentation describes options and concepts for <code>cell-seek <b>run</b></code> sub command in more detail. The following page lists the options applicable to each of the different pipelines available to select via the <code><b>--pipeline</b></code> flag. With minimal configuration, the **`run`** sub command enables you to start running cell-seek pipeline.

Setting up the cell-seek pipeline is fast and easy! In its most basic form, <code>cell-seek <b>run</b></code> only has *five required inputs*.

## 2. Synopsis
```text
$ cell-seek run [--help] \
      [--dry-run] [--job-name JOB_NAME] [--mode {slurm,local}] [--group-jobs] \
      [--sif-cache SIF_CACHE] [--singularity-cache SINGULARITY_CACHE] \
      [--silent] [--threads THREADS] [--tmp-dir TMP_DIR] \
      [--aggregate {mapped, none}] [--exclude-introns] \
      [--chain {auto, TR, IG}] \
      [--libraries LIBRARIES] [--features FEATURES] \
      [--cmo-sample CMOSAMPLE] [--cmo-reference CMOREFERENCE] \
      [--hto-sample HTOSAMPLE] \
      [--ocm-sample OCMSAMPLE] \
      [--probe-set PROBESET] [--probe-sample PROBESAMPLE] \
      [--filter FILTER] [--metadata METADATA] [--create-bam] \
      [--rename RENAME] \
      --input INPUT [INPUT ...] \
      --output OUTPUT \
      --pipeline {gex, ...} \
      --genome {hg38, ...} \
      --cellranger {8.0.1, ...}
```

The synopsis for each command shows its arguments and their usage. Optional arguments are shown in square brackets.

A user **must** provide a list of FastQ (globbing is supported) to analyze via `--input` argument, an output directory to store results via `--output` argument, the version of the pipeline to run via `--pipeline` argument, the reference genome to use via `--genome` argument, and the version of cellranger to use via `--cellranger` argument.

You can always use the `-h` option for information on a specific command.

### 2.1 Pipelines 

The following is an overview of the available pipelines. A detailed breakdown of the required and optional arguments for each of the pipelines can be found within their corresponding pages.

 * [<code><b>GEX</b></code>: Run the cell-seek pipeline for GEX (scRNA) only data.](gex.md)
 * [<code><b>VDJ</b></code>: Run the cell-seek pipeline for VDJ only data.](vdj.md)
 * [<code><b>CITE</b></code>: Run the cell-seek pipeline for CITE-seq data. This can handle GEX + CITE or CITE-seq only data.](cite.md)
 * [<code><b>MULTI</b></code>: Run the cell-seek pipeline using Multi. This can handle a range of data combinations. Use this whenever cell multiplexing is performed using CellRanger (HTO, OCM, Flex), or GEX with VDJ data.](multi.md)
 * [<code><b>ATAC</b></code>: Run the cell-seek pipeline for ATAC only data.](atac.md)
 * [<code><b>Multiome</b></code>: Run the cell-seek pipeline for multiomic (ATAC + GEX) data.](multiome.md)
 * [<code><b>cellsight</b></code>: Build an interactive CellSight application from a Seurat RDS object.](cellsight_command.md)

## 3. Choose an execution mode

| Mode | Where work runs | When to use it |
| --- | --- | --- |
| `--mode slurm` (default) | A Slurm controller job starts Snakemake and submits the workflow jobs. | Distributed runs on a supported cluster. See [Run on Skyline](skyline.md) for Skyline-specific setup. |
| `--mode local` | Snakemake runs within the current allocation, using up to `--threads` cores. | Small runs and debugging on a compute node. |

Add `--dry-run` to initialize the output directory and preview pending rules without submitting workflow jobs. A dry run can check the DAG and its inputs. Container pulls and scheduler capacity come into play during execution.

## 4. Group jobs in GEX { #group-jobs-in-gex }

Add `--group-jobs` to a GEX Slurm run to reduce the number of short jobs in the queue. It is opt-in on every cluster, including Skyline. Snakemake schedules the connected rules in each sample's `seuratQC` group together on one node. Sample groups can run independently as their inputs become available. For `--mode local`, omit the flag. Local execution already runs within the current allocation. [Snakemake job grouping](https://snakemake.readthedocs.io/en/v7.32.3/executing/grouping.html)

| Work | With `--group-jobs` |
| --- | --- |
| Per-sample QC and report | `seuratQC` → `seuratQCReport` → `copySeuratQCReport` share one CPU allocation per sample. When enabled, `soupx` or `cellbenderMatrix` starts that chain. |
| Per-sample count and GPU inference | `count` and optional `cellbender` each keep their own Slurm job. CellBender's GPU allocation ends before CPU matrix conversion. |
| Lightweight work | `summaryFiles`, `sampleCleanup`, `cellFilterSummary`, and `copySeuratIntegrateSummaryReport` run in the Snakemake controller as local rules. |
| Project-level reports and integration | `seuratQCSummaryReport`, `copySeuratQCSummaryReport`, and `seuratIntegrate` remain separate jobs. `seuratIntegrateSummaryReport` is a separate, single-rule group that reuses the `seuratQC` resource settings. |

The cluster config sets the CPU, memory, and walltime for each `seuratQC` group. For example, with two samples and ambient correction off, the three per-sample QC and report rules make **six Slurm submissions** by default and **two** with grouping. Counting and project-level jobs are outside that comparison. Grouping can reduce queue overhead while reserving the QC allocation for the full chain.

### Condensed GEX DAG with grouping

This example shows a fresh multi-sample run. The two sample paths stand in for all samples. The cross-sample summary and integration consume QC results from both, while Cell Ranger aggregation is an optional branch from the count outputs. See the [full GEX rule DAG](gex.md#workflow-dag) for individual rules and alternate inputs.

[![Grouped GEX scheduler DAG showing two sample paths and the project-level jobs](../assets/diagrams/gex-grouped-dag.svg)](../assets/diagrams/gex-grouped-dag.svg)

Each CPU group includes the sample QC report copy. The controller can run individual sample cleanups as each count finishes. The dashed aggregate path is available with `--aggregate` when ambient correction is off and two or more samples are present.
