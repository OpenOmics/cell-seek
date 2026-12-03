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

Add `--group-jobs` to a GEX Slurm run to reduce the number of short jobs in the queue. It is opt-in on every cluster, including Skyline. A Snakemake group job runs its connected rules in one Slurm allocation on the same node. Sample groups can run independently as their inputs become available. The `localrules` directive runs selected rules on the controller node within the controller's allocation. For `--mode local`, omit the flag. Local execution already runs within the current allocation. [Snakemake job grouping](https://snakemake.readthedocs.io/en/v7.32.3/executing/grouping.html)

The table and DAGs describe the work as `seuratQC`, counts, integration, `localrules`, and other jobs. The group name in Snakemake's dry-run output is `seuratQC`. Counts and integration describe parts of the workflow.

| Work | With `--group-jobs` |
| --- | --- |
| `seuratQC` | `seuratQC` → `seuratQCReport` → `copySeuratQCReport` share one CPU allocation per sample. When enabled, `soupx` or `cellbenderMatrix` starts that chain. |
| Counts | Each sample that needs Cell Ranger `count` gets its own Slurm job. |
| Integration | `seuratIntegrate` gets its own Slurm job. `seuratIntegrateSummaryReport` runs in a separate, single-rule group with the `seuratQC` name and resource settings. |
| `localrules` | `summaryFiles`, `sampleCleanup`, `cellFilterSummary`, and `copySeuratIntegrateSummaryReport` run in the Snakemake controller. |
| Other jobs | `seuratQCSummaryReport` and `copySeuratQCSummaryReport` remain separate Slurm jobs. Optional CellBender GPU inference and the optional Cell Ranger aggregation rules also have their own jobs. |

The cluster config sets the CPU, memory, and walltime for each `seuratQC` group. For example, with two samples and ambient correction off, the three per-sample QC and report rules make **six Slurm submissions** by default and **two** with grouping. Counting and project-level jobs are outside that comparison. Grouping can reduce queue overhead while reserving the QC allocation for the full chain.

### Compare the GEX DAGs

| View | What a box represents | What to look for |
| --- | --- | --- |
| Condensed scheduler DAG | One Snakemake group job, a separate Slurm job, a controller-local rule, or the FASTQ input. | The legend highlights counts, `localrules`, and the integration report. The labeled `seuratQC` boxes show which rules share a sample allocation. |
| Full rule DAG | An individual Snakemake rule or an input. Per-sample rules repeat for each sample. | Trace file dependencies and see where optional branches enter the pipeline. |

#### Condensed GEX DAG with grouping

This example follows a two-sample Snakemake dry run with `--group-jobs`, ambient correction off, and the aggregation option omitted. The dry run printed three separate `group job seuratQC` blocks. Each group box lists the rules Snakemake placed in that job. The colors distinguish selected Slurm submissions, including the integration report group, from rules that `--group-jobs` moves into the Snakemake controller.

| Color | Snakemake job or work |
| --- | --- |
| Amber | Counts. Cell Ranger `count` runs as a separate job for each sample that needs it. |
| Teal | `localrules`. The Snakemake controller runs `sampleCleanup` for each sample, plus `summaryFiles`, `cellFilterSummary`, and `copySeuratIntegrateSummaryReport`. |
| Purple | Integration report. The project submits `seuratIntegrateSummaryReport` in a separate, single-rule group. |
| Gray | The per-sample `seuratQC` groups, the `seuratIntegrate` job, other work, and the FASTQ input. |

[![Condensed GEX DAG highlighting Cell Ranger count jobs, controller-local rules, and the integration report group](../assets/diagrams/gex-grouped-dag.svg)](../assets/diagrams/gex-grouped-dag.svg)

With SoupX enabled, `soupx` joins each sample's group. With CellBender enabled, `cellbenderMatrix` joins each sample's group and GPU inference runs as a separate Slurm job. The full DAG below shows those optional paths and Cell Ranger aggregation.

#### Full GEX rule DAG

This view includes the FASTQ and existing Cell Ranger input paths, the optional SoupX and CellBender branches, and the rules that produce the final reports and integrated Seurat object. See the [GEX workflow guide](gex.md#workflow-dag) for branch requirements and the command to render a DAG for your own run.

[![Full GEX rule DAG from FASTQs or Cell Ranger outputs through sample QC, aggregation, reports, and integration](../assets/diagrams/gex-full-dag.svg)](../assets/diagrams/gex-full-dag.svg)
