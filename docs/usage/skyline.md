# Run cell-seek on Skyline

Launch `cell-seek` from a Skyline interactive compute node and use `--mode slurm` for a distributed run. The launcher submits a controller job, which in turn submits the workflow jobs. For GEX, `--group-jobs` lowers the number of per-sample submissions. [Skyline HPC](https://skyline.niaid.nih.gov/) · [How GEX grouping works](run.md#group-jobs-in-gex)

## Prepare an interactive session

After connecting to Skyline, request an interactive compute shell from the submit node. Adjust the resources to fit the time you need for setup and preview.

```bash
srun --partition=all --cpus-per-task=2 --mem=8G --time=01:00:00 --pty bash -l
```

On the compute node, confirm the hostname, cluster, and scratch location, then load the workflow dependencies:

```bash
hostname -s
scontrol show config | awk '/^ClusterName[[:space:]]*=/ { print $3 }'
printf 'TMPDIR=%s\n' "$TMPDIR"

module load snakemake/7.22.0
command -v singularity >/dev/null || module load singularity
snakemake --version
singularity --version
```

cell-seek selects the Skyline settings when the short hostname matches `ai-hpcn` followed by digits and Slurm reports `skyline-prod`. Start the launcher on that compute node. The submit host `ai-hpcsubmit1` does not activate the Skyline settings.

The Slurm launcher loads Snakemake `7.22.0` because it uses the legacy `--cluster` and `--cluster-config` options. Load the same module before running cell-seek. Dry runs, including the preflight used before some container pulls, use the `snakemake` already on your PATH.

Use shared storage visible to the controller and all worker nodes for the checkout, input FASTQs, output directory, references, and any reusable container cache. The Skyline defaults use the reference paths in `config/genome.skyline.json` under `/data/openomics`. You can also provide a [custom genome JSON](genome.md) with Skyline-visible paths. Temporary work defaults to the job's own `$TMPDIR`, which typically resolves under `/data/scratch`. Omit `--tmp-dir` to keep that behavior. Slurm-based CellBender runs require the default scratch setting.

## Preview and submit a GEX run

From the cell-seek checkout, replace the example directories with paths on your shared project storage. The fully qualified FASTQ glob supplies all paired files in the input directory.

```bash
fastq_dir=/data/your-project/fastqs
run_dir=/data/your-project/cell-seek/gex-example

run_args=(
  --input "$fastq_dir"/*.fastq.gz
  --output "$run_dir"
  --pipeline gex
  --genome hg38
  --cellranger 8.0.1
  --mode slurm
  --group-jobs
)

./cell-seek run "${run_args[@]}" --dry-run
```

The dry run writes the run configuration and copies the workflow to the output directory. It previews pending jobs without submitting to Slurm. With grouping enabled, look for `group job seuratQC` above each sample's QC and report rules. A pending integration report appears as its own `group job seuratQC` block. Counts appear as individual `rule count` entries, and the main integration job appears as `rule seuratIntegrate`. The `localrules` directive produces entries such as `localrule sampleCleanup` for work that runs on the controller node. [GEX job grouping and DAGs](run.md#group-jobs-in-gex)

For the actual run, a matching image in `--sif-cache` avoids pulling that Cell Ranger image from the private GitHub Container Registry. If the image must be pulled, set `GITHUB_ACTOR` (or `GITHUB_USER`) and `GITHUB_TOKEN` with package-read access in your shell environment. `--singularity-cache` instead sets the user-owned runtime cache for registry layers. [cell-seek cache](cache.md)

Submit from the same interactive shell:

```bash
./cell-seek run "${run_args[@]}"
```

## Scheduler settings

The launcher uses the run's copy of `config/cluster.skyline.json` for child-job submissions. CPU jobs use the `all` partition by default. The CellBender inference job uses the `gpu` partition and requests `--gres=gpu:1`. Skyline uses node-local scratch through `$TMPDIR`. Its child-job commands omit Biowulf's `lscratch` GRES.

| Child job | CPUs | Memory | Walltime | Partition |
| --- | ---: | ---: | ---: | --- |
| Default | 2 | `16g` | 4 hours | `all` |
| Cell Ranger count | 16 | `200g` | 1 day | `all` |
| Cell Ranger multi | 8 | `150g` | 2 days | `all` |
| `seuratQC` groups (sample QC and integration report) | 4 | `250g` | 1 day | `all` |
| Seurat integration (`seuratIntegrate`) | 4 | `1000g` | 3 days | `all` |
| CellBender inference | 4 | `64g` | 8 hours | `gpu` |

These values are the repository defaults for the job types shown. Child-job CPU requests come from the cluster configuration. `--threads` controls the available cores for `--mode local`. Run GEX CellBender with `--mode slurm`, leave `--tmp-dir` and `--aggregate` unset, and check that your account can submit to `gpu`. Its CPU conversion stays with sample QC when grouping is enabled. [GEX options](gex.md#22-analysis-options)

## Monitor and troubleshoot

```bash
controller_id=$(cat "$run_dir/logfiles/mjobid.log")
squeue -u "$USER"
sacct -j "$controller_id" --format=JobID,JobName,State,Elapsed,ExitCode
tail -n 50 "$run_dir/logfiles/snakemake.log"
```

| If you see | Check |
| --- | --- |
| The controller has not started | Use the job ID in `logfiles/mjobid.log` to look up the controller's Slurm state. `logfiles/master.log` records the submission. |
| A child job fails or stays pending | Find its external job ID in `logfiles/snakemake.log`. Check that ID in Slurm and inspect `logfiles/slurmfiles/slurm-<jobid>_<name>.out`. A grouped failure may list several rules in one job log. |
| Snakemake rejects `--cluster` or `--cluster-config` | Confirm `snakemake --version` reports `7.22.0` in the launch shell. |
| A job requests `lscratch`, uses `norm`, or resolves bundled references under `/data/OpenOmics` | Recheck the hostname and Slurm cluster name. Launch from a Skyline interactive compute node and use a Skyline run directory. |
| A job cannot find its references or temporary files | Confirm the input and reference paths are visible to worker nodes. For temporary files, check `$TMPDIR` within the job's node and the container bind configuration in `kickoff.sh`. |
| A new run fails to pull an image | Check access to the selected image in GHCR, or supply its matching pre-pulled SIF. |

After correcting a failure, rerun with the same options and output directory to reuse completed work. To change the ambient correction method, use a fresh output directory. If Snakemake reports a lock, confirm the original controller is finished before using [`cell-seek unlock`](unlock.md).
