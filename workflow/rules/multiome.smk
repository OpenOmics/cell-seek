# Pipeline output definition
import csv
from shlex import quote
from textwrap import dedent
from scripts.ambient import CELLBENDER_SETTINGS, MATRIX_FILES, arc_gex_clusters, soupx_inputs, cellbender_input

arc_outs = join(workpath, "{sample}", "outs")
imported_arc = all(os.path.isdir(path) for path in inputs)
arc_samples = samples if imported_arc else lib_samples
aggregate_arc = bool(aggr) and len(arc_samples) > 1


# CellRanger counts, summary report
pipeline_output += expand(
            join(workpath, "{sample}", "outs", "web_summary.html"),
            sample=arc_samples
        )

# Generate Summaries File, summary report
pipeline_output += expand(
            join(workpath, "finalreport", "summaries", "{sample}_web_summary.html"),
            sample=arc_samples
        )
pipeline_output += [join(workpath, "finalreport", "metric_summary.xlsx")]

# CellRanger counts intermediate cleanup
pipeline_output += expand(
    join(workpath, "cleanup", "{sample}.samplecleanup"),
    sample=arc_samples
)


# Get set of input paths
input_paths = [os.path.dirname(p) for p in inputs]
input_paths_set = []
for p in input_paths:
    if not p in input_paths_set:
        input_paths_set.append(p)

# Functions and rules for processing Multiome data

# Function definitions
def count_introns(wildcards):
    """
    Wrapper to decide whether to include introns for counting.
    See config['options']['exclude_introns'] for the encoded value.
    """
    if exclude_introns:
        return('--gex-exclude-introns')
    else:
        return('')


def count_bam(wildcards):
    """
    Wrapper to decide whether to create BAM files during Cell Ranger alignment
    Does not provide any flags prior to version 2.2.0, because 
    See config['options']['create_bam'] for the encoded value.
    """
    if create_bam:
        if CELLRANGER in ['2.0.1']:
            return('')
        else:
            return('--create-bam true')
    else:
        if CELLRANGER in ['2.0.1']:
            return('--no-bam')
        else:
            return('--create-bam false')

# Imported ARC outputs are external inputs. A missing file must never
# schedule count or remove intermediates through the sample symlink.
if not imported_arc:
    rule librariesCSV:
        input: libraries
        output:
            expand(join(workpath, "{sample}_libraries.csv"), sample=arc_samples)
        params:
            rname = "libcsv",
            fastq = ",".join(input_paths_set),
            create_libs = join("workflow", "scripts", "create_library_files.py"),
        container: config["images"]["cite_base"]
        shell:
            """
            python {params.create_libs} \\
                {input:q} \\
                {params.fastq:q}
            """


    rule count:
        input:
            lib = join(workpath, "{sample}_libraries.csv")
        output:
            html = join(arc_outs, "web_summary.html"),
            metrics = join(arc_outs, "summary.csv"),
            peaks = join(arc_outs, "filtered_feature_bc_matrix.h5"),
            fragments = join(arc_outs, "atac_fragments.tsv.gz"),
            fragment_index = join(arc_outs, "atac_fragments.tsv.gz.tbi"),
            barcodes = join(arc_outs, "per_barcode_metrics.csv"),
            raw = [cellbender_input(arc_outs)] if ambient_rna_method in ("soupx", "cellbender") else [],
            clusters = [arc_gex_clusters(arc_outs)] if ambient_rna_method == "soupx" else [],
            molecules = [join(arc_outs, "gex_molecule_info.h5")] if aggregate_arc else []
        log:
            err = "run_{sample}_10x_cellranger_count.err",
            log = "run_{sample}_10x_cellranger_count.log"
        params:
            rname = "count",
            prefix = "{sample}",
            reference = config["references"][genome]["arc_ref"],
            introns = count_introns,
            createbam = count_bam,
            sample_dir = join(workpath, "{sample}"),
            prepare_script = join("workflow", "scripts", "prepare_arc_count.py")
        container: config["cellranger-arc"][CELLRANGER]
        shell:
            """
            arc_python="$CELLRANGER_HOME/external/anaconda/bin/python3"
            "$arc_python" {params.prepare_script:q} {params.sample_dir:q} {output:q}
            arc_limits=()
            if [[ -n "${{SLURM_CPUS_PER_TASK:-}}" ]]; then
                arc_limits+=(--localcores "$SLURM_CPUS_PER_TASK")
            fi
            mem_mib=${{SLURM_MEM_PER_NODE:-0}}
            if (( mem_mib == 0 && ${{SLURM_MEM_PER_CPU:-0}} > 0 )); then
                mem_mib=$((SLURM_MEM_PER_CPU * ${{SLURM_CPUS_PER_TASK:-1}}))
            fi
            if (( mem_mib > 0 )); then
                # Reserve 10% for the container and other job processes.
                mem_gib=$((mem_mib * 9 / (10 * 1024)))
                if (( mem_gib < 1 )); then
                    echo "ARC requires at least 1 GiB after reserving memory headroom." >&2
                    exit 1
                fi
                arc_limits+=(--localmem "$mem_gib")
            fi
            cellranger-arc count "${{arc_limits[@]}}" \\
                --id={params.prefix} \\
                --reference={params.reference} \\
                --libraries={input.lib} {params.introns} {params.createbam} \\
            2>{log.err} 1>{log.log}
            if ! test -s {output.html:q}; then
                tail -n 20 {log.log:q} >&2
                echo "ARC count ended without its web summary. See {log.log} and {log.err}." >&2
                exit 1
            fi
            """

rule summaryFiles:
    input:
        html = expand(join(arc_outs, "web_summary.html"), sample=arc_samples),
        metrics = expand(join(arc_outs, "summary.csv"), sample=arc_samples)
    output:
        join(workpath, "finalreport", "metric_summary.xlsx"),
        expand(join(workpath, "finalreport", "summaries", "{sample}_web_summary.html"), sample=arc_samples)
    params:
        rname = "sumfile",
        samples = arc_samples,
        batch = "-l nodes=1:ppn=1",
        summarize = join("workflow", "scripts", "generateSummaryFiles_MULTIOME.py"),
    container: config["images"]["cite_base"]
    shell:
        """
        python {params.summarize} --samples {params.samples:q}
        """

rule sampleCleanup:
    input:
        join(arc_outs, "web_summary.html")
    output:
        cleanup = touch(join(workpath, "cleanup", "{sample}.samplecleanup"))
    params:
        rname = "sampleCleanup",
        imported = imported_arc,
        cr_temp = join(workpath, "{sample}", "SC_ATAC_GEX_COUNTER_CS")
    shell:
        """
        if [ "{params.imported}" = False ] && [ ! -L {wildcards.sample:q} ] && [ -d {params.cr_temp:q} ]; then
            rm -r {params.cr_temp:q}
        fi
        """

if aggregate_arc:
    pipeline_output += [join(workpath, "cleanup", "aggregate.aggregatecleanup")]

    rule aggregateCSV:
        input:
            fragments = expand(join(arc_outs, "atac_fragments.tsv.gz"), sample=arc_samples),
            metrics = expand(join(arc_outs, "per_barcode_metrics.csv"), sample=arc_samples),
            molecules = expand(join(arc_outs, "gex_molecule_info.h5"), sample=arc_samples)
        output:
            join(workpath, "AggregatedDatasets.csv")
        params: rname = "aggregateCSV"
        run:
            with open(output[0], "w", newline="") as handle:
                writer = csv.writer(handle)
                writer.writerow(["library_id", "atac_fragments", "per_barcode_metrics", "gex_molecule_info"])
                writer.writerows(zip(arc_samples, input.fragments, input.metrics, input.molecules))

    rule aggregate:
        input:
            csv = rules.aggregateCSV.output,
            fragment_index = expand(join(arc_outs, "atac_fragments.tsv.gz.tbi"), sample=arc_samples)
        output:
            html = join(workpath, "AggregateDatasets", "outs", "web_summary.html"),
            complete = touch(join(workpath, "aggregate.complete"))
        params:
            rname = "aggregate",
            norm = {"mapped": "depth", "none": "none"}[aggr],
            reference = config["references"][genome]["arc_ref"]
        log: "run_10x_aggregate.log"
        threads: 16
        container: config["cellranger-arc"][CELLRANGER]
        shell:
            """
            cores={threads}
            if [ "${{SLURM_CPUS_PER_TASK:-{threads}}}" -lt "$cores" ]; then
                cores=$SLURM_CPUS_PER_TASK
            fi
            cellranger-arc aggr --id=AggregateDatasets --csv={input.csv:q} \
                --reference={params.reference:q} --normalize={params.norm} --localcores="$cores" > {log:q} 2>&1
            """

    rule aggregateCleanup:
        input: rules.aggregate.output
        output: touch(join(workpath, "cleanup", "aggregate.aggregatecleanup"))
        params:
            rname = "aggregateCleanup",
            cr_temp = join(workpath, "AggregateDatasets", "SC_ATAC_GEX_AGGREGATOR_CS")
        shell:
            "if [ -d {params.cr_temp:q} ]; then rm -r {params.cr_temp:q}; fi"


# Gene expression QC and integration
if ambient_rna_method == "soupx":
    pipeline_output += expand(
        join(workpath, "soupx", "{sample}", "{provenance}"),
        sample=arc_samples, provenance=["soupx_summary.tsv", "sessionInfo.txt", "soupx_estimation.pdf"]
    )

if ambient_rna_method == "cellbender":
    pipeline_output += expand(
        join(workpath, "cellbender", "{sample}", "{record}"),
        sample=arc_samples, record=["conversion.json"]
    )

pipeline_output += expand(join(workpath, "seurat", "{sample}", "seur_cluster.rds"), sample=arc_samples)
pipeline_output += expand(join(workpath, "finalreport", "seurat", "{sample}_QC_Report.html"), sample=arc_samples)
pipeline_output += [join(workpath, "Project_Cell_Filters.csv")]
if len(arc_samples) > 1:
    pipeline_output += [
        join(workpath, "seurat", "integrate", "integrated_sct.rds"),
        join(workpath, "finalreport", "seurat", "Summary_QC_Report.html"),
        join(workpath, "finalreport", "seurat", "Integrate_Overview_Report.html"),
    ]

def seurat_qc_matrix_path(wildcards):
    if ambient_rna_method in ("soupx", "cellbender"):
        return join(workpath, ambient_rna_method, wildcards.sample, "filtered_feature_bc_matrix")
    return join(workpath, wildcards.sample, "outs", "filtered_feature_bc_matrix.h5")


def seurat_qc_matrix_inputs(wildcards):
    path = seurat_qc_matrix_path(wildcards)
    return [path] if path.endswith(".h5") else [join(path, name) for name in MATRIX_FILES]


def soupx_rule_inputs(wildcards):
    *matrices, clusters = soupx_inputs(join(workpath, wildcards.sample, "outs"), pipeline, imported=imported_arc)
    return {"matrices": matrices, "clusters": clusters}


def seuratQCSummarySamples(wildcards):
    """
    Wrapper to return the sample list into an R friendly input format
    """
    return("c('{}')".format("','".join(arc_samples)))


rule soupx:
    input:
        unpack(soupx_rule_inputs)
    output:
        matrix = join(workpath, "soupx", "{sample}", "filtered_feature_bc_matrix", "matrix.mtx.gz"),
        barcodes = join(workpath, "soupx", "{sample}", "filtered_feature_bc_matrix", "barcodes.tsv.gz"),
        features = join(workpath, "soupx", "{sample}", "filtered_feature_bc_matrix", "features.tsv.gz"),
        summary = join(workpath, "soupx", "{sample}", "soupx_summary.tsv"),
        session = join(workpath, "soupx", "{sample}", "sessionInfo.txt"),
        plot = join(workpath, "soupx", "{sample}", "soupx_estimation.pdf")
    log:
        join(workpath, "soupx", "{sample}.log")
    # Chained into the "seuratQC" group (see rule seuratQC) so the whole
    # per-sample post-count chain submits as a single sbatch job.
    group: "seuratQC" if group_jobs else None
    params:
        rname = "soupx",
        h5_flag = lambda wildcards, input: "--arc-h5" if input.matrices[0].endswith(".h5") else "",
        script = join("workflow", "scripts", "soupx.R"),
        outs = join(workpath, "{sample}", "outs"),
        outdir = join(workpath, "soupx", "{sample}"),
        commit = config["project"].get("git_commit_hash", "unknown")
    container: config["images"]["r_base"]
    shell:
        """
        Rscript {params.script:q} --outs {params.outs:q} --output {params.outdir:q} \\
            --sample {wildcards.sample:q} --commit {params.commit:q} --multiome {params.h5_flag} --clusters {input.clusters:q} \\
            > {log:q} 2>&1
        """

# The CellBender image is required only when correction is enabled.
if ambient_rna_method == "cellbender":
    cellbender_settings = config["options"].get("cellbender_settings", "default")
    cellbender_training = CELLBENDER_SETTINGS[cellbender_settings]

    raw_h5 = cellbender_input(join(workpath, "{sample}", "outs"))
    inference_h5 = join(workpath, "cellbender", "{sample}", "raw_gene_expression.h5")

    rule cellbenderRNA:
        input: raw_h5
        output: temp(inference_h5)
        params: rname = "cellbenderRNA"
        container: config["images"]["r_base"]
        shell: "Rscript workflow/scripts/arcRawRNA.R {input:q} {output:q}"

    rule cellbender:
        input:
            raw = inference_h5
        output:
            filtered = temp(join(workpath, "cellbender", "{sample}", "corrected_filtered.h5")),
            artifacts = temp(directory(join(workpath, "cellbender", "{sample}", "inference")))
        log:
            join(workpath, "cellbender", "{sample}", "inference.log")
        params:
            rname = "cellbender",
            epochs = cellbender_training["epochs"],
            learning_rate = cellbender_training["learning_rate"]
        container: config["images"]["ambient_rna"]
        shell:
            r"""
            mkdir -p {output.artifacts:q}
            cd {output.artifacts:q}
            cellbender remove-background --input {input.raw:q} --output corrected.h5 \
                --cuda --fpr 0.01 --epochs {params.epochs} --learning-rate {params.learning_rate} > {log:q} 2>&1
            mv corrected_filtered.h5 {output.filtered:q}
            """

    rule cellbenderMatrix:
        input:
            filtered = rules.cellbender.output.filtered,
            artifacts = rules.cellbender.output.artifacts
        output:
            matrix = join(workpath, "cellbender", "{sample}", "filtered_feature_bc_matrix", "matrix.mtx.gz"),
            barcodes = join(workpath, "cellbender", "{sample}", "filtered_feature_bc_matrix", "barcodes.tsv.gz"),
            features = join(workpath, "cellbender", "{sample}", "filtered_feature_bc_matrix", "features.tsv.gz"),
            summary = join(workpath, "cellbender", "{sample}", "conversion.json"),
            diagnostics = directory(join(workpath, "cellbender", "{sample}", "diagnostics"))
        # Deliberately not grouped with "cellbender" above: that rule needs
        # a GPU allocation, while this one and everything downstream of it
        # are CPU-only. Chained into the "seuratQC" group instead so the
        # rest of the per-sample post-count chain submits as a single job.
        group: "seuratQC" if group_jobs else None
        params:
            rname = "cellbenderMatrix",
            script = join("workflow", "scripts", "cellbender_to_matrix.R"),
            outdir = join(workpath, "cellbender", "{sample}", "filtered_feature_bc_matrix"),
            raw = cellbender_input(join(workpath, "{sample}", "outs")),
            settings = cellbender_settings,
            epochs = cellbender_training["epochs"],
            learning_rate = cellbender_training["learning_rate"]
        container: config["images"]["r_base"]
        shell:
            """
            Rscript {params.script:q} --input {input.filtered:q} --output {params.outdir:q} \\
                --summary_path {output.summary:q} --sample {wildcards.sample:q} \\
                --raw-input {params.raw:q} --artifacts {input.artifacts:q} \\
                --settings {params.settings:q} --epochs {params.epochs} --learning-rate {params.learning_rate}
            """

rule seuratQC:
    input:
        html = join(workpath, "{sample}", "outs", "web_summary.html"),
        matrix = seurat_qc_matrix_inputs,
        thresholds = [] if filter_file == "None" else [filter_file],
        metadata = [] if METADATA_FILE == "None" else [METADATA_FILE]
    output:
        rds = join(workpath, "seurat", "{sample}", "seur_cluster.rds"),
        cell_filter = join(workpath, "seurat", "{sample}", "cell_filter_info.csv")
    log:
        join("seurat", "{sample}", "seurat.log")
    # Groups this rule together with its per-sample upstream (soupx or
    # cellbenderMatrix, when enabled) and downstream (seuratQCReport,
    # copySeuratQCReport) rules into one sbatch submission per sample,
    # sized using this rule's cluster-config entry (the heaviest in the
    # chain). This is the main lever for cutting down the number of
    # concurrently-queued jobs on smaller clusters (e.g. Skyline), where a
    # large per-sample job count can dominate the queue. See
    # https://snakemake.readthedocs.io/en/v7.32.3/executing/grouping.html
    group: "seuratQC" if group_jobs else None
    params:
        rname = "seuratQC",
        sample = "{sample}",
        outdir = join(workpath, "seurat", "{sample}"),
        data = seurat_qc_matrix_path,
        matrix_source = ambient_rna_method if ambient_rna_method != "none" else "cellranger",
        seurat = join("workflow", "scripts", "seuratSampleQC.R"),
        filter = "" if filter_file == "None" else "--filterfile " + quote(filter_file),
        metadata = "" if METADATA_FILE == "None" else "--metadata " + quote(METADATA_FILE)
    container: config["images"]["r_base"]
    shell:
        """
        Rscript {params.seurat} \\
            --workdir {params.outdir} \\
            --datapath {params.data:q} --multiome \\
            --matrix-source {params.matrix_source} \\
            --sample {params.sample} \\
            {params.filter} \\
            {params.metadata} \\
            > {log}
        """

rule seuratQCReport:
    input:
        rds = rules.seuratQC.output.rds,
        cell_filter = rules.seuratQC.output.cell_filter
    output:
        report = join(workpath, "seurat", "{sample}", "{sample}_QC_Report.html")
    group: "seuratQC" if group_jobs else None
    params:
        rname = "seuratQCReport",
        sample = "{sample}",
        seuratdir = join(workpath, "seurat", "{sample}"),
        filter = "TRUE" if filter_file == "None" else "FALSE",
        matrix_source = ambient_rna_method if ambient_rna_method != "none" else "cellranger",
        tmpdir = tmpdir,
        script = join(workpath, "workflow", "scripts", "seuratSampleQCReport.Rmd")
    container: config["images"]["r_base"]
    shell:
        """
        mkdir -p {params.tmpdir}
        workdir=$(mktemp -d "{params.tmpdir}/seuratQCReport.{params.sample}.XXXXXX")
        cd "$workdir"
        cp {params.script} ./{params.sample}.Rmd
        R -e "rmarkdown::render('{params.sample}.Rmd', params=list(seuratdir='{params.seuratdir}', sample='{params.sample}', defaultfilter={params.filter}, matrix_source='{params.matrix_source}'), output_file='{output.report}')"
        rm -rf "$workdir"
        """

rule copySeuratQCReport:
  input:
    report = rules.seuratQCReport.output.report
  output:
    report = join(workpath, "finalreport", "seurat", "{sample}_QC_Report.html")
  group: "seuratQC" if group_jobs else None
  params:
    rname = "copySeuratQCReport"
  shell:
    """
    cp {input.report} {output.report}
    """

rule cellFilterSummary:
    input:
        cell_filters = expand(rules.seuratQC.output.cell_filter, sample=arc_samples)
    output:
        cell_filter_summary = join(workpath, "Project_Cell_Filters.csv")
    params:
        rname = "cellFilterSummary",
        seuratdir = join(workpath, "seurat"),
        filename = "cell_filter_info.csv",
        script = join("workflow", "scripts", "cellFilterSummary.R")
    container: config["images"]["r_base"]
    shell:
        """
        Rscript {params.script} --datapath {params.seuratdir} --filename {params.filename} --output {output.cell_filter_summary}
        """

rule seuratQCSummaryReport:
    input:
        rds = expand(rules.seuratQC.output.rds, sample=arc_samples),
        cell_filter = rules.cellFilterSummary.output.cell_filter_summary
    output:
        report = join(workpath, "seurat", "Summary_QC_Report.html")
    params:
        rname = "seuratQCSummaryReport",
        samples = seuratQCSummarySamples,
        seuratdir = join(workpath, "seurat"),
        script = join(workpath, "workflow", "scripts", "seuratSampleQCSummaryReport.Rmd")
    container: config["images"]["r_base"]
    shell:
        """
        R -e "rmarkdown::render('{params.script}', params=list(seuratdir='{params.seuratdir}', samples={params.samples}, cellfilter='{input.cell_filter}'), output_file='{output.report}')"
        """

rule copySeuratQCSummaryReport:
  input:
    report = rules.seuratQCSummaryReport.output.report
  output:
    report = join(workpath, "finalreport", "seurat", "Summary_QC_Report.html")
  params:
    rname = "copySeuratQCSummaryReport"
  shell:
    """
    cp {input.report} {output.report}
    """

rule seuratIntegrate:
    input:
        rds = expand(rules.seuratQC.output.rds, sample=arc_samples)
    output:
        rds = join(workpath, "seurat", "integrate", "integrated_sct.rds")
    params:
        rname = "seurateIntegrate",
        script = join(workpath, "workflow", "scripts", "seuratIntegrate.R"),
        workdir = join(workpath, "seurat", "integrate"),
        rds = ','.join(expand(rules.seuratQC.output.rds, sample=arc_samples)),
        rversion = config["tools"]["rversion"].split('/')[1]
    container: config["images"]["r_base"]
    shell:
        """
        Rscript {params.script} --workdir {params.workdir} --rdsfiles {params.rds}
        """

rule seuratIntegrateSummaryReport:
    input:
        rds = join(workpath, "seurat", "integrate", "integrated_sct.rds")
    output:
        report = join(workpath, "seurat", "integrate", "IntegrateOverviewReport.html")
    # Only connected to the per-sample "seuratQC" groups through the
    # ungrouped seuratIntegrate rule (which depends on every sample's
    # seuratQC output), so this safely forms its own single-rule "seuratQC"
    # group job rather than merging with them -- it only runs once per
    # project (multi-sample runs), reusing the group's resource profile.
    group: "seuratQC" if group_jobs else None
    params:
        rname = "seurateIntegrateReport",
        script = join(workpath, "workflow", "scripts", "seuratIntegrateSummaryReport.Rmd"),
        workdir = join(workpath, "seurat", "integrate")
    container: config["images"]["r_base"]
    shell:
        """
        R -e "rmarkdown::render('{params.script}', params=list(seuratdir='{params.workdir}'), output_file='{output.report}')"
        """

rule copySeuratIntegrateSummaryReport:
  input:
    report = join(workpath, "seurat", "integrate", "IntegrateOverviewReport.html")
  output:
    report = join(workpath, "finalreport", "seurat", "Integrate_Overview_Report.html")
  params:
    rname = "copySeuratIntegrateSummaryReport"
  shell:
    """
    cp {input.report} {output.report}
    """


# Chromatin accessibility QC
peak_matrix = join(arc_outs, "filtered_feature_bc_matrix.h5")
fragment_file = join(arc_outs, "atac_fragments.tsv.gz")
barcode_metrics = join(arc_outs, "per_barcode_metrics.csv")
gene_annotation = join(config["references"][genome]["arc_ref"], "genes", "genes.gtf.gz")
qc_thresholds = [] if filter_file == "None" else [filter_file]
atac_metadata = [METADATA_FILE] if METADATA_FILE != "None" else []
filter_argument = "--filterfile " + quote(filter_file) if qc_thresholds else ""
metadata_argument = "--metadata " + quote(METADATA_FILE) if atac_metadata else ""

# scATAC preliminary analysis outputs
## sample specific QC reports
pipeline_output += expand(
    join(workpath, "scATAC_analysis", "{sample}", "{sample}.QC_Report.html"),
    sample=arc_samples
)
## cohort level QC report
pipeline_output += [join(workpath, "scATAC_analysis", "cohort", "Cohort_QC_Report.html"),
                    join(workpath, "scATAC_analysis", "cohort", "cell_filter_info.csv")]

rule prelim_analysis_one:
    input:
        matrix                  = peak_matrix,
        fragments               = fragment_file,
        barcodes                = barcode_metrics,
        fragment_index          = [fragment_file + ".tbi"],
        metadata                = atac_metadata,
        qc_thresholds           = qc_thresholds
    output:
        filter_info             = join(workpath, "scATAC_analysis", "{sample}", "cell_filter_info.csv"),
        report                  = join(workpath, "scATAC_analysis", "{sample}", "{sample}.QC_Report.html")
    params:
        rname                   = "prelim_analysis_one",
        filter                  = filter_argument,
        defaultfilter           = "TRUE" if filter_file == "None" else "FALSE",
        metadata                = metadata_argument,
        script                  = join("workflow", "scripts", "signacSampleQC.R"),
        scriptrmd               = join("workflow", "scripts", "signacSampleQCReport.Rmd"),
        genes                   = gene_annotation,
        genome                  = genome,
        outdir                  = lambda wc: join(workpath, "scATAC_analysis", wc.sample),
        project                 = lambda wc: f"Preliminary QC Report for Cell-seek Sample {wc.sample} Analysis"
    container: config["images"]["signac_base"]
    shell:
        dedent("""
        Rscript {params.script:q} \\
            --sample {wildcards.sample:q} \\
            --featurematrix {input.matrix:q} \\
            --fragments {input.fragments:q} \\
            --barcodes {input.barcodes:q} \\
            --genes {params.genes:q} \\
            --genome {params.genome:q} \\
            --project "{params.project}" \\
            {params.filter} --multiome {params.metadata} \\
            --output {params.outdir:q} &&
        R -e "rmarkdown::render('{params.scriptrmd}',
                params=list(signacdir='{params.outdir}',
                            thresholds='{output.filter_info}',
                            sample='{wildcards.sample}',
                            defaultfilter={params.defaultfilter}),
                output_file='{params.outdir}/{wildcards.sample}.QC_Report.html',
                intermediates_dir='{params.outdir}')"
        """)



rule prelim_analysis_all:
    input:
        matrix                  = expand(peak_matrix, sample=arc_samples),
        fragments               = expand(fragment_file, sample=arc_samples),
        barcodes                = expand(barcode_metrics, sample=arc_samples),
        fragment_index          = expand(fragment_file + ".tbi", sample=arc_samples),
        metadata                = atac_metadata,
        qc_thresholds           = qc_thresholds
    output:
        filter_info             = join(workpath, "scATAC_analysis", "cohort", "cell_filter_info.csv"),
        report                  = join(workpath, "scATAC_analysis", "cohort", "Cohort_QC_Report.html")
    params:
        rname                   = "prelim_analysis_all",
        filter                  = filter_argument,
        defaultfilter           = "TRUE" if filter_file == "None" else "FALSE",
        metadata                = metadata_argument,
        script                  = join("workflow", "scripts", "signacMultiSampleQC.R"),
        scriptrmd               = join("workflow", "scripts", "signacMultiSampleQCreport.Rmd"),
        genes                   = gene_annotation,
        genome                  = genome,
        sids                    = ','.join(arc_samples),
        matrices               = lambda wc, input: ','.join(input.matrix),
        fragments               = lambda wc, input: ','.join(input.fragments),
        barcodes                = lambda wc, input: ','.join(input.barcodes),
        outdir                  = join(workpath, "scATAC_analysis", "cohort"),
        project                 = "Preliminary QC Report for Cell-seek Multi-Sample Analysis"
    container: config["images"]["signac_base"]
    shell:
        dedent("""
        Rscript {params.script:q} \\
            --samples {params.sids:q} \\
            --matrix {params.matrices:q} \\
            --fragments {params.fragments:q} \\
            --barcodes {params.barcodes:q} \\
            --genes {params.genes:q} \\
            --genome {params.genome:q} \\
            --project "{params.project}" \\
            {params.filter} --multiome {params.metadata} \\
            --output {params.outdir:q} &&
        R -e "rmarkdown::render('{params.scriptrmd}',
                params=list(signacdir='{params.outdir}',
                            samples='{params.sids}',
                            defaultfilter={params.defaultfilter}),
                output_file='{params.outdir}/Cohort_QC_Report.html',
                intermediates_dir='{params.outdir}')"
        """)
