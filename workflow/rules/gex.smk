# Pipeline output definition
from scripts.ambient import MATRIX_FILES, CELLBENDER_SETTINGS, soupx_inputs, cellbender_input

if ambient_rna_method == "soupx":
    pipeline_output += expand(
        join(workpath, "soupx", "{sample}", "{provenance}"),
        sample=samples, provenance=["soupx_summary.tsv", "sessionInfo.txt", "soupx_estimation.pdf"]
    )

if ambient_rna_method == "cellbender":
    pipeline_output += expand(
        join(workpath, "cellbender", "{sample}", "{record}"),
        sample=samples, record=["conversion.json"]
    )

# CellRanger counts, summary report
pipeline_output += expand(
    join(workpath, "{sample}", "outs", "web_summary.html"),
    sample=samples
)

# Generate Summaries File, summary report
pipeline_output += expand(
    join(workpath, "finalreport", "summaries", "{sample}_web_summary.html"),
    sample=samples
)

# CellRanger counts intermediate cleanup
pipeline_output += expand(
    join(workpath, "cleanup", "{sample}.samplecleanup"),
    sample=samples
)

#CellRanger aggregate
if aggr != "" and len(samples) > 1:
    # CellRanger aggregate analysis
    pipeline_output += [join(workpath, 'aggregate.complete')]

    # CellRanger aggregate intermediate cleanup
    pipeline_output += [join(workpath, "cleanup", "aggregate.aggregatecleanup")]

if len(samples) > 1:
    pipeline_output += [join(workpath, "seurat", "integrate", "integrated_sct.rds")]

# Seurat inital sample QC
pipeline_output += expand(
    join(workpath, "seurat", "{sample}", "seur_cluster.rds"),
    sample=samples
)

# Seurat sample QC reports
pipeline_output += expand(
    join(workpath, "finalreport", "seurat", "{sample}_QC_Report.html"),
    sample=samples
)


AZIMUTH_SPECIES = ""
if genome in ['hg38', 'hg2024', 'mm10', 'mm2024']:
    AZIMUTH_SPECIES = "Human" if genome in ['hg38', 'hg2024'] else  "Mouse"
    pipeline_output += expand(
        join(workpath, "finalreport", "azimuth", "{sample}_Azimuth_" + AZIMUTH_SPECIES + "_Report.html"),
        sample=samples
    )
    if len(samples) > 1:
        pipeline_output += [join(workpath, "finalreport", "azimuth", "Azimuth_Summary_Report.html")]
        pipeline_output += [join(workpath, "azimuth", "Combined_Metadata.csv")]


# Rules to run when more than one sample is present
# Seurat summary QC report
if len(samples) > 1:
  # Seurat summary QC report
  pipeline_output += [join(workpath, "finalreport", "seurat", "Summary_QC_Report.html")]
  # Seurat Integration
  pipeline_output += [join(workpath, "seurat", "integrate", "integrated_sct.rds")]
  # Seurat Integration Report
  pipeline_output += [join(workpath, "finalreport", "seurat", "Integrate_Overview_Report.html")]


# Cell Filter Summary File
pipeline_output += [join(workpath, "Project_Cell_Filters.csv")]

# Function definitions
def seurat_qc_matrix_dir(wildcards):
    if ambient_rna_method in ("soupx", "cellbender"):
        return join(workpath, ambient_rna_method, wildcards.sample, "filtered_feature_bc_matrix")
    return join(workpath, wildcards.sample, "outs", "filtered_feature_bc_matrix")


def seurat_qc_matrix_inputs(wildcards):
    if ambient_rna_method in ("soupx", "cellbender"):
        return [join(seurat_qc_matrix_dir(wildcards), name) for name in MATRIX_FILES]
    return []


def soupx_rule_inputs(wildcards):
    return soupx_inputs(join(workpath, wildcards.sample, "outs"))


def filterFastq(wildcards):
    """
    Wrapper to get a comma separated list of the directories where the FASTQ files associated with the sample are located
    """
    filter_paths = []
    for sample in sample_rename(wildcards).split(','):
        filter_paths += [os.path.dirname(i) for i in input_fastq if len(re.findall(f"{sample}_S[\d]+_[\w]*R2[\w]*.fastq.gz", i)) > 0]
    return(','.join(set(filter_paths)))
    #return(','.join(set([os.path.dirname(i) for i in input_fastq if len(re.findall(f"{wildcards.sample}_[\w]*R2[\w]*.fastq.gz", i)) > 0])))

def sample_rename(wildcards):
    """
    Wrapper to get the FASTQ file names to use for processing if the sample was requested to be renamed
    """
    if wildcards.sample in RENAME_DICT.values():
        names = [i[0] for i in RENAME_DICT.items() if wildcards.sample == i[1]]
        return(','.join(names))
    else:
        return(wildcards.sample)

def force_cells(wildcards):
    """
    Wrapper to get the number of forced cells to use for processing if force cells was requested for the sample
    """
    if wildcards.sample in CELLCOUNT_DICT.keys():
        return(f"--force-cells {CELLCOUNT_DICT[wildcards.sample]}")
    else:
        return('')

def count_intron(wildcards):
    """
    Wrapper to decide whether to include introns for counting.
    See config['options']['exclude_introns'] for the encoded value.
    """
    if exclude_introns:
        return('--include-introns false')
    else:
        return('')

def count_bam(wildcards):
    """
    Wrapper to decide whether to create BAM files during Cell Ranger alignment.
    See config['options']['create_bam'] for the encoded value.
    """
    if create_bam:
        if CELLRANGER in ['7.1.0', '7.2.0']:
            return('')
        else:
            return('--create-bam true')
    else:
        if CELLRANGER in ['7.1.0', '7.2.0']:
            return('--no-bam')
        else:
            return('--create-bam false')

def aggr_norm(wildcards):
    """
    Wrapper to decide which normalization method to use for Cell Ranger aggregate.
    If no option was provided while running then aggregate will not be run.
    See config['options']['aggregate'] for the encoded value.
    """
    supported = ['mapped', 'none']
    if aggr.lower() in supported:
        return(aggr.lower())
    else:
        raise Exception(f"\nAn unsupported input was provided for the aggregate flag. Please check the aggregate value under options in the config file to change it so that either the entry is left blank or is one of the following: {supported}\n\nThe currently provided value is: {aggr}\n")

def filterFile(wildcards):
    """
    Wrapper to decide whether to provide a filter file for Seurat
    QC analysis.
    See config['options']['filter'] for the encoded value.
    """
    if filter_file == "None":
        return("")
    else:
        return(f"--filterfile {filter_file}")

def filterFileBool(wildcards):
    """
    Wrapper to get if a filter file was provided
    See config['options']['filter'] for the encoded value.
    """
    if filter_file == "None":
        return("TRUE")
    else:
        return("FALSE")

def metadataFile(wildcards):
    """
    Wrapper to decide whether to provide a metadata file for Seurat
    QC analysis.
    See config['options']['metadata'] for the encoded value.
    """
    if METADATA_FILE == "None":
        return("")
    else:
        return(f"--metadata {METADATA_FILE}")

def seuratQCSummarySamples(wildcards):
    """
    Wrapper to return the sample list into an R friendly input format
    """
    return("c('{}')".format("','".join(samples)))
    #"','".join(samples)

def azimuthAllOutput(wildcards=""):
    """
    Wrapper to return the list of azimuth output files dependent upon reference genome
    """
    pipeline_output = []
    if genome in ['hg38', 'hg2024']:
        pipeline_output += expand(
            join(workpath, "azimuth", "{sample}", "azimuth_human_metadata.csv"),
            sample=samples
        )
    elif genome in ['mm10', 'mm2024']:
        pipeline_output += expand(
            join(workpath, "azimuth", "{sample}", "azimuth_mouse_metadata.csv"),
            sample=samples
        )
    return(pipeline_output)

def azimuthOutput(wildcards=""):
    """
    Wrapper to return the list of azimuth output files dependent upon reference genome
    """
    if genome in ['hg38', 'hg2024']:
        return(join(workpath, "azimuth", wildcards.sample, f"{wildcards.sample}_Azimuth_Human_Report.html"))
    elif genome in ['mm10', 'mm2024']:
        return(join(workpath, "azimuth", wildcards.sample, f"{wildcards.sample}_Azimuth_Mouse_Report.html"))


count_ambient_outputs = []

if ambient_rna_method == "soupx":
    count_ambient_outputs = soupx_inputs(
        join(workpath, "{sample}", "outs")
    )
elif ambient_rna_method == "cellbender":
    count_ambient_outputs = [
        cellbender_input(join(workpath, "{sample}", "outs"))
    ]

rule count:
    output:
        html = join(workpath, "{sample}", "outs", "web_summary.html"),
        ambient = count_ambient_outputs
    log:
        err = "run_{sample}_10x_cellranger_count.err",
        log ="run_{sample}_10x_cellranger_count.log"
    params:
        rname = "count",
        id = "{sample}",
        sample = sample_rename,
        transcriptome = config["references"][genome]["gex_transcriptome"],
        excludeintrons = count_intron,
        createbam = count_bam,
        fastqs = filterFastq,
        forcecells = force_cells
    container: config["cellranger"][CELLRANGER]
    shell:
        """
        # Remove output directory
        # prior to running cellranger
        # perform additional checks to prevent accidental clean-up of existing run
        if [ -d '{params.id}' ]; then
	    if ! [ -f '{output.html}' ]; then
                rm -rf '{params.id}/'
                cellranger count \\
                    --id {params.id} \\
                    --sample {params.sample} \\
                    --transcriptome {params.transcriptome} \\
                    --fastqs {params.fastqs} {params.excludeintrons} {params.createbam} {params.forcecells} \\
                2>{log.err} 1>{log.log}
	    fi
        else
            cellranger count \\
                --id {params.id} \\
                --sample {params.sample} \\
                --transcriptome {params.transcriptome} \\
                --fastqs {params.fastqs} {params.excludeintrons} {params.createbam} {params.forcecells} \\
            2>{log.err} 1>{log.log}
        fi
        """

rule summaryFiles:
    input:
        expand(join(workpath, "{sample}", "outs", "web_summary.html"), sample=samples)
    output:
        join(workpath, "finalreport", "metric_summary.xlsx"),
        expand(join(workpath, "finalreport", "summaries", "{sample}_web_summary.html"), sample=samples)
    params:
        rname = "sumfile",
        batch = "-l nodes=1:ppn=1",
        summarize = join("workflow", "scripts", "generateSummaryFiles.py"),
    container: config["images"]["cite_base"]
    shell:
        """
        python {params.summarize}
        """

rule aggregateCSV:
    input:
        expand(join(workpath, "{sample}", "outs", "web_summary.html"), sample=samples)
    output:
        join(workpath, "AggregatedDatasets.csv")
    params:
        rname = "aggregateCSV",
        script = join("workflow", "scripts", "generateAggregateCSV_GEX.py"),
        analysis = workpath
    shell:
       """
       python {params.script} {params.analysis}
       """

rule aggregate:
    input:
        csv=join(workpath, "AggregatedDatasets.csv")
    output:
        touch(join(workpath, "aggregate.complete"))
    log:
        err="run_10x_aggregate.err",
        log="run_10x_aggregate.log"
    params:
        rname = "aggregate",
        id = "AggregateDatasets",
        norm = aggr_norm
    container: config["cellranger"][CELLRANGER]
    shell:
        """
        cellranger aggr \\
            --id {params.id} \\
            --csv {input.csv} \\
            --normalize={params.norm} \\
        2>{log.err} 1>{log.log}
        """

rule soupx:
    input:
        soupx_rule_inputs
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
        script = join("workflow", "scripts", "soupx.R"),
        outs = join(workpath, "{sample}", "outs"),
        outdir = join(workpath, "soupx", "{sample}"),
        commit = config["project"].get("git_commit_hash", "unknown")
    container: config["images"]["r_base"]
    shell:
        """
        Rscript {params.script:q} --outs {params.outs:q} --output {params.outdir:q} \\
            --sample {wildcards.sample:q} --commit {params.commit:q} \\
            > {log:q} 2>&1
        """

# Only define module-based CellBender rules for this method. Existing configurations
# for none/SoupX do not need the new tool entry.
if ambient_rna_method == "cellbender":
    cellbender_settings = config["options"].get("cellbender_settings", "default")
    cellbender_training = CELLBENDER_SETTINGS[cellbender_settings]

    rule cellbender:
        input:
            raw = cellbender_input(join(workpath, "{sample}", "outs"))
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
        matrix = seurat_qc_matrix_inputs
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
        data = seurat_qc_matrix_dir,
        matrix_source = ambient_rna_method if ambient_rna_method != "none" else "cellranger",
        seurat = join("workflow", "scripts", "seuratSampleQC.R"),
        filter = filterFile,
        metadata = metadataFile
    container: config["images"]["r_base"]
    shell:
        """
        Rscript {params.seurat} \\
            --workdir {params.outdir} \\
            --datapath {params.data:q} \\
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
        filter = filterFileBool,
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
        cell_filters = expand(rules.seuratQC.output.cell_filter, sample=samples)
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
        rds = expand(rules.seuratQC.output.rds, sample=samples),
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

rule sampleCleanup:
    input:
        html = join(workpath, "{sample}", "outs", "web_summary.html")
    output:
        cleanup = touch(join(workpath, "cleanup", "{sample}.samplecleanup"))
    # Runs inline in the master Snakemake process when --group-jobs is set
    # instead of its own sbatch job (see the "localrules:" directive in
    # the Snakefile) -- it's a near-instant cleanup step that would
    # otherwise cost its own queue slot for no benefit.
    params:
        rname = "sampleCleanup",
        cr_temp = join(workpath, "{sample}", "SC_RNA_COUNTER_CS")
    shell:
        """
        if [ -d '{params.cr_temp}' ]; then
            rm -r {params.cr_temp}
        fi
        """

rule aggregateCleanup:
    input:
        rules.aggregate.output
    output:
        cleanup = touch(join(workpath, "cleanup", "{sample}.aggregatecleanup"))
    params:
        rname = "aggregateCleanup",
        cr_temp = join(workpath, "AggregateDatasets", "SC_RNA_AGGREGATOR_CS")
    shell:
        """
        rm -r {params.cr_temp}
        """

rule seuratIntegrate:
    input:
        rds = expand(rules.seuratQC.output.rds, sample=samples)
    output:
        rds = join(workpath, "seurat", "integrate", "integrated_sct.rds")
    params:
        rname = "seurateIntegrate",
        script = join(workpath, "workflow", "scripts", "seuratIntegrate.R"),
        workdir = join(workpath, "seurat", "integrate"),
        rds = ','.join(expand(rules.seuratQC.output.rds, sample=samples)),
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

rule azimuth_human:
  input:
    rds = join(workpath, "seurat", "{sample}", "seur_cluster.rds")
  output:
    #rds = join(workpath, "azimuth", "{sample}", "seur_cluster_azimuth.rds"),
    metadata = join(workpath, "azimuth", "{sample}", "azimuth_human_metadata.csv")
  log:
    log = join(workpath, "azimuth", "{sample}", "azimuth_human.log")
  params:
    rname = "azimuth_human",
    script = join(workpath, "workflow", "scripts", "azimuth_human_celltyping.R"),
    outdir = join(workpath, "azimuth", "{sample}"),
    rlibs = config["r_libs"]["ext"]
  container: config["images"]["azimuth"]
  shell:
    """
    Rscript {params.script} \\
        --rds {input.rds} \\
        --metadata {output.metadata} \\
        --workdir {params.outdir} \\
        > {log}
    """

rule azimuth_mouse:
    input:
        rds = join(workpath, "seurat", "{sample}", "seur_cluster.rds")
    output:
        #rds = join(workpath, "azimuth", "{sample}", "seur_cluster_azimuth_mouse.rds"),
        metadata = join(workpath, "azimuth", "{sample}", "azimuth_mouse_metadata.csv")
    log:
        join(workpath, "azimuth", "{sample}", "azimuth.log")
    params:
        rname = "azimuth_mouse",
        outdir = join(workpath, "azimuth", "{sample}"),
        script = join("workflow", "scripts", "azimuth_mouse_celltyping.R"),
        reference = lambda wildcards: config["references"][genome]["azimuth_pansci"],
        rlibs = config["r_libs"]["ext"]
    container: config["images"]["azimuth"]
    shell:
        """
        Rscript {params.script} \\
            --rds {input.rds} \\
            --metadata {output.metadata} \\
            --workdir {params.outdir} \\
            --ref {params.reference} \\
            > {log}
        """

rule azimuth_human_report:
  input:
    rds = join(workpath, "azimuth", "{sample}", "azimuth_human_metadata.csv")
  output:
    report = join(workpath, "azimuth", "{sample}", "{sample}_Azimuth_Human_Report.html")
  params:
    rname = "azimuth_human_report",
    script = join(workpath, "workflow", "scripts", "AzimuthPanHumanPyReport.Rmd"),
    outdir = join(workpath, "azimuth", "{sample}"),
    sample = "{sample}",
    tmpdir = tmpdir,
  container: config["images"]["r_base"]
  shell:
        """
        mkdir -p {params.tmpdir}
        workdir=$(mktemp -d "{params.tmpdir}/seuratQCReport.{params.sample}.XXXXXX")
        cd "$workdir"
        cp {params.script} ./{params.sample}.Rmd
        R -e "rmarkdown::render('{params.sample}.Rmd', params=list(workdir='{params.outdir}', sample='{params.sample}'), output_file='{output.report}')"
        """

rule azimuth_mouse_report:
  input:
    rds = join(workpath, "azimuth", "{sample}", "azimuth_mouse_metadata.csv")
  output:
    report = join(workpath, "azimuth", "{sample}", "{sample}_Azimuth_Mouse_Report.html")
  params:
    rname = "azimuth_mouse_report",
    script = join(workpath, "workflow", "scripts", "AzimuthPanSciMouseReport.Rmd"),
    outdir = join(workpath, "azimuth", "{sample}"),
    sample = "{sample}",
    tmpdir = tmpdir,
  container: config["images"]["r_base"]
  shell:
        """
        mkdir -p {params.tmpdir}
        workdir=$(mktemp -d "{params.tmpdir}/seuratQCReport.{params.sample}.XXXXXX")
        cd "$workdir"
        cp {params.script} ./{params.sample}.Rmd
        R -e "rmarkdown::render('{params.sample}.Rmd', params=list(workdir='{params.outdir}', sample='{params.sample}'), output_file='{output.report}')"
        """

rule azimuthSummaryReport:
    input:
        azimuthAllOutput
    output:
        report = join(workpath, "azimuth", "Azimuth_Summary_Report.html")
    params:
        rname = "azimuthSummaryReport",
        workdir = join(workpath, "azimuth"),
        genome = genome,
        script = join(workpath, "workflow", "scripts", "azimuthSummaryReport.Rmd")
    container: config["images"]["r_base"]
    shell:
        """
        R -e "rmarkdown::render('{params.script}', params=list(workdir='{params.workdir}', reference='{params.genome}'), output_file='{output.report}')"
        """

rule azimuthCombineMetadata:
    input:
        azimuthAllOutput
    output:
        metadata = join(workpath, "azimuth", "Combined_Metadata.csv")
    params:
        rname = "azimuthCombineMetadata",
        metadata = ','.join(azimuthAllOutput()),
        script = join(workpath, "workflow", "scripts", "azimuth_combine_metadata.R")
    container: config["images"]["r_base"]
    shell:
        """
        Rscript {params.script} \\
            --metadatafiles {params.metadata} \\
            --output {output.metadata}
        """

if genome in ['hg38', 'hg2024', 'mm10', 'mm2024']:
        rule copyAzimuthReport:
            input:
                    report = azimuthOutput
            output:
                    report = join(workpath, "finalreport", "azimuth", "{sample}_Azimuth_" + AZIMUTH_SPECIES + "_Report.html")
            params:
                    rname = "copyAzimuthReport",
                    outdir = join(workpath, "finalreport", "azimuth")
            shell:
                    """
                    cp {input.report:q} {output.report:q}
                    """
        
        rule copyAzimuthSummaryReport:
            input:
                    report = join(workpath, "azimuth", "Azimuth_Summary_Report.html")
            output:
                    report = join(workpath, "finalreport", "azimuth", "Azimuth_Summary_Report.html")
            params:
                    rname = "copyAzimuthSummaryReport",
                    outdir = join(workpath, "finalreport", "azimuth")
            shell:
                    """
                    cp {input.report:q} {output.report:q}
                    """