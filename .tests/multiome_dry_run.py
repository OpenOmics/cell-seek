"""Exercise the public CLI with FASTQs and imported ARC captures. No count jobs run."""
import csv
from pathlib import Path
import re
import subprocess
import sys
import tempfile


ROOT = Path(__file__).resolve().parents[1]


def dry_run(output, inputs, *options, version="2.1.0", expected_count_outputs=None):
    result = subprocess.run(
        [str(ROOT / "cell-seek"), "run", "--pipeline", "multiome", "--cellranger", version,
         "--genome", "hg38", "--mode", "slurm", "--dry-run", "--input", *map(str, inputs),
         "--output", str(output), *options],
        cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
    )
    if result.returncode:
        raise RuntimeError(result.stdout)
    if expected_count_outputs is not None:
        count = re.search(r"^rule count:\n.*?^    output: ([^\n]+)", result.stdout, re.MULTILINE | re.DOTALL)
        assert count, result.stdout
        paths = count.group(1).split(", ")
        assert {str(Path(path).relative_to(output / "Capture/outs")) for path in paths} == expected_count_outputs
    return {name: int(count) for name, count in re.findall(
        r"^(\w+)\s+(\d+)\s*$", result.stdout, re.MULTILINE
    )}


def test_arc_count_startup():
    # Match the output-parent directories Snakemake creates before calling ARC.
    prepare = ROOT / "workflow/scripts/prepare_arc_count.py"
    with tempfile.TemporaryDirectory(prefix="arc-startup-") as tmp:
        sample = Path(tmp) / "Capture"
        outputs = [sample / "outs" / path for path in (
            "web_summary.html", "filtered_feature_bc_matrix.h5", "raw_feature_bc_matrix.h5",
            "analysis/clustering/gex/gene_expression_graphclust/clusters.csv",
        )]
        command = [sys.executable, str(prepare), str(sample), *map(str, outputs)]
        for output in outputs:
            output.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(command, check=True)
        assert not sample.exists(), "ARC must be able to create the fresh sample directory"

        sample.mkdir()
        invocation = sample / "_invocation"
        invocation.write_text("checkpoint")
        subprocess.run(command, check=True)
        assert invocation.read_text() == "checkpoint"

        existing = sample / "existing-file"
        invocation.rename(existing)
        result = subprocess.run(command, capture_output=True, text=True)
        assert result.returncode and "no ARC _invocation" in result.stderr
        assert existing.read_text() == "checkpoint"


def test_multiome():
    with tempfile.TemporaryDirectory(prefix="cell-seek-multiome-") as tmp:
        root = Path(tmp)
        libraries = root / "libraries.csv"
        with libraries.open("w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(["Name", "Flowcell", "Sample", "Type"])
            writer.writerow(["Capture", ".tests", "WT", "Gene Expression"])
            writer.writerow(["Capture", ".tests", "WT", "Chromatin Accessibility"])
        fastqs = sorted((ROOT / ".tests").glob("WT_S1_*.fastq.gz"))
        jobs = dry_run(root / "fastq", fastqs, "--libraries", str(libraries))
        assert jobs["count"] == jobs["seuratQC"] == jobs["prelim_analysis_one"] == 1
        assert "seuratIntegrate" not in jobs

        # Native ARC 2.2.0 outputs from the GEM-X count. MEX files may remain inside Martian stages.
        dry_run(root / "fastq_soupx", fastqs, "--libraries", str(libraries), "--ambient-rna-method", "soupx",
                version="2.2.0", expected_count_outputs={
                    "web_summary.html", "summary.csv", "filtered_feature_bc_matrix.h5", "raw_feature_bc_matrix.h5",
                    "atac_fragments.tsv.gz", "atac_fragments.tsv.gz.tbi", "per_barcode_metrics.csv",
                    "analysis/clustering/gex/gene_expression_graphclust/clusters.csv",
                })

        captures = [root / name for name in ("A", "B")]
        required = [
            "web_summary.html", "summary.csv", "filtered_feature_bc_matrix.h5",
            "atac_fragments.tsv.gz", "atac_fragments.tsv.gz.tbi", "per_barcode_metrics.csv",
            "raw_feature_bc_matrix.h5", "gex_molecule_info.h5",
        ]
        for capture, layout in zip(captures, ("gene_expression_graphclust", "graphclust")):
            for name in [*required, f"analysis/clustering/gex/{layout}/clusters.csv"]:
                path = capture / "outs" / name
                path.parent.mkdir(parents=True, exist_ok=True)
                path.touch()

        for mode in ("aggregate", "soupx", "cellbender"):
            flags = ("--aggregate", "mapped") if mode == "aggregate" else ("--ambient-rna-method", mode)
            jobs = dry_run(root / mode, captures, *flags)
            assert "count" not in jobs and "librariesCSV" not in jobs
            assert jobs["prelim_analysis_one"] == jobs["seuratQC"] == 2
            assert jobs["prelim_analysis_all"] == jobs["seuratIntegrate"] == 1
            assert jobs[mode] == (1 if mode == "aggregate" else 2)
            if mode == "cellbender":
                assert jobs["cellbenderRNA"] == jobs["cellbenderMatrix"] == 2

        legacy = captures[1]
        (legacy / "outs/raw_feature_bc_matrix.h5").unlink()
        for kind in ("raw", "filtered"):
            matrix = legacy / "outs" / f"{kind}_feature_bc_matrix"
            matrix.mkdir()
            for name in ("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz"):
                (matrix / name).touch()
        jobs = dry_run(root / "mixed_inputs", captures, "--ambient-rna-method", "soupx")
        assert jobs["soupx"] == 2 and "count" not in jobs


if __name__ == "__main__":
    test_arc_count_startup()
    test_multiome()
