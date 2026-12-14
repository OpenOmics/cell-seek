"""Exercise the public CLI with FASTQs and imported ARC captures. No count jobs run."""
import csv
from pathlib import Path
import re
import subprocess
import tempfile


ROOT = Path(__file__).resolve().parents[1]


def dry_run(output, inputs, *options):
    result = subprocess.run(
        [str(ROOT / "cell-seek"), "run", "--pipeline", "multiome", "--cellranger", "2.1.0",
         "--genome", "hg38", "--mode", "slurm", "--dry-run", "--input", *map(str, inputs),
         "--output", str(output), *options],
        cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
    )
    if result.returncode:
        raise RuntimeError(result.stdout)
    return {name: int(count) for name, count in re.findall(
        r"^(\w+)\s+(\d+)\s*$", result.stdout, re.MULTILINE
    )}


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

        captures = [root / name for name in ("A", "B")]
        required = [
            "web_summary.html", "summary.csv", "filtered_feature_bc_matrix.h5",
            "atac_fragments.tsv.gz", "atac_fragments.tsv.gz.tbi", "per_barcode_metrics.csv",
            "raw_feature_bc_matrix.h5", "gex_molecule_info.h5",
            "analysis/clustering/gex/graphclust/clusters.csv",
        ]
        for kind in ("raw", "filtered"):
            required.extend(f"{kind}_feature_bc_matrix/{name}" for name in
                            ("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz"))
        for capture in captures:
            for name in required:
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


if __name__ == "__main__":
    test_multiome()
