"""Let ARC create its own pipestance on the first count invocation."""

import errno
import sys
from pathlib import Path


def prepare(sample, outputs):
    if sample.is_symlink():
        raise RuntimeError(f"Refusing to run ARC count in a symlinked sample directory: {sample}")
    if not sample.exists() or (sample / "_invocation").is_file():
        return

    # Snakemake creates all declared output parents before running the shell.
    # ARC interprets any existing sample directory as a request to resume.
    directories = {sample}
    for output in outputs:
        relative = output.relative_to(sample / "outs")
        directories.update(sample / "outs" / parent for parent in relative.parents)

    if any(path.is_symlink() for path in directories):
        raise RuntimeError(f"Existing output tree contains a symlink: {sample}")
    for path in sorted(directories, key=lambda path: len(path.parts), reverse=True):
        try:
            path.rmdir()
        except FileNotFoundError:
            pass
        except OSError as error:
            if error.errno != errno.ENOTEMPTY:
                raise
    if sample.exists():
        raise RuntimeError(
            f"{sample} contains existing files but has no ARC _invocation. "
            "Preserve that directory and use a fresh output location."
        )


if __name__ == "__main__":
    prepare(Path(sys.argv[1]), [Path(path) for path in sys.argv[2:]])
