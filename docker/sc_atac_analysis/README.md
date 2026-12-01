# Signac scATAC Analysis Image

This image provides the R dependencies for scATAC analysis. The analysis scripts
and report templates live in `workflow/scripts`, so editing them does not require
rebuilding the image.

Build for `linux/amd64` to run on Biowulf's x86_64 nodes, including when building
on an Apple Silicon Mac.

Run these commands from the repository root:

```bash
cd docker/sc_atac_analysis

# Build and tag the image for Biowulf
docker build --platform linux/amd64 --no-cache -t ghcr.io/openomics/cell-seek:signac_analysis-0.1.0 .

# Optional: take a peek inside (run exit when finished)
docker run --platform linux/amd64 --rm -it ghcr.io/openomics/cell-seek:signac_analysis-0.1.0 /bin/bash

# Log in with your GitHub username and use your token as the password
docker login ghcr.io -u YOUR_GITHUB_USERNAME

# Push to GitHub Container Registry
docker push ghcr.io/openomics/cell-seek:signac_analysis-0.1.0

# Verify the published image includes linux/amd64
docker buildx imagetools inspect ghcr.io/openomics/cell-seek:signac_analysis-0.1.0
```

Use a GitHub personal access token (classic) with `write:packages` scope and an
account with permission to push to the OpenOmics package. See
[GitHub's authentication instructions](https://docs.github.com/en/packages/working-with-a-github-packages-registry/working-with-the-container-registry#authenticating-with-a-personal-access-token-classic).

The workflow uses
`docker://ghcr.io/openomics/cell-seek:signac_analysis-0.1.0` in
`config/containers.json`; Docker commands omit the `docker://` prefix.
