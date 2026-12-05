# Container images

Three slim images keep the pipeline runnable everywhere:

| Image | Contents | Used by |
|---|---|---|
| `tools` | fastp, cutadapt, vsearch, seqkit, MAFFT, FastTree, IQ-TREE, MultiQC, python3 | processes labelled `TOOLS` |
| `r-amplicon` | R 4.4 + DADA2, phyloseq, vegan, ape, picante, phangorn, decontam, ANCOMBC, Biostrings, ggplot2, gridExtra | processes labelled `R_AMPLICON` |
| `python` | Python 3.11 + matplotlib | processes labelled `AMPFLOW_PY` |

## Build

```bash
make docker-build          # tags ghcr.io/ampliconflow/{tools,r-amplicon,python}:0.1.1
make docker-push           # push to your registry (set REGISTRY=...)
```

## Note on reproducibility

The images are built from the same `conda/*.yml` files as `-profile conda`, pinned through
conda-forge/bioconda. For a fully bit-reproducible image, build with
`conda-lock` or `micromamba` lockfiles and pin the base image by digest:

```bash
micromamba repoquery ...   # generate a lockfile, then:
# Dockerfile: COPY lockfile.yaml /opt/conda/lock.yaml
# RUN micromamba install -y -f /opt/conda/lock.yaml
```

If you prefer not to build images, use `-profile conda`, which creates
environments from the same Bioconda recipes on the fly.