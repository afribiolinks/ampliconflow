# Contributing to ampliconflow

Thanks for your interest!

## Ways to contribute

- **Bug reports** — open an issue with the Nextflow command you ran, the
  `.nextflow.log` file, and (if possible) a minimal input that reproduces it.
- **Feature requests** — describe the analysis you want and, ideally, the tool
  plus the reference that motivates it.
- **New primer presets** — add a row to `assets/primer_presets.tsv` with the
  amplicon length window. This is the easiest high-value contribution.
- **Code** — see below.

## Code contribution workflow

1. Fork, create a branch (`feat/<short-name>` or `fix/<short-name>`).
2. Make your change. Keep process logic thin in `modules/<process>/main.nf`;
   put substantive logic in `bin/` scripts (Python/R) so they can be tested
   without Nextflow.
3. Add or update tests:
   - Every new process must run on the synthetic data in `assets/test_data/`.
   - Every new `bin/` script should be exercised by
     `tests/test_python_layer.sh` (which runs without Nextflow or R).
4. Run locally:
   ```bash
   make lint          # includes `nextflow lint` (strict syntax)
   make test-python
   make stub          # wiring of all test profiles, seconds, no containers
   nextflow run . -profile test,docker   # or test,conda / test,singularity
   ```
   The test profile must complete end-to-end.
5. Ensure `versions.yml` is emitted by any process you touch, that it has a
   `stub:` block, stages its inputs into a subdirectory (`stageAs: 'input/*'`),
   and appears in `modules/local/README.md`. Validate any new user-facing
   parameter in `validateParams()` before it can reach a shell command.
6. Open a pull request against `main`.

## Style rules

- Nextflow DSL2 only; no DSL1 legacy syntax.
- One process per directory under `modules/local/<PROCESS>/main.nf`. (A few
  legacy `meta.yml` files exist; the authoritative signature index is
  `modules/local/README.md`.)
- Every process must emit a `versions.yml` and have a `label`, `cpus`,
  `memory`, and a **container *and*** conda directive in
  `conf/modules.config`.
- Stage helper scripts as explicit `path` inputs (see `main.nf`), do not rely
  on `$projectDir` inside process scripts (it is not mounted in containers).
- Do not hard-code absolute paths, database versions, or sample names.
- Parameters must be added to `nextflow.config` **and** documented in
  `docs/parameters.md` in the same pull request.
- Counts are integers; relative abundance is always a separate file.
- Taxonomy tables use the fixed schema
  `asv_id, kingdom, phylum, class, order, family, genus, species`.
- Disabled modules must still run and emit valid empty placeholders (static
  DAG policy — see `docs/design.md`).

## Licence

By contributing, you agree that your contributions will be licensed under the
MIT licence that covers this repository.