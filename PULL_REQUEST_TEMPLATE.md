## Description

<!-- What does this PR change, and why? -->

## Checklist

- [ ] The change is documented in `docs/parameters.md` (if it adds/changes a parameter)
- [ ] The change is documented in `docs/output.md` (if it changes outputs)
- [ ] `tests/test_python_layer.sh` passes locally
- [ ] The full pipeline runs on the synthetic dataset (`-profile test,docker`)
- [ ] Every new process emits a `versions.yml`
- [ ] Every new process has a container *and* conda directive in `conf/modules.config`
- [ ] `CHANGELOG.md` has an entry
- [ ] The change does not break resume (`nextflow run . -resume`)