# Changelog

## [v1.1.0] - 2026-11-30

### Added
- Docker image (Windows, macOS, Linux) with all third-party tools pinned to the versions in use;
  `docker compose` mounts `Projects` and `PaREX-databases` from the host. See "Installation with Docker" in the README.
- `-j/--jobs N`: process samples in parallel in resfinder, oprD, piuAD, gene_absence, PDC and mlst
  (default 1, same behaviour as before). Results keep the sample-list order. A sample that fails is logged
  and skipped instead of aborting the whole run.
- Test suite (`pytest`, see `requirements-dev.txt`): BLAST parsing, PDC/oprD/piuAD/gene_absence classification,
  ResFinder filtering, Snippy translation, Excel generation, parallel runs and the CLI contract used by the web app.
  The optional regression test against a local project runs with `PAREX_TEST_PROJECT=<path> pytest -m local`.

### Fixed
- Summary Excel without Snippy results lost the oprD and PDC columns.
- PDC: samples without any protein hit were reported as `d,e,l,e,t,e,d`. They are now `deleted`.
- PDC: rows for non-functional PDC-1 (nucleotide frameshift) lacked the `gaps` column and used the raw score
  instead of the bit score.
- piuAD: the protein BLAST always used piuD as the reference, even when piuA was the best match.
- oprD: crashed when BLAST failed for every reference. "Deleted" rows now report values from the best hit.
- `execute_command`: a tool writing a lot to stderr could block the pipeline.
- Steps run on their own (`__main__`) no longer fail with `KeyError` when `--file` is missing. SPAdes skips assembly when an assembly is given with `--file`.
- `--keep_output` defaults to True in every step.
- resfinder: the working directory is no longer changed, and `--parse-output` no longer crashes when the JSON is missing.
- PDF generation with an empty summary.

### Changed
- `split_pdc_file.py` (hardcoded paths, not part of the pipeline) moved to `review/`.

## [v1.0.0] - 2025-08-30

Code as submitted to Antimicrobial Agents and Chemotherapy, https://doi.org/10.1128/aac.01326-25
