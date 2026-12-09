# Updating third-party tools and databases

PaREx results depend on the versions of the tools it runs (SPAdes, ResFinder + KMA, Snippy, MLST, BLAST) and on
their databases. Versions are pinned so that a result can be reproduced; updating them is a deliberate step that
is validated before it reaches `main`.

## Where versions live

| What | Where |
|---|---|
| Tools installed from git or release archives | `ARG` lines at the top of `docker/Dockerfile` (single source of truth) |
| BLAST+, samtools, Java, Perl modules | Ubuntu packages: they follow `UBUNTU_VERSION` |
| Python packages | `requirements.txt` and the `pip install` line in `docker/Dockerfile` |
| PaREx's own databases | `PaREX-databases` repository (own tags, e.g. `v1.1.0`) |

Every image records what it contains in `/opt/programs/VERSIONS` (and `VERSIONS.pip`):

```bash
docker compose run --rm parex cat /opt/programs/VERSIONS
```

## When

- Every 6 months, or when ResFinder/PointFinder publish a database update relevant to *P. aeruginosa*.
- When a new Ubuntu LTS is released (April of even years).
- Never in the middle of a study: a study is analysed with a single PaREx tag from start to finish.

## Process

All commands from the repository root, on a branch from `develop` (`git switch -c update/YYYY-MM develop`).

1. **Check** what has changed upstream:
   ```bash
   docker/update.sh check
   ```
   Read the release notes of every component you plan to change. Database updates (ResFinder/PointFinder)
   and major versions (SPAdes 3 → 4) are the ones most likely to change results.

2. **Change** one component (or a group that belongs together, e.g. ResFinder + KMA + databases):
   ```bash
   docker/update.sh set RESFINDER_DB_REF=<commit> POINTFINDER_DB_REF=<commit>
   ```

3. **Validate** the candidate image against a reference project with known results:
   ```bash
   docker/update.sh validate WORKSHOP2025 -j 4
   ```
   This builds `parex:candidate`, runs the test suite, reanalyses the reference assemblies into
   `Projects/WORKSHOP2025_candidate` (resfinder, oprD, PDC, mlst, gene_absence, piuAD, generate_excel) and
   writes `update_report.txt` with the version diff and the result diff.
   It starts from the reference assemblies, so SPAdes, Trimmomatic and Snippy are only checked to start;
   validating them needs a project with FASTQ files (e.g. a few isolates from ENA PRJEB94805, compared with
   Data S1 of the article).

4. **Review** every difference in the report. Each one must be explained (new gene in the database, renamed
   allele, bug fixed upstream...). Unexplained differences block the update. Delete the `_candidate` project
   when done.

5. **Record** the change in `CHANGELOG.md` (versions before → after and the expected differences in results),
   commit the `Dockerfile` (`build(docker): update <tool> to <version>`), merge into `develop` and release with a
   new tag. Rebuild the local image with `cd docker && docker compose build`.

## Notes

- `install.sh` (installation without Docker) is not covered by this process; keep its versions in line by hand.
- Snippy 4.6.0 bundles a samtools 1.10 binary that needs `libncursesw.so.5`; the image uses Ubuntu's samtools
  instead (Bioconda accepts samtools 1.10–1.20 for snippy 4.6.0). Snippy `master` no longer bundles binaries.
