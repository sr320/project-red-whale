# Vendored from White Whale

Red Whale was built the way White Whale was built from AREE: code was copied
in and adapted, not imported. This file is the record.

- **Source:** <https://github.com/RobertsLab/project-white-whale>
- **Commit:** `69f308003dd73f52b39e2124db6151a12553a192` (2026-11-25, merge of PR 83)
- **Copied on:** 2026-12-01
- **Files:** 143 copied; 74 unchanged, 69 adapted

White Whale's own debt to AREE is recorded in its `VENDORED_FROM_AREE.md` at
that commit; comments in the copied code that say "adapted from AREE" still
mean that.

This file and `PLAN.md` are the only places in the repository that may name
White Whale's species (*Crassostrea / Magallana gigas*, taxid 29159) or its
assembly (`GCF_963853765.1`). `tests/test_species.py` fails if either turns
up anywhere else.

## Not copied

| What | Why |
|---|---|
| `src/whale/autopilot/`, `config/autopilot.yaml`, `tests/test_autopilot_*.py`, `tests/autopilot_fakes.py`, the `whale autopilot` command | Six studies do not need a scheduler (PLAN.md §4.3) |
| `registry/studies/*.yaml` (except `_TEMPLATE.yaml`), `registry/backlog.tsv`, `data/studies/`, `analysis/`, `config/<STUDY_ID>.config` | White Whale's studies and results; rebuilt here from nothing (PLAN.md §5) |
| `data/reference/gene_info/GCF_963853765.1.tsv.gz` | Another species' gene table; one per assembly is written in Phase 2 |
| `docs/` other than `adding_a_study.md` and `compute_profiles.md` | Keep the docs few (PLAN.md §6, lesson 9). The method docs (`snp_mask.md`, `enrichment.md`, `rnaseq.md`, `differential.md`, `replication.md`, `reference_bundle.md`, `fastq_mirror.md`, `mcp.md`, ...) were left behind |
| `PLAN.md`, `README.md`, `VENDORED_FROM_AREE.md` | Written for White Whale |

Two things follow from the docs decision and are not yet fixed:

- Comments and messages in the copied code still point at `docs/<name>.md`
  files that are not here. They describe White Whale at the commit above. The
  two docs that were copied link to them there.
- A `PLAN.md §n` in a copied code comment is a section of **White Whale's**
  plan, not of this repository's `PLAN.md`. New code written here cites this
  repository's plan.

Part claims and the `bs_capture` chemistry (PLAN.md §4.3) **were** copied:
they run through `claims.py`, `scope.py`, `results.py` and the dashboard, and
taking them out is a change of its own. They are unused. A part's results
follow the same rule as a whole study's:
`data/studies/<ID>/parts/<PART>/<ACCESSION>/`.

## What was changed

**Species in one place.** `config/species.yaml` holds the species, its taxid,
the names a deposit may carry, the resource's name and repository, and the
list of assemblies, lead first. `src/whale/species.py` reads it for Python and
`modules/common/species.nf` for the workflows. The taxon guard
(`ena.py`, `mirror.py`), the study schema's `species` (now checked by
`validate.py`), the MCP instructions, the CLI help, the worktree name and the
Nextflow manifest no longer hold a literal. The CLI is still `whale` and the
environment variables still `WHALE_*` (PLAN.md §8, decision 1).

**Two assemblies, never mixed (PLAN.md §4.1).**

- `data/reference/genome_assemblies.yaml` marks the lead `default: true` and
  the other `check: true`; `reference.registry_problems` (and `whale
  assemblies`) fail when it and `species.yaml` disagree.
- Results are committed per assembly, in `data/studies/<ID>/<ACCESSION>/`
  (`paths.results_dir`): QC table, run manifest, methylome manifest, study
  summary, gene tables, enrichment tables, `rnaseq/`, `differential/` and the
  replication report. Registration, sample sheets, FASTQ manifest, curation,
  `claims.yaml` and `status.yaml` are shared and stay in `data/studies/<ID>/`.
  The data host has the same split: `methylomes/<ID>/<ACCESSION>/`,
  `rnaseq/<ID>/<ACCESSION>/`.
- `status.yaml` gains `assemblies`: how far each assembly's run has got. The
  study's `stage` is the lead assembly's. `record-run`, `record-enrichment`
  and `record-rnaseq` refuse a run on an assembly that is not in
  `species.yaml`; a run on the check assembly never moves the stage or marks
  the PR ready (`results.record_stages`).
- Everything that reads results takes one assembly, by default the lead:
  `dashboard.summaries_on_main`, `atlas.pool` and `build`, `differential`,
  `replication`, the query `Store` and `whale mcp`. `build-atlas`,
  `differential`, `replicate` and `mcp` have `--assembly`. The atlas no
  longer picks "the most common assembly" and drops the rest.
- The dashboard data lists each study's stage per assembly and whether its
  second-assembly check is still owed.
- **Workflows.** `params.genome_assembly` is null by default, meaning every
  assembly in `species.yaml`. In `workflows/methylation` and
  `workflows/rnaseq` the assembly is a channel dimension added after
  trimming: reads are trimmed once, then aligned or quantified per assembly,
  and published to `<outdir>/<ID>/<ACCESSION>/`. Each assembly gets its own
  index (`<index dir>/<ACCESSION>/`), QC gate, feature tables, SNP mask and
  run manifest, and `record-run` is called once per assembly, lead first.
  `--snp_mask` takes several masks, comma-separated, and matches each to its
  assembly by the mask's own manifest.
  `workflows/snp_mask` and `workflows/enrichment` take **one** assembly per
  run (`--genome_assembly`) and stop if more than one would apply.
- **Fixtures.** `tests/fixtures/reference/TEST2` is a second fixture
  assembly: the same fixture genome in different contigs with its own gene and
  transcript IDs (`tests/fixtures/make_second_assembly.py`). The `test`
  profile runs `TEST` and `TEST2`.

**Tests.** The dashboard tests read a fixed backlog
(`tests/fixtures/backlog.tsv`) in place of the repository's own. The ENA
parser fixtures (`tests/fixtures/ena/PRJNA173440_*`) are White Whale's,
relabelled to this species' name and taxid so the taxon guard passes: they
are parser fixtures, not a record of a real *C. virginica* deposit. Test
study IDs such as `WANG2020_TIDAL_HEAT_WGBS` are kept as arbitrary names.

**Copied later (2026-12-16), from commit `bc6fe20b8bf33b339b1c6076171627c82bc91bf8`:**
methylation against expression. `src/whale/regulation.py`,
`src/whale/rnaseq_differential.py`, `workflows/differential/deseq2.R`,
`site/atlas/regulation.html` and `tests/test_regulation.py`, all adapted, plus the
promoter composition and tx2gene parts of `src/whale/reference.py`. Changes:

- every command and path takes one assembly;
- no isoform measure for 3' tag libraries;
- overlap of changed genes is tested only when at least one shared gene is
  expected by chance, and MBD-BS is never pooled;
- partial correlations under 0.1 are called negligible;
- plasticity must beat shuffled group labels.

## Files

| File | State against the source commit |
|---|---|
| `.github/PULL_REQUEST_TEMPLATE/study.md` | unchanged |
| `.github/workflows/ci.yml` | adapted |
| `.github/workflows/pages.yml` | unchanged |
| `.gitignore` | unchanged |
| `LICENSE` | unchanged |
| `Makefile` | adapted |
| `config/base.config` | adapted |
| `data/data_host.yaml` | adapted |
| `data/reference/genome_assemblies.yaml` | adapted |
| `data/reference/snp_masks.yaml` | adapted |
| `docs/adding_a_study.md` | adapted |
| `docs/compute_profiles.md` | adapted |
| `modules/enrichment/bowtie2.nf` | adapted |
| `modules/enrichment/counts.nf` | adapted |
| `modules/enrichment/dedup.nf` | adapted |
| `modules/methylation/bismark.nf` | adapted |
| `modules/methylation/fastqc.nf` | unchanged |
| `modules/methylation/features.nf` | adapted |
| `modules/methylation/manifest.nf` | adapted |
| `modules/methylation/qc.nf` | adapted |
| `modules/methylation/trim_galore.nf` | unchanged |
| `modules/rnaseq/fastp.nf` | unchanged |
| `modules/rnaseq/fastqc.nf` | unchanged |
| `modules/rnaseq/manifest.nf` | adapted |
| `modules/rnaseq/matrices.nf` | adapted |
| `modules/rnaseq/multiqc.nf` | adapted |
| `modules/rnaseq/salmon.nf` | adapted |
| `modules/snp_mask/snp_mask.nf` | unchanged |
| `pyproject.toml` | adapted |
| `registry/controlled_vocabularies/assay_chemistry.yaml` | unchanged |
| `registry/controlled_vocabularies/compute_profile.yaml` | unchanged |
| `registry/controlled_vocabularies/life_stage.yaml` | unchanged |
| `registry/controlled_vocabularies/pipeline_stage.yaml` | unchanged |
| `registry/controlled_vocabularies/quality_flags.yaml` | unchanged |
| `registry/controlled_vocabularies/rnaseq_relationship.yaml` | unchanged |
| `registry/controlled_vocabularies/sample_unit.yaml` | unchanged |
| `registry/controlled_vocabularies/stressor.yaml` | unchanged |
| `registry/controlled_vocabularies/tissue.yaml` | unchanged |
| `registry/studies/_TEMPLATE.yaml` | adapted |
| `schemas/status.schema.json` | adapted |
| `schemas/study.schema.json` | adapted |
| `site/atlas/atlas.css` | unchanged |
| `site/atlas/atlas.js` | adapted |
| `site/atlas/concordance.html` | adapted |
| `site/atlas/genes.html` | adapted |
| `site/atlas/landscape.html` | adapted |
| `site/index.html` | adapted |
| `src/whale/__init__.py` | adapted |
| `src/whale/atlas.py` | adapted |
| `src/whale/checksums.py` | unchanged |
| `src/whale/claims.py` | adapted |
| `src/whale/cli.py` | adapted |
| `src/whale/curation.py` | unchanged |
| `src/whale/dashboard.py` | adapted |
| `src/whale/differential.py` | adapted |
| `src/whale/ena.py` | adapted |
| `src/whale/enrichment.py` | adapted |
| `src/whale/fastq.py` | unchanged |
| `src/whale/mirror.py` | adapted |
| `src/whale/net.py` | unchanged |
| `src/whale/paths.py` | adapted |
| `src/whale/query/__init__.py` | adapted |
| `src/whale/query/server.py` | adapted |
| `src/whale/query/store.py` | adapted |
| `src/whale/query/tools.py` | adapted |
| `src/whale/reference.py` | adapted |
| `src/whale/registry.py` | unchanged |
| `src/whale/replication.py` | adapted |
| `src/whale/results.py` | adapted |
| `src/whale/rnaseq.py` | adapted |
| `src/whale/scope.py` | unchanged |
| `src/whale/snp_mask.py` | unchanged |
| `src/whale/validate.py` | adapted |
| `src/whale/vocab.py` | unchanged |
| `tests/check_enrichment_run.py` | unchanged |
| `tests/check_real_run.py` | unchanged |
| `tests/check_rnaseq_run.py` | unchanged |
| `tests/conftest.py` | adapted |
| `tests/fixtures/ena/PRJNA173440_read_run.tsv` | adapted |
| `tests/fixtures/ena/PRJNA173440_samples.xml` | adapted |
| `tests/fixtures/make_enrichment_fixtures.py` | unchanged |
| `tests/fixtures/make_fixtures.py` | unchanged |
| `tests/fixtures/make_rnaseq_fixtures.py` | adapted |
| `tests/fixtures/reads/TEST2026_FIXTURE_MEDIP/E1_1.fastq.gz` | unchanged |
| `tests/fixtures/reads/TEST2026_FIXTURE_MEDIP/E1_2.fastq.gz` | unchanged |
| `tests/fixtures/reads/TEST2026_FIXTURE_MEDIP/E2_1.fastq.gz` | unchanged |
| `tests/fixtures/reads/TEST2026_FIXTURE_WGBS/S1_1.fastq.gz` | unchanged |
| `tests/fixtures/reads/TEST2026_FIXTURE_WGBS/S1_2.fastq.gz` | unchanged |
| `tests/fixtures/reads/TEST2026_FIXTURE_WGBS/S2_1.fastq.gz` | unchanged |
| `tests/fixtures/reads/TEST2026_FIXTURE_WGBS/rnaseq/R1_1.fastq.gz` | unchanged |
| `tests/fixtures/reads/TEST2026_FIXTURE_WGBS/rnaseq/R1_2.fastq.gz` | unchanged |
| `tests/fixtures/reads/TEST2026_FIXTURE_WGBS/rnaseq/R2_1.fastq.gz` | unchanged |
| `tests/fixtures/reference/TEST/features/exons.bed` | unchanged |
| `tests/fixtures/reference/TEST/features/genes.bed` | unchanged |
| `tests/fixtures/reference/TEST/features/intergenic.bed` | unchanged |
| `tests/fixtures/reference/TEST/features/introns.bed` | unchanged |
| `tests/fixtures/reference/TEST/features/promoters.bed` | unchanged |
| `tests/fixtures/reference/TEST/genomic.fna` | unchanged |
| `tests/fixtures/reference/TEST/rna.fna` | adapted |
| `tests/fixtures/reference/TEST/tx2gene.tsv` | unchanged |
| `tests/fixtures/rnaseq/samplesheet.tsv` | unchanged |
| `tests/fixtures/rnaseq/truth.tsv` | unchanged |
| `tests/fixtures/samplesheet.tsv` | unchanged |
| `tests/fixtures/samplesheet_enrichment.tsv` | unchanged |
| `tests/plant_snps.py` | unchanged |
| `tests/test_atlas.py` | adapted |
| `tests/test_claims.py` | unchanged |
| `tests/test_curation.py` | unchanged |
| `tests/test_dashboard.py` | adapted |
| `tests/test_differential.py` | adapted |
| `tests/test_ena.py` | adapted |
| `tests/test_enrichment.py` | adapted |
| `tests/test_fastq.py` | unchanged |
| `tests/test_fastq_mirror.py` | unchanged |
| `tests/test_methylome_features.py` | unchanged |
| `tests/test_methylome_qc.py` | unchanged |
| `tests/test_mirror.py` | adapted |
| `tests/test_net.py` | unchanged |
| `tests/test_query.py` | adapted |
| `tests/test_reference.py` | adapted |
| `tests/test_registry.py` | adapted |
| `tests/test_replication.py` | adapted |
| `tests/test_results.py` | adapted |
| `tests/test_rnaseq.py` | adapted |
| `tests/test_rnaseq_quant.py` | unchanged |
| `tests/test_scope.py` | unchanged |
| `tests/test_snp_mask.py` | unchanged |
| `tests/test_validate.py` | unchanged |
| `workflows/differential/dss.R` | adapted |
| `workflows/enrichment/bin/enrichment_counts.py` | unchanged |
| `workflows/enrichment/main.nf` | adapted |
| `workflows/enrichment/nextflow.config` | unchanged |
| `workflows/methylation/bin/methylome_features.py` | unchanged |
| `workflows/methylation/bin/methylome_qc.py` | unchanged |
| `workflows/methylation/main.nf` | adapted |
| `workflows/methylation/nextflow.config` | unchanged |
| `workflows/rnaseq/bin/rnaseq_quant.py` | unchanged |
| `workflows/rnaseq/main.nf` | adapted |
| `workflows/rnaseq/nextflow.config` | unchanged |
| `workflows/snp_mask/bin/pileup_sites.awk` | unchanged |
| `workflows/snp_mask/bin/snp_mask.py` | unchanged |
| `workflows/snp_mask/main.nf` | adapted |
| `workflows/snp_mask/nextflow.config` | unchanged |
