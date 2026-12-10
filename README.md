# project-red-whale

Red Whale is the eastern oyster (*Crassostrea virginica*) counterpart of
[White Whale](https://github.com/RobertsLab/project-white-whale): every public
DNA methylation dataset for the species, reprocessed from raw reads with one
pipeline, so studies can be compared.

Unlike White Whale, it processes every dataset **twice**, once on each of the
two *C. virginica* reference assemblies, and keeps the two sets of results
apart:

| Assembly | Role |
|---|---|
| `GCF_002022765.2` (C_virginica-3.0) | **Lead.** What the published papers used. The dashboard, the atlas and paper replication are on it. |
| `GCF_053477285.1` (ASM5347728v1, 2025) | **Second-assembly check.** Every analysis is repeated on it to ask whether a result holds on a different genome. |

No table, matrix, mask or page holds rows from two assemblies, and lift-over
is never used. [PLAN.md](PLAN.md) has the reasoning, the data that exists and
the phases.

## Where things are

| Path | What |
|---|---|
| [PLAN.md](PLAN.md) | The plan: data, goals, decisions, phases, open decisions |
| [config/species.yaml](config/species.yaml) | The species, its taxid and its assemblies: the only place they are written |
| `data/reference/genome_assemblies.yaml` | Details of each assembly (`default: true` on the lead, `check: true` on the other) |
| `registry/` | Study registrations and controlled vocabularies |
| `data/studies/<STUDY_ID>/` | Shared by both assemblies: sample sheet, FASTQ manifest, curation, `status.yaml` |
| `data/studies/<STUDY_ID>/<ACCESSION>/` | One assembly's results: QC, summary, gene tables, RNA-seq, differential, replication |
| `src/whale/` | The `whale` command line |
| `workflows/`, `modules/` | Nextflow: methylation, RNA-seq, enrichment, SNP mask, differential |
| [docs/adding_a_study.md](docs/adding_a_study.md), [docs/compute_profiles.md](docs/compute_profiles.md) | How to add a study; how each machine is set up |
| [VENDORED_FROM_WHITE_WHALE.md](VENDORED_FROM_WHITE_WHALE.md) | What was copied from White Whale, from which commit, and what was changed |

## Setting up

```bash
pip install -e ".[dev,mcp]"
```

```bash
make test
```

```bash
make stub
```

`whale` is also White Whale's command name. Keep the two projects in separate
environments.

`whale assemblies` lists the assemblies and checks that the two registries
agree. A workflow run aligns to both unless `--genome_assembly` names one;
the SNP mask and enrichment workflows take one assembly per run.

## Status

As of 2026-12-10, phases 0 to 4 are done and phase 5 has begun
([PLAN.md §7](PLAN.md)):

- **Phase 1, registry.** Eight studies are registered in `registry/studies/`;
  `whale backlog` lists them and how far each has got.
- **Phase 2, references.** Both assembly bundles are verified against NCBI's
  checksums, and the gene ID map between the two annotations is committed
  (56% of lead genes pair one to one).
- **Phase 3, first study.** `VENKATARAMAN2020_OA_GONAD_MBDBS` (PRJNA513384,
  MBD-BS) is `summarized` on both assemblies; 9 of 10 libraries pass the QC
  gate on each. The QC gate has thresholds for each chemistry; the MBD-BS and
  epiGBS ones are provisional.
- **Phase 4, WGBS study and masks.** `VENKATARAMAN2024_PCO2_GONAD_WGBS`
  (PRJNA1089235) is `summarized` on the lead assembly, with 26 of 26
  libraries passing. SNP mask v1 is called from it for both assemblies
  (`data/reference/snp_masks.yaml`): 7.7% of CpGs masked on
  `GCF_002022765.2`, 10.7% on `GCF_053477285.1`. Both Venkataraman studies
  are re-run on the lead assembly with its mask.
- **Phase 5, remaining studies.** `JOHNSON2020_DERMO_GILL_EPIGBS`
  (PRJNA604121) is `summarized` on the lead assembly; 28 of 40 libraries
  pass.

Still to do:

- **Phase 5:** PRJNA594029, PRJNA488288, PRJNA449904 and PRJNA899931 on the
  lead assembly; PRJNA1327452 (MethylRAD) processed or excluded.
- **Phase 8, second-assembly check:** no study has run on `GCF_053477285.1`
  with its mask. The 2024 WGBS and 2020 Dermo studies have no recorded run on
  it at all, and the 2020 MBD-BS run on it predates the mask.

The data host directory in `data/data_host.yaml` is on gannet. Methylomes
are uploaded there from klone, and one was downloaded back and checked
against its manifest's SHA-256.
