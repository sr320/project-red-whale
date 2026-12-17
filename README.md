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

Results from the two assemblies are never combined, and lift-over is never
used; only the files in `assembly_check/` set them side by side. [PLAN.md](PLAN.md) has the reasoning, the data that exists and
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
| `data/studies/<STUDY_ID>/assembly_check/` | The two assemblies' results compared, per library and per gene |
| `site/` | The dashboard and the atlas pages |
| `src/whale/` | The `whale` command line |
| `workflows/`, `modules/` | Nextflow: methylation, RNA-seq, enrichment, SNP mask, differential |
| [docs/adding_a_study.md](docs/adding_a_study.md), [docs/compute_profiles.md](docs/compute_profiles.md) | How to add a study; how each machine is set up |
| [docs/regulation.md](docs/regulation.md), [docs/cross_study.md](docs/cross_study.md), [docs/assembly_check.md](docs/assembly_check.md) | Methods and results: methylation against expression, cross-study views, second-assembly check |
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

As of 2026-12-17, every registered study is summarized on both assemblies or
excluded, which completes phase 5 ([PLAN.md §7](PLAN.md)), and every study with
usable paired RNA-seq is in the expression analysis (phase 6). The results are
on the [site](https://sr320.github.io/project-red-whale/):

- **Phase 1, registry.** Eight studies are registered in `registry/studies/`;
  `whale backlog` lists them and how far each has got.
- **Phase 2, references.** Both assembly bundles are verified against NCBI's
  checksums, and the gene ID map between the two annotations is committed
  (56% of lead genes pair one to one).
- **Phases 3 to 5, studies.** Seven studies are `summarized` on both
  assemblies, each with SNP mask v1 for that assembly
  (`data/reference/snp_masks.yaml`: 7.7% of CpGs masked on
  `GCF_002022765.2`, 10.7% on `GCF_053477285.1`, called from the 2024 WGBS
  study). Libraries passing the QC gate, lead / check assembly:

  | Study | Chemistry | Pass |
  |---|---|---|
  | `VENKATARAMAN2020_OA_GONAD_MBDBS` (PRJNA513384) | MBD-BS | 9 / 9 of 10 |
  | `VENKATARAMAN2024_PCO2_GONAD_WGBS` (PRJNA1089235) | WGBS | 26 / 26 of 26 |
  | `JOHNSON2020_DERMO_GILL_EPIGBS` (PRJNA604121) | epiGBS | 28 / 27 of 40 |
  | `JOHNSON2020_SALINITY_GILL_EPIGBS` (PRJNA488288) | epiGBS | 46 / 45 of 77 |
  | `DOWNEYWALL2020_OA_MANTLE_MBDBS` (PRJNA594029) | MBD-BS | 23 / 23 of 23 |
  | `ROBERTS2018_CRUDE_OIL_GILL_MBDBS` (PRJNA449904) | MBD-BS | 4 / 4 of 6 |
  | `URI2022_NUTRIENT_GUT_MBDBS` (PRJNA899931) | MBD-BS | 12 / 12 of 12 (lowered gate) |

  The QC gate has thresholds for each chemistry; the MBD-BS and epiGBS ones
  are provisional. `ROBERTS2018_CRUDE_OIL_GILL_MBDBS` runs with Bismark's
  `filter_non_conversion` (`filter_non_conversion = true` in its config),
  which removes its large unconverted read fraction.
  `URI2022_NUTRIENT_GUT_MBDBS` is very shallow (about 1 M read pairs a
  library). Its depth gate is 10,000 CpGs at 5x, against the MBD-BS default
  of 500,000. It was lowered from 20,000, where 7 of 12 libraries passed,
  after those results were known. It supports gene-level summaries only, and
  its treatment is confounded with library order and position.
  `MCDONOUGH2026_HYPOXIA_METHYLRAD` (PRJNA1327452) is `excluded`: MethylRAD
  gives tag counts, not methylation proportions, no workflow handles it, and
  it has about 0.68 M usable reads per sample.
- **Phase 5, paper replication.** The five summarized studies with a paper
  each have differential methylation (DSS) and a replication report on the
  lead assembly (`data/studies/<STUDY_ID>/GCF_002022765.2/replication.md`).
  `ROBERTS2018_CRUDE_OIL_GILL_MBDBS` and `URI2022_NUTRIENT_GUT_MBDBS` have
  no paper. Number of the paper's claims by verdict:

  | Study | Replicated | Partly | Not replicated | Inconclusive | Not testable |
  |---|---|---|---|---|---|
  | `VENKATARAMAN2020_OA_GONAD_MBDBS` | 3 | 2 | 3 | 1 | 18 |
  | `VENKATARAMAN2024_PCO2_GONAD_WGBS` | 3 | 2 | 0 | 0 | 14 |
  | `DOWNEYWALL2020_OA_MANTLE_MBDBS` | 3 | 12 | 5 | 0 | 13 |
  | `JOHNSON2020_DERMO_GILL_EPIGBS` | 0 | 2 | 2 | 0 | 9 |
  | `JOHNSON2020_SALINITY_GILL_EPIGBS` | 3 | 2 | 4 | 0 | 14 |

- **Phase 6, RNA-seq quantification.** The four studies with paired RNA-seq
  are quantified with salmon on both assemblies. Libraries passing the
  RNA-seq QC gate, lead / check assembly:

  | Study | Library type | Pass |
  |---|---|---|
  | `DOWNEYWALL2020_OA_MANTLE_MBDBS` | paired-end | 24 / 24 of 24 |
  | `JOHNSON2020_DERMO_GILL_EPIGBS` | 3' Tag-seq | 39 / 40 of 40 |
  | `VENKATARAMAN2024_PCO2_GONAD_WGBS` | paired-end | 16 / 18 of 26 |
  | `URI2022_NUTRIENT_GUT_MBDBS` | paired-end | 12 / 12 of 12 |

  The Dermo study uses a lower gate, set in its config for Tag-seq. In
  `VENKATARAMAN2024_PCO2_GONAD_WGBS` all 16 female libraries pass; the 10
  male libraries are left out of expression analysis because their reads are
  largely genomic DNA (see the limitations in its registry file).
- **Phase 6, methylation against expression.** On the lead assembly, more
  methylated genes are more expressed and vary less between animals in all
  four studies. Too few genes change under treatment to say whether the two
  change together ([docs/regulation.md](docs/regulation.md)). The nutrient
  contrast in `URI2022_NUTRIENT_GUT_MBDBS` is confounded and is not evidence
  of a nutrient effect.
- **Phase 7, cross-study views.** Three pages on the lead assembly
  ([docs/cross_study.md](docs/cross_study.md)):
  - [Landscape](https://sr320.github.io/project-red-whale/atlas/landscape.html):
    in the one whole-genome study, about 62% of gene bodies are under 10%
    methylated, and 20% (female gonad) to 24% (sperm) are at 50% or more.
  - [Methods compared](https://sr320.github.io/project-red-whale/atlas/chemistry.html):
    MBD-BS separates methylated from unmethylated genes much as WGBS does
    (ρ 0.90–0.94), but its percentages run far too high to use as levels.
    epiGBS levels are closer, over far fewer genes (ρ 0.81–0.84).
  - [Paper replication](https://sr320.github.io/project-red-whale/atlas/replication.html):
    of 115 claims, 47 could be tested. 12 replicated, 20 partly, 14 did not
    and 1 was inconclusive. For 21 of the 47, "partly" was the best verdict
    our gene-level tests could give.
- **Phase 8, second-assembly check, part 1.** `whale assembly-check`
  compares methylation level per library and per gene between the two
  assemblies for all seven summarized studies
  ([docs/assembly_check.md](docs/assembly_check.md)).
- **Phase 8, part 2.** `whale regulation-check`, for all six studies with
  differential results: every methylation-expression result holds on both
  assemblies (four studies). Single treatment-responsive methylation genes
  mostly keep their direction but often lose significance. The salinity study
  has too few comparable genes to judge.

`JOHNSON2020_DERMO_GILL_EPIGBS` maps 19 points lower on the 2025 assembly than
on the lead because its reads were submitted to SRA as BAMs aligned to the lead
assembly. The files hold almost only reads that aligned there, so the lead's
mapping rate is inflated. The mitochondrion plays no part (tested 2026-12-17,
[docs/assembly_check.md](docs/assembly_check.md)).

The data host directory in `data/data_host.yaml` is on gannet. Methylomes
are uploaded there from klone, and one was downloaded back and checked
against its manifest's SHA-256.
