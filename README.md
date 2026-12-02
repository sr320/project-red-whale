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

Phase 0 (scaffold) is in the working tree. No study is registered, no
reference bundle has been fetched, and nothing has run on real data. Phase 1
(the registry) is next: repeat the sweep, confirm each study's paper, library
type and RNA-seq pairing, and write the backlog.

Not yet verified, and flagged where they are written:

- the annotation release strings and the GenBank accession of
  C_virginica-3.0 in `data/reference/genome_assemblies.yaml` (checked by
  `whale fetch-reference` in Phase 2).

The data host directory in `data/data_host.yaml` exists on gannet; upload
from klone and the public URL were checked on 2026-12-01.
