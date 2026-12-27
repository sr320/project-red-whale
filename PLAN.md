# Red Whale — plan

Drafted 2026-12-01. Red Whale does for the eastern oyster (*Crassostrea
virginica*) what [White Whale](https://github.com/RobertsLab/project-white-whale)
does for *C. gigas*: every public DNA methylation dataset, reprocessed from
raw reads with one pipeline, so studies can be compared. Unlike White Whale it
processes every dataset twice, once on each of the two *C. virginica*
reference genomes (§4.1).

Paths such as `src/whale/ena.py` below refer to White Whale, the source of the
code. "The new repo" is this repository.

---

## 1. Why a separate repository

White Whale assumes one species on one reference everywhere: the taxon guard in
`src/whale/ena.py`, the SNP mask, the gene tables, the pooled atlas, the
registry and the dashboard. Two species cannot share a gene set, so putting
*C. virginica* in the same repository would add a species dimension to every
layer and make nothing more comparable.

The new repo is built the way White Whale was built from AREE: code is copied
in and adapted, and each copied file is logged with its source commit in
`VENDORED_FROM_WHITE_WHALE.md`.

A *gigas*–*virginica* comparison is a third piece of work, done on orthologs
once both resources exist. It is out of scope here.

---

## 2. What public data exists

**Revised 2026-12-01 by the Phase 1 sweep** (ENA runs for the species, then
NCBI SRA, BioProject and GEO, PubMed, Europe PMC full text and each paper's
data statement). Eight studies, 214 methylation runs, about 0.61 TB of FASTQ.
White Whale's backlog is 21 studies and 4.5 TB. Each study is registered in
`registry/studies/`, where the evidence for every row is recorded.

| BioProject | Study | Runs | GB | Library | RNA-seq | Paper |
|---|---|---|---|---|---|---|
| PRJNA1089235 | `VENKATARAMAN2024_PCO2_GONAD_WGBS` | 26 | 409 | WGBS, paired | same animals, 26 runs | Venkataraman et al. 2024, Environ Epigenet |
| PRJNA594029 | `DOWNEYWALL2020_OA_MANTLE_MBDBS` | 23 | 128 | MBD-BS, paired | same animals, 24 runs | Downey-Wall et al. 2020, Front Mar Sci |
| PRJNA604121 | `JOHNSON2020_DERMO_GILL_EPIGBS` | 40 | 30 | epiGBS, paired | same animals, 40 Tag-seq runs | Johnson et al. 2020, Front Mar Sci |
| PRJNA513384 | `VENKATARAMAN2020_OA_GONAD_MBDBS` | 10 | 26 | MBD-BS, paired | none | Venkataraman et al. 2020, Front Mar Sci |
| PRJNA449904 | `ROBERTS2018_CRUDE_OIL_GILL_MBDBS` | 6 | 13 | MBD-BS (to confirm), single-end | none | none found |
| PRJNA488288 | `JOHNSON2020_SALINITY_GILL_EPIGBS` | 77 | 2.5 | epiGBS, paired | none | Johnson & Kelly 2020, Evol Appl |
| PRJNA1327452 | `MCDONOUGH2026_HYPOXIA_METHYLRAD` | 20 | 0.6 | MethylRAD, paired | none | McDonough et al. 2026, BMC Genomics |
| PRJNA899931 | `URI2022_NUTRIENT_GUT_MBDBS` | 12 | 5.0 | MBD-BS, paired | same animals per the deposit, 12 runs | none found |

What the sweep changed from the first table drafted here:

- **Two studies were missing.** PRJNA1327452 is deposited as library strategy
  `OTHER`. PRJNA899931 is deposited under the taxon "oyster metagenome"
  (taxid 1541066), not the species, so no search by species finds it.
- **The two "RRBS" studies are epiGBS.** Both Johnson studies cut with AseI
  and NsiI, not MspI, so MspI-specific trimming does not apply (§4.2).
- **PRJNA449904 is MBD-BS, not MeDIP.** Its experiment titles and
  BioProject text say MBD and bisulfite; only the deposit's library selection
  says 5-methylcytidine antibody, and that term is wrong. No paper was found;
  S. Roberts confirmed the library type on 2026-12-26 (§8, decision 9).
- **PRJNA488288 is a real study** (80 oysters, four estuaries), at about
  32 MB of FASTQ a library.
- **Four studies now pair with expression**, not three, and all four are
  same-animal pairings. PRJNA1089235's deposit gives its RNA-seq separate
  BioSamples; they pair by library name.
- **GEO holds no *C. virginica* methylation series.**

Not methylation, excluded: PRJNA506239 and PRJNA789883 (reduced-representation
genotyping), PRJNA724997 (Tag-seq).

### What this means for the design

0. **Chemistries after Phase 1:** one WGBS study, four MBD-BS, two epiGBS,
   one MethylRAD. Points 1 to 3 below were written before the sweep and still
   hold, with MBD-BS now half of the studies and four studies paired with
   expression.
1. **Only one study is whole-genome bisulfite.** White Whale's atlas rests on
   several WGBS and EM-seq studies. Here a cross-study statement about the
   whole genome is not possible from public data alone. The atlas will be
   one WGBS study plus what the other chemistries can support.
2. **MBD-enriched bisulfite (MBD-BS) is a third of the studies and has no tier
   in White Whale.** White Whale has two tiers: base-resolution (WGBS, EM-seq,
   RRBS, capture) and enrichment (MeDIP, MBD). MBD-BS gives per-CpG calls, but
   only in regions that were methylated enough to be captured. See §4.
3. **Expression pairing is better than in *C. gigas*.** Three of six studies
   have RNA-seq in the same BioProject, with run counts that match the
   methylation libraries. White Whale has one same-animal pair among eight
   merged studies. Goal 2 (methylation and expression) is the stronger half of
   this project and should not wait until the backlog is done.
4. **The compute is small, even run twice.** Aligning to two genomes roughly
   doubles the alignment time and the methylome storage, which still leaves
   the project well under White Whale's size. Every study runs on klone
   (§4.4); raven is used as little as possible. The autopilot and part claims
   are not needed to start.

---

## 3. Goals

The same two as White Whale, re-weighted by §2:

1. **Methylation and gene expression** in every study with paired RNA-seq:
   gene-body methylation against expression level and expression variability,
   promoter methylation, co-location of differential methylation and
   differential expression, and baseline methylation against plasticity.
   Reported per study, then pooled across the three studies where the
   chemistries allow.
2. **The methylome across studies**: the landscape from the WGBS study, and
   how far RRBS and MBD-BS agree with it gene by gene. Replication of each
   paper's own claims with one shared model.

Not a goal: a "core methylome" claim across tissues and populations. One WGBS
study cannot support it.

---

## 4. Decisions that differ from White Whale

### 4.1 Two references, every dataset run on both

**Decided 2026-12-01: every dataset is processed on both assemblies.**

NCBI lists two chromosome-level RefSeq assemblies:

| Assembly | Released | Size | Annotation | Genes | Status at NCBI |
|---|---|---|---|---|---|
| `GCF_053477285.1` (ASM5347728v1, Yale) | 2025-11 | 529 Mb, 10 chromosomes | RS_2025_12 | 35,738 | reference genome |
| `GCF_002022765.2` (C_virginica-3.0) | 2017-09 | 685 Mb, 10 chromosomes | Release 100 (2017) | 39,505 | superseded as reference |

**Decided 2026-12-01: C_virginica-3.0 leads, the 2025 assembly is the check.**

- **`GCF_002022765.2` (C_virginica-3.0) is the lead assembly.** It is what
  the published *C. virginica* methylation papers used, so results on it can
  be cross-checked against a paper's genes and coordinates directly. It is
  run first for every study. The dashboard, the atlas, the Goal 2 results and
  the tests of each paper's claims (`replicate`) are on this assembly.
- **`GCF_053477285.1` (2025) is the second-assembly check.** Every analysis
  is repeated on it to ask whether a result holds on a different genome. The
  older assembly is 156 Mb larger, which is consistent with retained
  haplotigs, and haplotigs split reads between two copies of one locus. A
  result that appears only on C_virginica-3.0 is reported as
  assembly-dependent.

Two different checks are in play and are named apart throughout: **paper
replication** (our lead-assembly result against the paper's claim) and the
**second-assembly check** (our lead-assembly result against our own 2025
result, per library and per gene; §7, phase 8).

**Rules that replace White Whale's "one reference":**

1. **Two parallel resources, never mixed.** No table, matrix, mask or page
   holds rows from two assemblies. Every output row and manifest carries its
   assembly accession. Lift-over is never used.
2. **Shared up to trimming, separate after.** A study has one registration,
   one sample sheet, one FASTQ manifest, one curation table and one claim.
   Reads are trimmed once. Alignment, calling, masking, QC, gene tables,
   differential results and RNA-seq quantification are done per assembly.
3. **Lead first, check second.** The assembly is a dimension of the workflow,
   so one run can trim each library once and align it to both. A study may
   also be run on the lead assembly alone and on the 2025 assembly later. The
   pilot step (§6) runs on the lead assembly and sets library mode and
   clipping for both.
4. **QC is judged per assembly.** A library may pass on one and fail on the
   other. Both verdicts are recorded. The lead assembly's verdict decides
   whether the library enters the atlas.
5. **A study merges when the lead assembly is `summarized`.** `status.yaml`
   records a stage per assembly, and the dashboard shows which studies still
   lack their second-assembly check.
6. **Comparison between assemblies goes through a gene ID map**, built once
   from the two annotations, and only at gene level.

**What this changes in the code.** White Whale already keys the reference
bundle and the SNP mask by assembly accession. It does not key study results:
`data/studies/<ID>/` holds one set of gene tables, one `qc_summary.tsv`, one
`study_summary.yaml` and one stage, `genome_assemblies.yaml` must have exactly
one `default: true`, and `build-atlas` pools the most common assembly and
drops the rest. The new repo needs:

- per-assembly result directories, `data/studies/<ID>/<ACCESSION>/`, and the
  same split under `methylomes/` on gannet;
- `genome_assemblies.yaml` keeping `default: true` on C_virginica-3.0 and
  adding a `check: true` entry for the 2025 assembly;
- an assembly dimension in `workflows/methylation` and `workflows/rnaseq`,
  after trimming;
- `record-run`, `differential`, `replicate`, `build-atlas`, the dashboard and
  the MCP tools taking an assembly and reporting per assembly;
- the site's atlas built from the lead assembly, with the second-assembly
  check shown beside each result and the assembly named on every page.

This is the largest departure from the copied code and belongs in Phase 0,
before any study is run.

### 4.2 Chemistry tiers

Add a third tier and a new chemistry value, `mbd_bs`:

| Tier | Chemistries | Enters |
|---|---|---|
| Base-resolution | `wgbs`, `emseq`, `rrbs`, `epigbs` | everything, with the reduced-representation coverage caveat |
| Enriched base-resolution | `mbd_bs` | within-study differential methylation; gene-body methylation of genes it covers; Goal 2 per study |
| Enrichment | `medip`, `mbd`, `methylrad` | its own workflow; shown, never pooled |

`epigbs` (added in Phase 1) is reduced representation by an AseI + NsiI
double digest, so it is trimmed without Trim Galore's MspI `--rrbs` mode and
its duplicates are kept. `methylrad` (added in Phase 1) counts tags at
methylated restriction sites; no workflow here handles it yet.

MBD-BS samples are left out of the genome-wide landscape, bimodality and any
"unmethylated" call, since absence of coverage there means the region was not
captured.

### 4.3 What is not copied at the start

- `src/whale/autopilot/` and `config/autopilot.yaml`: six studies do not need a
  scheduler.
- Part claims and the `bs_capture` chemistry: no study needs them.
- Claims and `status.yaml` **are** kept. They are small, and the dashboard
  reads study progress from them.

### 4.4 Compute and storage

**Decided 2026-12-01: klone does the work, gannet holds the files, raven is
used as little as possible.**

**Compute.** Every study is claimed on the `klone` profile. Each task goes to
the first of these that can run it:

| Order | Account | Partition | Use |
|---|---|---|---|
| 1 | `srlab` | `ckpt-all` | Anything that can run on checkpoint: preemptible, 4.5 h per task |
| 2 | `srlab` | `cpu-g2-mem2x` | All of the lab's share |
| 3 | `coenv` | `compute` | |
| 4 | `coenv` | `cpu-g2` | At most 60 CPUs in use at once |

The `klone` profile follows this order by itself: a task is tried three times
on checkpoint, then once on each partition below it. The Nextflow head job,
FASTQ downloads and any task known not to fit 4.5 h start at step 2. The
60-CPU limit at step 4 is not enforced by the pipeline and has to be watched.

**Storage.** Space on Hyak is limited, so nothing is kept there. Gannet
stages the inputs and keeps every output:

1. FASTQ is mirrored to gannet (`raw/<BioProject>/`) before a study is
   claimed.
2. A run copies one study's FASTQ from gannet to klone, and only one study is
   staged on klone at a time, except where a study is small enough to share
   the space.
3. When the run is recorded, its outputs go to gannet
   (`methylomes/<STUDY_ID>/<ACCESSION>/`, `rnaseq/<STUDY_ID>/<ACCESSION>/`)
   and the summaries are committed.
4. Once the upload is verified, the study's FASTQ, work directory and
   published outputs are deleted from klone before the next study is staged.

**On klone** (set 2026-12-01; `config/klone.env.sh`): files used again and
again go on the lab fileset, `/gscratch/srlab`: the reference bundles and
indexes for both assemblies, and the Nextflow work directory. Files on their
way somewhere else go on `/gscratch/scrubbed`: FASTQ staged from gannet and
outputs waiting to be uploaded. Scrubbed is purged after 21 days and has no
backup, so nothing exists only there for long.

**Raven** mirrors FASTQ from NCBI to gannet, which needs a machine with fast
access to both and little CPU. It runs no alignment.

Three things this needs that the scaffold does not have yet:

- **Deduplicated BAMs are not uploaded.** `record-run` sends CpG calls,
  feature tables and QC reports. The SNP masks are called from
  PRJNA1089235's BAMs (about 3 to 4 GB a library, 26 libraries, two
  assemblies), so either those go to gannet too or the mask is built before
  the study is cleared from klone.
- **Nothing clears klone after an upload.** Step 4 is by hand until a
  command does it, and it must check gannet's sizes and checksums first.
- **Per-CpG and 1 kb tile tables** (§6, lesson 6) are pooled from the CpG
  calls on gannet, so their build step has to read from gannet or run where
  the calls still are.

---

## 5. What to copy, change and rebuild

**Copy and adapt** (log each in `VENDORED_FROM_WHITE_WHALE.md`): the CLI and
library in `src/whale/`, `schemas/`, `registry/controlled_vocabularies/`, the
five workflows and `modules/`, `config/base.config`, the tests and fixtures,
the CI and Pages workflows, the site templates, and the docs that still apply.

**Change**, and put in one place. White Whale has the species scattered over
about 11 files; the new repo gets a single `config/species.yaml` read by
everything else:

| Value | White Whale | New repo |
|---|---|---|
| Taxid (`EXPECTED_TAXID` in `ena.py`) | 29159 | 6565 |
| Assembly (`base.config`, two literals in `replication.py`) | `GCF_963853765.1` | both of §4.1, as a list |
| Species names (schema enum, error text, MCP prompt, package metadata) | *Magallana / Crassostrea gigas* | *Crassostrea virginica* |
| Data host path (`data/data_host.yaml`) | `v1_web/project-white-whale` | new directory on gannet |
| Environment variables | `WHALE_*` | renamed with the CLI |

**Rebuild from nothing:** a reference bundle, feature BEDs and C/T SNP mask
for each assembly, the gene ID map between them, `registry/backlog.tsv`, every
study YAML, and every per-study result.

---

## 6. Lessons from White Whale to build in from the first study

Each of these cost a re-run or a wrong committed result there.

1. **Check the library type before the full run.** ROBERTS2022 was
   non-directional and mapped 30% in directional mode; its results were
   committed before anyone noticed. Add a pilot step: align a subsample of two
   libraries per study in each Bismark mode and record the choice in the study
   YAML. No full run launches without it.
2. **Read the M-bias plot before calling.** WANG2023's read 2 began with a
   synthetic tail that read as methylated and raised CpG methylation by about
   1.5 points. The pilot step also produces M-bias and sets the clipping.
3. **Check for swapped mates.** PESTO2022 had 21 libraries deposited with
   read 1 and read 2 exchanged. The pilot catches this too.
4. **Settle the QC gate before the first run**, including what happens when
   most of a study fails it, and what the conversion gate is for RRBS and
   MBD-BS libraries with no spike-in. White Whale still has this open with
   PESTO2022 at 13 of 48 and GAWRA2023 at 132 of 246.
5. **Decide the SNP mask's source and re-mask policy first.** Mask v1 there
   was called from one study at half depth. Here PRJNA1089235 is the only
   candidate, so call one mask per assembly after that study's alignment is
   verified on each, and version them so later studies are masked with the
   same ones.
6. **Build pooled per-CpG and 1 kb tile tables from the start.** White Whale
   stayed at gene level, and many replication claims are `not_testable` as a
   result. At 0.6 TB the tables are cheap.
7. **Generate the backlog's status from the study YAMLs.** The hand-edited
   `backlog.tsv` there drifted from the registrations.
8. **Delete a study branch when it merges**, or the claims ledger keeps
   reporting its last stage.
9. **Keep the docs few.** An audit there found errors against the code in
   several of 18 docs. Start with `PLAN.md`, `adding_a_study.md` and
   `compute_profiles.md`.

Already fixed in the code being copied, so no action beyond keeping the tests:
Bismark genome naming and `--basename`, copy-not-symlink publishing, retries
and resumed downloads, the chemistry check before staging, factor-column
matching in `record-run`, and launching with `-resume`.

---

## 7. Phases

| Phase | Deliverable | Done when |
|---|---|---|
| **0. Scaffold** | New repo from White Whale at a recorded commit; `config/species.yaml`; CLI renamed; autopilot left out; vendoring log; results, workflows and commands keyed by assembly (§4.1) | Tests and CI pass with no *gigas* literal left outside the vendoring log; the fixture study runs on two fixture assemblies and records two sets of results |
| **1. Registry** | Repeat sweep (ENA, SRA, GEO, literature); six or more study YAMLs with paper, library type and RNA-seq relationship confirmed; `mbd_bs` in the vocabulary | Dashboard shows the backlog; every RNA-seq pairing is `same_animals`, `same_design_different_animals` or `none` |
| **2. References** | Bundle and feature BEDs for both assemblies; gene ID map between the two annotations | `fetch-reference` verifies both against NCBI checksums; the map reports how many genes pair one-to-one |
| **3. First study** | PRJNA513384 (small, Roberts Lab, MBD-BS) through the pilot step and the full pipeline on klone, on C_virginica-3.0; its paper replication report; then the same study on the 2025 assembly | Study merged as `summarized` on the lead assembly and cross-checked against its paper; second-assembly run recorded; pilot step proven |
| **4. WGBS study and masks** | PRJNA1089235 on klone; SNP mask v1 for C_virginica-3.0 called from it, then the 2025 run and its mask | Study merged; lead mask versioned and applied to PRJNA513384 |
| **5. Remaining studies** | PRJNA594029, PRJNA604121, PRJNA488288 on the lead assembly, PRJNA449904 and PRJNA899931, each with its paper replication report where a paper exists; PRJNA1327452 processed or excluded (§8, decision 8) | All studies `summarized` on the lead assembly, or `excluded` with a reason |
| **6. Expression** | RNA-seq for the three paired studies against the C_virginica-3.0 annotation; the regulation analyses per study, then pooled | Each result names the studies it rests on |
| **7. Cross-study views** | On the lead assembly: landscape (WGBS), cross-chemistry concordance by gene, paper replication summary | Pages render from committed tables |
| **8. Second-assembly check** | Every study and its RNA-seq on the 2025 assembly. Per library: mapping rate, coverage and global CpG methylation on each assembly. Per gene, through the ID map: agreement of methylation level, differential results and the Goal 2 relationships | Every lead-assembly result is marked as holding on the 2025 assembly, as assembly-dependent, or as not comparable (its gene is not one-to-one in the map) |

Phases 5 and 6 run together: each paired study's RNA-seq is processed when its
methylation is. Phase 8 can begin for a study as soon as its lead-assembly run
is merged; it does not hold up phases 5 to 7.

**Phase 5 complete, 2026-12-16.** Seven studies are `summarized` on both
assemblies and PRJNA1327452 is `excluded`. PRJNA899931 was the last, merged
after the first phase 6 to 8 results were made. Its RNA-seq was added to phase 6
and to the second part of phase 8 on 2026-12-17, and the phase 7 pages picked it
up when it merged. `whale assembly-check` was run on it the same day. Its depth
gate was lowered to 10,000 CpGs at 5x after its first results
were known (see `registry/studies/URI2022_NUTRIENT_GUT_MBDBS.yaml`).

---

### Phase 6 results, lead assembly (2026-12-17)

`whale build-regulation` relates methylation to expression in the four studies
with usable RNA-seq; methods and numbers are in `docs/regulation.md`.

- More methylated genes are more expressed (Spearman ρ 0.38 to 0.63) and vary
  less between animals at equal expression (partial ρ −0.21 to −0.36), in every
  study.
- Genes that change methylation and genes that change expression barely
  overlap, but too few genes change on either side to test it.
- Baseline methylation does not predict which genes respond: the correlation is
  no stronger than shuffled group labels give.
- The treatment contrast of URI2022_NUTRIENT_GUT_MBDBS is confounded and is not
  evidence of a nutrient effect.
- Nothing is pooled. MBD-BS is reported per study (§4.2), which leaves two
  base-resolution studies, and a pooled estimate needs three.

---

### Phase 8 results, methylation level (2026-12-17)

`whale assembly-check` compares every study's two runs per library and, through
the gene map, per gene; the report is `docs/assembly_check.md`.

- Global CpG methylation agrees within 1 point on both assemblies in every
  library. QC verdicts agree except for two borderline epiGBS libraries.
- Of the lead genes that can be compared, 80–90% of gene bodies hold within
  10 points. Assembly-dependent genes show no direction, and they are more
  common where NCBI changed the gene model.
- 17,340 lead genes (44%) are not comparable because they have no one-to-one
  partner. In the shallow studies, coverage limits the comparison
  further.
- DERMO epiGBS maps 19 points lower on the 2025 assembly. Tested 2026-12-17:
  its SRA reads were submitted as BAMs aligned to the lead assembly and hold
  almost only reads that aligned there, so the gap reflects the submission,
  not the assemblies. No DERMO reads align to the mitochondrion.
- The lead stays C_virginica-3.0.

### Phase 8 results, differential and expression (2026-12-17)

`whale regulation-check`, for the six studies with differential results (four
with RNA-seq); details in `docs/assembly_check.md`.

- Every methylation-expression relationship leads to the same conclusion on both
  assemblies.
- Individual genes are less stable. Of comparable genes whose gene-body
  methylation responds to pCO2 on the lead, 16–42% are also significant on the
  check assembly, though 86–98% change in the same direction. Sex differences
  hold for 84%.
- The salinity study is too thin to judge: two comparable significant genes,
  neither of which holds.

---

### Phase 7 results, cross-study views (2026-12-16)

Pages `landscape`, `chemistry` and `replication` in `site/atlas/`; details in
`docs/cross_study.md`.

- MBD-BS ranks gene bodies much as WGBS does (ρ 0.90–0.94), whatever the tissue,
  but reads far higher: genes at 2–10% in WGBS read 24–48%. Among genes at 10% or
  more the rank agreement is 0.70–0.71.
- epiGBS reads close to the WGBS level below 25% and lower above it, ranks genes
  less alike (0.81–0.84), and measures 39% and 7% of genes.
- Of 115 published claims, 47 could be tested: 12 replicated, 20 partly, 14 did
  not, 1 inconclusive. Overall levels and gene bodies against promoters
  replicated every time (6 of 6), named responsive genes never (0 of 12).
  For 21 of the 47, "partly" was the best verdict possible.

---

### Phase 2 results (2026-12-01)

- **Bundles.** Both fetched with `whale fetch-reference --rnaseq`, every file
  matching NCBI's MD5, both GTFs naming the registered annotation release.

  | Assembly | Sequences | Length | Genes | Transcripts in `tx2gene` |
  |---|---|---|---|---|
  | `GCF_002022765.2` (lead) | 11 | 684.7 Mb | 39,505 | 67,189 |
  | `GCF_053477285.1` (check) | 10 | 529.0 Mb | 35,738 | 63,002 |

- **The check assembly has no mitochondrial sequence.** The lead has the ten
  chromosomes and the mitochondrion (NC_007175.2); the 2025 assembly has the
  ten chromosomes only. Mitochondrial reads have nowhere to map on it, so
  mapping rates will differ between assemblies for that reason alone, and
  the per-library comparison in phase 8 must allow for it.
- **The lead's 2017 GTF has no `transcript` lines.** `tx2gene` is now read
  from exon lines as well.
- **Gene ID map.** Built from NCBI's own comparison of the two annotations
  (`Annotation_comparison/*_compare_prev.txt.gz` in the 2025 assembly's
  folder), which pairs genes through alignments between the assemblies. It is
  committed in `data/reference/gene_map/` with its counts.

  | | Genes | Share of lead | Share of check |
  |---|---|---|---|
  | Pair one to one | 22,165 | 56.1% | 62.0% |
  | of which high support (NCBI: Identical or Similar) | 13,814 | 35.0% | 38.7% |
  | of which protein-coding on both sides | 19,349 | | |
  | Lead genes with no partner | 13,617 | 34.5% | |
  | Check genes with no partner | 10,915 | | 30.5% |

  7,449 lead genes sit where the lead assembly does not align to the 2025
  one at all, which fits the retained haplotigs of §4.1. And 4,953 GeneIDs
  appear in both annotations without being a one-to-one pair, so genes are
  paired by the map, never by GeneID.
- **What this means for phase 8.** A gene-level second-assembly check can
  speak for at most 56% of lead genes, and for 35% with high confidence. A
  lead-assembly result on a gene outside the map cannot be marked as holding
  or as assembly-dependent: it is "not comparable", a third outcome.
- **Not done here:** the bundles are on the Mac that ran this phase, not on
  klone. Fetch both there before phase 3 (`docs/compute_profiles.md`).

---

## 8. Open decisions

1. **Name of the CLI and resource.** The repository is `project-red-whale`.
   **Decided 2026-12-01: the CLI stays `whale`** and the `WHALE_*`
   environment variables keep their names, so copied code and tests stay
   close to their source. The two CLIs collide if both are installed in one
   environment; use one environment per project. The public name of the
   resource is still open.
2. **Timing of the second-assembly check.** C_virginica-3.0 leads and the
   2025 assembly is the check (§4.1, decided). Still open is whether each
   study's 2025 run happens in the same Nextflow run as the lead (trimmed
   reads reused, FASTQ staged once) or as a later batch after the backlog is
   through on the lead. Recommended: same run for the small studies, later
   for PRJNA1089235.
3. **MBD-BS tier** (§4.2). **Adopted 2026-12-01 as recommended**, when
   Phase 1 started: `mbd_bs` is its own tier, `enriched_base_resolution`,
   needs the `mbd_enriched` flag, and is left out of the pooled atlas.
4. **Unpublished lab data.** Whether Roberts Lab *C. virginica* methylation
   data that is not yet public goes in. It would change how thin the WGBS
   side is. White Whale takes public data only.
5. **QC gate** for libraries without a conversion spike-in (§6, lesson 4).
6. **PRJNA488288**: settled in Phase 1. It is Johnson & Kelly 2020 (epiGBS,
   80 oysters, four estuaries) and is registered. At about 32 MB a library it
   may leave few CpGs at 5x; the pilot will show whether it is worth a full
   run.
7. **PRJNA899931 and the taxon guard.** Its runs are filed under "oyster
   metagenome", so `fetch-samplesheet` refuses them. Recommended: a named,
   per-study exception in the study YAML (the accession and the taxid it was
   deposited under), not a second taxid in `config/species.yaml`. Built as
   recommended, 2026-12-16: `data_availability.taxon_exception`. The study was
   staged through it and merged the same day.
8. **MethylRAD (PRJNA1327452).** Not bisulfite and not handled by any
   workflow. Process it with a new tag-counting step, or mark it `excluded`
   with the reason. Recommended: exclude for now; it cannot be pooled with
   anything and is 0.6 GB.
9. **PRJNA449904's library type.** MBD-BS by its titles, MeDIP by its
   library selection, and unpublished. It is a Roberts Lab deposit, so the
   lab can settle it. **Settled 2026-12-26: it is MBD-BS** (S. Roberts; the
   lab notebook said the same on 2026-12-12). The registration as `mbd_bs`
   stands, and the deposit's library selection term is wrong.
10. **Goal numbers.** §3 calls expression Goal 1; the copied code and the
    study YAMLs' `goals` field call it goal 2, as White Whale does. The
    registrations follow the code. Renumber one or the other.
11. **Johnson, Sirovy & Kelly 2022** (J Anim Ecol) reports 80 oysters at two
    sites and appears to cite PRJNA604121 and PRJNA724997, but only 40
    methylation libraries are deposited in PRJNA604121. **Found 2026-12-26:**
    the 40 in PRJNA604121 are the Grand Isle outplant (`GL*`, `GV*`). The
    other 40 are the LUMCON outplant (`LL*`, `LV*`), and their raw bisulfite
    reads were never deposited: PRJNA724997 is Tag-seq only (160 runs, 80
    oysters), and no other *C. virginica* methylation deposit in ENA holds
    them. All 80 are public only as the authors' Bismark coverage files on
    Dryad (doi 10.5061/dryad.q573n5tk4). Still open: ask the authors for the
    LUMCON FASTQs, use the Dryad coverage files as a processed-data-only
    comparison kept apart from the reprocessed results, or leave that paper's
    between-site claims untested.
