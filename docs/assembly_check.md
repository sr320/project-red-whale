# Second-assembly check: methylation level (2026-12-12; Downey-Wall and Roberts added 2026-12-13)

This is the first part of phase 8 (PLAN.md §7). Each study was run on the lead
assembly, `GCF_002022765.2` (C_virginica-3.0), and again on the check assembly,
`GCF_053477285.1` (2025). This page compares the two runs, per library and per
gene. Differential results and the Goal 2 relationships are not compared yet.

Produced by `whale assembly-check --all` (`src/whale/assembly_check.py`) from
committed tables only. Each study's output is in
`data/studies/<ID>/assembly_check/`:

- `libraries.tsv`: per library.
- `gene_body.genes.tsv.gz` and `promoter.genes.tsv.gz`: one row per lead gene,
  with its outcome.
- `summary.yaml`: the numbers on this page.

## How a gene is judged

- **Pairing.** Genes are paired only through NCBI's gene map
  (`data/reference/gene_map/`), and only when the pairing is one to one. That
  is 22,165 of the lead assembly's 39,505 genes. A shared GeneID alone is never
  treated as a match.
- **Libraries used.** Only libraries that pass QC on both assemblies are used.
  In each of those, a gene counts only if it has at least 5 covered CpGs on
  both assemblies.
- **Coverage needed.** A gene is compared only when at least half of those
  libraries qualify, and at least 2.
- **Methylation level.** A gene's level on each assembly is its methylated
  calls over its total calls, summed over the qualifying libraries.
- **Outcome.**
  - **holds:** the two levels differ by no more than 10 percentage points.
  - **assembly-dependent:** they differ by more than 10 points.
  - **not comparable:** the gene has no one-to-one partner, or too little
    coverage.

## Per library

Each difference is check minus lead, as a median over libraries.

| Study | Chemistry | Pass lead / check / both | Mapping (pts) | CpGs ≥5x (ratio) | Global CpG meth (pts) | Gene-body r per library |
|---|---|---|---|---|---|---|
| VENKATARAMAN2024_PCO2_GONAD_WGBS | WGBS | 26 / 26 / 26 | +0.8 | 0.89 | +0.28 | 0.944 |
| VENKATARAMAN2020_OA_GONAD_MBDBS | MBD-BS | 9 / 9 / 9 | +3.6 | 1.04 | +0.09 | 0.925 |
| JOHNSON2020_DERMO_GILL_EPIGBS | epiGBS | 28 / 27 / 27 | **−19.1** | 0.81 | +0.66 | 0.864 |
| JOHNSON2020_SALINITY_GILL_EPIGBS | epiGBS | 46 / 45 / 45 | −2.7 | 0.94 | −0.13 | 0.917 |
| DOWNEYWALL2020_OA_MANTLE_MBDBS | MBD-BS | 23 / 23 / 23 | +3.4 | 0.99 | −0.12 | 0.912 |
| ROBERTS2018_CRUDE_OIL_GILL_MBDBS | MBD-BS | 4 / 4 / 4 | +5.1 | 1.09 | +0.43 | 0.941 |

- **Global methylation agrees within 1 point in every library of every study.**
- **QC verdicts agree** except for one library in each epiGBS study. Each
  passes on the lead assembly only, and only just fails on the check
  assembly:
  - SRR10993913 (DERMO): conversion 97.985% against the 98% threshold.
  - SRR7767169 (salinity): 19,778 CpGs at ≥5x against the 20,000 threshold.
- **The 2025 assembly covers about 11% fewer CpGs at ≥5x for WGBS.** This
  matches it being 156 Mb smaller. MBD-BS does not lose coverage. All three
  MBD-BS studies map 3–5 points better on the 2025 assembly, and Roberts 2018
  has 9% more CpGs at ≥5x there.
- **DERMO maps 19 points lower on the 2025 assembly, and this is unexplained.**
  The other studies differ by 3 points or less. One likely cause is the
  mitochondrion: it is in the lead assembly but not the 2025 one (PLAN.md,
  Phase 2 results), and gill epiGBS libraries may carry many mitochondrial
  fragments. This is not verified, because the alignments are no longer on
  klone. Global methylation and gene-level agreement are not affected.

## Per gene

| Study | Region | Holds | Assembly-dependent | Not comparable | Holds, % of compared | Spearman ρ | Median abs diff (pts) |
|---|---|---|---|---|---|---|---|
| 2024 WGBS | gene body | 19,255 | 2,678 | 17,572 | 87.8 | 0.93 | 0.87 |
| 2024 WGBS | promoter | 19,567 | 1,757 | 18,181 | 91.8 | 0.71 | 0.16 |
| 2020 MBD-BS | gene body | 15,353 | 3,444 | 20,708 | 81.7 | 0.94 | 1.89 |
| 2020 MBD-BS | promoter | 4,824 | 1,641 | 33,040 | 74.6 | 0.83 | 2.44 |
| DERMO epiGBS | gene body | 6,057 | 1,472 | 31,976 | 80.4 | 0.91 | 0.89 |
| DERMO epiGBS | promoter | 1,122 | 17 | 38,366 | 98.5 | 0.82 | 0.02 |
| Salinity epiGBS | gene body | 1,105 | 129 | 38,271 | 89.5 | 0.92 | 0.48 |
| Salinity epiGBS | promoter | 92 | 0 | 39,413 | 100.0 | 0.97 | 0.01 |
| Downey-Wall MBD-BS | gene body | 16,483 | 3,905 | 19,117 | 80.8 | 0.93 | 1.85 |
| Downey-Wall MBD-BS | promoter | 9,469 | 3,838 | 26,198 | 71.2 | 0.75 | 2.13 |
| Roberts 2018 MBD-BS | gene body | 16,588 | 3,243 | 19,674 | 83.6 | 0.92 | 1.78 |
| Roberts 2018 MBD-BS | promoter | 8,738 | 2,037 | 28,730 | 81.1 | 0.66 | 1.22 |

**Not comparable.** In every study, 17,340 genes are not comparable because
they have no one-to-one partner, the limit the map sets (PLAN.md, Phase 2
results). The rest of the not-comparable genes lack coverage. That is the
main limit for the shallow epiGBS studies: salinity has 1,234 compared gene
bodies, against 21,933 for the 2024 WGBS.

**Assembly-dependent genes.** These are not biased in one direction. In every
study, about half are higher on each assembly. Matched gene models agree
better than changed ones. In gene bodies, the share that holds is:

| Study | high support (NCBI: Identical or Similar) | changed |
|---|---|---|
| 2024 WGBS | 88.9% | 86.0% |
| 2020 MBD-BS | 87.8% | 69.6% |
| DERMO | 81.6% | 77.7% |
| Salinity | 91.0% | 85.6% |
| Downey-Wall | 87.5% | 68.8% |
| Roberts 2018 | 89.3% | 72.9% |

So part of the disagreement comes from the gene's region being drawn
differently on each assembly, not from where the reads land. The gap is
widest for MBD-BS: about 70% of changed gene models hold in all three
MBD-BS studies, against 78–86% for the others.

**The 2024 promoter Pearson r is 0.63, against a Spearman ρ of 0.71.** Most
promoters are close to 0% methylated, so a few hundred genes that move from
low to intermediate pull the Pearson r down. 91.8% still hold, so the summary
gives Spearman and the absolute difference as well.

**Sensitivity to the 10-point tolerance.** The share of compared gene bodies
that holds at each tolerance:

| Study | 5 pts | 10 pts | 20 pts |
|---|---|---|---|
| 2024 WGBS | 77.1% | 87.8% | 95.7% |
| 2020 MBD-BS | 69.5% | 81.7% | 91.2% |
| DERMO | 70.6% | 80.4% | 90.4% |
| Salinity | 79.8% | 89.5% | 96.7% |
| Downey-Wall | 68.9% | 80.8% | 90.3% |
| Roberts 2018 | 71.0% | 83.6% | 93.0% |

## What this says about the choice of lead assembly

Nothing here argues for changing the lead:

- Global methylation is the same on both assemblies.
- Gene-level methylation agrees for 80–90% of compared gene bodies in all
  six studies.
- The 2025 assembly maps WGBS and MBD-BS slightly better, but covers fewer
  CpGs.

C_virginica-3.0 stays the lead (PLAN.md §4.1). The cost of the choice is in
the gene map, not the methylation: 44% of lead genes cannot be checked on the
2025 assembly at all.

## Not done here

- **Differential results.** Only VENKATARAMAN2020_OA_GONAD_MBDBS has them, on
  the lead assembly. The 2025 run needs
  `whale differential --assembly GCF_053477285.1` before the 76 significant
  genes can be checked.
- **Goal 2 relationships and RNA-seq.** None have been run yet.
- **The DERMO mapping gap.** The cause is unconfirmed; it needs the
  alignments.
